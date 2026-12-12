"""Replay the Qwen query-unit comparison and four head-1 outputs.

Run with assertions enabled from artifacts/kv-cache-reuse/li-k-search.
Requires Python 3.12 and NumPy. No reader or prior audit module is imported.
The two compressed scans use their original selected frame lengths. For
whole-prefix frames this checks the deposited header and source suffix only.
"""
import csv
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct
import zlib

import numpy as np


BASE = Path("seal-boundary")
PANEL = Path("../paid-comparisons")
LAYERS = (0, 13, 27)
POSITIONS = (*range(16439, 16455), *range(16567, 16583))
REQUESTS = ("mass_1_over_40", "RMS_value")
METHODS = ("cap8", "quadratic", "append_complete_blocks", "whole_prefix_seven",
           "raw_K", "preselected_layer_route")
LABELS = ("Eight-bit cap", "Four-bit quadratic", "Append full K",
          "Rebuild full K", "Raw full K", "Earlier layer choices")


def read(path):
    return json.loads(path.read_bytes())


def rows(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def check_inputs():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    manifest = BASE / "SHA256SUMS"
    assert sha256(manifest.read_bytes()).hexdigest() == (
        "7508784ed50cc88f0a0492e59e1867b89ac2202d7486aa19aedb986adb6d951e")
    for line in manifest.read_text().splitlines():
        expected, name = line.split("  ", 1)
        assert sha256((BASE / name).read_bytes()).hexdigest() == expected, name
    plan = BASE / "plan.md"
    reg = BASE / "registration.json"
    assert sha256(plan.read_bytes()).hexdigest() == read(reg)["plan_sha256"]
    assert sha256(reg.read_bytes()).hexdigest() == read(BASE / "capture/manifest.json")["registration_sha256"]
    prior = {r["criterion"]: tuple(METHODS.index(r[f"layer_{l}"]) for l in LAYERS)
             for r in rows(Path("finer-cap/heterogeneous.csv"))
             if r["phase"] == "long_sixteen" and r["descriptive_choice"] == "observed_minimum_by_layer"}
    assert prior == dict.fromkeys(REQUESTS, (0, 2, 1))
    return prior


def inflate(payload):
    stream = zlib.decompressobj()
    plain = stream.decompress(payload) + stream.flush()
    assert stream.eof and not stream.unused_data and not stream.unconsumed_tail
    return plain


def aligned(n):
    return (n + 127) // 128 * 128


def full_header(header, n):
    magic, code, level, cols, count, raw, packed = struct.unpack_from("<4sBBHQQQ", header)
    assert (magic, level, cols, count, raw) == (b"KZ01", 9, 128, n, n * 256)
    assert 1 <= code <= 7 and not any(header[32:128])
    return code, packed, 128 + aligned(packed)


def check_append_keys(frame, keys):
    code, size, extent = full_header(frame, len(keys))
    assert extent == len(frame) and not any(frame[128 + size:])
    body = np.frombuffer(inflate(frame[128:128 + size]), "u1")
    # Only two layouts win in the append panel.
    if code == 2:
        words = body.reshape(2, -1).T.copy().view("<u2").reshape(128, 128)
    else:
        assert code == 7
        planes = np.unpackbits(body, bitorder="little").reshape(128, 16, 128)
        changes = planes.transpose(2, 0, 1) @ (1 << np.arange(16, dtype="u2"))
        words = np.bitwise_xor.accumulate(changes, axis=0)
    assert np.array_equal(words, keys)


def native(words, shift):
    x = np.ldexp((words.astype("<u4") << 16).view("<f4").astype("f8"), shift)
    assert np.max(np.abs(x)) < 2**53
    y = x.astype("i8")
    assert np.array_equal(x, y)
    return y


def check_cells(frame, keys, bits, ordinal):
    fields = struct.unpack_from("<4sBBBBHHIhHIII32s", frame)
    magic, ver, layout, encoding, flags, nr, dim, seq, grid, pad, size, raw, extent, h = fields
    assert (magic, flags) == ((b"C8F1", 8) if bits == 8 else (b"AFF1", 0))
    assert (ver, nr, dim, seq, pad) == (1, 128, 128, ordinal, 0)
    assert extent == 128 + aligned(size) == len(frame)
    assert not any(frame[64:128]) and not any(frame[128 + size:])
    assert encoding in (0, 1) and layout in (0, 1)
    body = frame[128:128 + size]
    if encoding:
        body = inflate(body)
    assert len(body) == raw == 512 + bits * 2048
    x = native(keys, -grid)
    lo, hi = x.min(0), x.max(0)
    endpoints = np.vstack([keys[x.argmin(0), np.arange(128)], keys[x.argmax(0), np.arange(128)]])
    assert body[:512] == endpoints.tobytes()
    d = np.frombuffer(body[512:], "u1")
    if bits == 8:
        cells = d.reshape(128, 128)
        if layout:
            cells = cells.T
        canonical = cells.tobytes()
    else:
        if layout:
            cells = np.stack((d & 15, d >> 4), axis=1).reshape(128, 128)
        else:
            parts = ((d[:, None] >> np.arange(0, 8, 2)) & 3).reshape(2, 128, 128)
            cells = 4 * parts[0] + parts[1]
        powers = np.array([1, 4, 16, 64], "u1")
        canonical = b"".join((z.reshape(-1, 4) @ powers).astype("u1").tobytes()
                             for z in (cells >> 2, cells & 3))
    assert sha256(body[:512] + canonical).digest() == h
    codes = cells.astype("i8")
    scaled = (x - lo) * (1 << bits)
    assert np.all(codes * (hi - lo) <= scaled) and np.all(scaled <= (codes + 1) * (hi - lo))
    assert np.all(codes == np.minimum((1 << bits) - 1, scaled // np.maximum(hi - lo, 1)))


def archive_costs(folder, keys, method, events):
    """Read published extents and reconstruct every append transfer from empty."""
    prefix = METHODS[method] + "-" if method < 2 else "full_"
    body = METHODS[method] if method < 2 else "append"
    stream = (folder / f"{body}-frames.bin").read_bytes()
    cold = {}
    for g in (127, 128, 129):
        root = (folder / f"{prefix}root-{g}.bin").read_bytes()
        ends = (folder / f"{prefix}ends-{g}.bin").read_bytes()
        stop, span = struct.unpack_from("<QQ", root, 16)
        assert len(root) == 128 and len(ends) == span == aligned(8 * g)
        assert not any(ends[g * 8:])
        offsets = [0, *struct.unpack_from(f"<{g}Q", ends)]
        assert offsets[-1] == stop and offsets[1:] == [ev["end_B"] for ev in events[:g]]
        cold[g] = stop + len(root) + len(ends)
        if method == 1:
            spectral = (folder / f"quadratic-spectrum-{g}.bin").stat().st_size
            assert spectral == 128 + 256 * g + aligned(2 * g)
            cold[g] += spectral
    assert stop == len(stream) and len(events) == 129
    build = 128
    for i, (a, b, ev) in enumerate(zip(offsets[:-1], offsets[1:], events, strict=True)):
        source = keys[128 * i:128 * (i + 1)]
        frame = stream[a:b]
        assert len(ev["candidates"]) == (4 if method < 2 else 7)
        assert min(c["frame_B"] for c in ev["candidates"]) == b - a
        assert ev["eligible_at_rows"] == 128 * (i + 1) + (64 if method < 2 else 0)
        assert b > a and (b - a) % 128 == 0 and ev["start_B"] == a
        if method < 2:
            check_cells(frame, source, 8 if method == 0 else 4, i)
        else:
            check_append_keys(frame, source)
        # Descriptor read and write, directory write and optional prior read.
        delta = source.nbytes + len(frame) + 128 * (3 + bool(i % 16))
        assert delta == sum(ev["writer"].values())
        build += delta
    if method == 1:
        # The spectrum shares the K acquisition. Its radius lines have 64 slots.
        build += 128 + sum(256 + 128 * (3 + bool(i % 64)) for i in range(129))
    return build, cold


def whole_prefix_costs(folder, keys, events):
    bundle = (folder / "whole-frames.bundle").read_bytes()
    assert bundle[:8] == b"SKZF\x01\0\0\0" and int.from_bytes(bundle[8:12], "little") == 32
    payload = inflate(bundle[20:])
    at = old = build = 0
    cold = {}
    entry = struct.Struct("<IIII32s128s")
    for p, ev in zip(POSITIONS, events, strict=True):
        z, diff, length, literal, h, header = entry.unpack_from(payload, at)
        at += entry.size
        n = p + 1
        assert z == p and diff == 256 * (n - old) and literal == 0
        assert payload[at:at + diff] == keys[old:n].tobytes()
        at += diff
        old = n
        code, _, extent = full_header(header, n)
        assert len(ev["candidates"]) == 7
        assert length == extent == min(a["frame_B"] for a in ev["candidates"])
        assert ev["winner"]["id"] == code and ev["winner"]["frame_sha256"] == h.hex()
        assert ev["position"] == p and sum(ev["writer"].values()) == n * 256 + extent
        cold[p] = length
        build += length + 256 * n
    assert at == len(payload)
    return build, cold


def addresses(spec, trace, n):
    a = spec["start_B"]
    data = inflate(trace[a:a + spec["payload_B"]])
    assert sha256(data).hexdigest() == spec["u32le_sha256"]
    ids = struct.unpack(f"<{spec['count']}I", data)
    assert len(set(ids)) == len(ids) and max(ids) < n
    return ids


def cold_prices(folder, archives, whole, prices):
    book = read(folder / "receipt.json")
    trace = (folder / "addresses.zstreams").read_bytes()
    assert book["writer_sha256"] == sha256((folder / "writer.json").read_bytes()).hexdigest()
    offset = 0
    for i, (p, call) in enumerate(zip(POSITIONS, book["calls"], strict=True)):
        n = p + 1
        g, blocks = (n - 64) // 128, n // 128
        assert call["rows"] == n and call["position"] == p
        assert call["query_B"] == 512 and call["FP32_output_B"] == 1024
        for d in call["decisions"]:
            r, m = REQUESTS.index(d["criterion"]), METHODS.index(d["method"])
            assert m < 5 and prices[r, m, i] < 0 and d["status"] == "issued"
            ids = {}
            streams = d["diagnostic_address_streams"]
            for name, spec in sorted(streams.items(), key=lambda e: e[1]["start_B"]):
                assert offset == spec["start_B"]
                offset += spec["payload_B"]
                ids[name] = set(addresses(spec, trace, n))
            values = ids["V_first_paid_order"]
            assert values == ids["head0_retained_order"] | ids["head1_retained_order"]
            assert set(range(128 * g, n)) <= values
            charge = 256 * (len(values) + r * g)
            if m < 2:
                keys = ids["K_first_paid_order"]
                assert values <= keys
                charge += archives[m][g] + 256 * len(keys)
            elif m == 2:
                charge += archives[2][blocks] + 256 * (n % 128)
            else:
                charge += whole[p] if m == 3 else 256 * n
            assert charge == d["cold_B"] == sum(d["sources"].values())
            prices[r, m, i] = charge
    assert offset == len(trace)


def comparison():
    prior = check_inputs()
    # Request, method, position, layer. Populate only from the physical records.
    prices = np.full((2, 6, 32, 3), -1, dtype="i8")
    writes = np.zeros((2, 6, 3), dtype="i8")
    common = 0
    for j, layer in enumerate(LAYERS):
        study = BASE / f"results/layer-{layer:02}"
        fine, full = study / "fine", study / "full"
        with np.load(BASE / f"capture/layer-{layer:02}.npz") as d:
            keys, values, queries = d["key_words"], d["value_words"], d["query_words"]
            assert tuple(d["query_positions"][-32:]) == POSITIONS
        assert keys.shape == values.shape == (16583, 128) and queries.shape == (50, 2, 128)
        common += keys.nbytes + values.nbytes + queries[-32:].nbytes + 32 * 1024
        fw, kw = read(fine / "writer.json"), read(full / "writer.json")
        archives = {}
        for m in range(3):
            events = fw["events"][METHODS[m]] if m < 2 else kw["append_blocks"]
            writes[0, m, j], archives[m] = archive_costs(fine if m < 2 else full, keys, m, events)
        writes[0, 3, j], whole = whole_prefix_costs(full, keys, kw["whole_prefixes"])
        assert (fine / "norms.bin").read_bytes() == (full / "norms.bin").read_bytes()
        norm = 0
        for i in range(129):
            delta = values[128 * i:128 * (i + 1)].nbytes + 256
            assert all(sum(kw["norm_events"][m][i]["writer"].values()) == delta for m in METHODS[2:5])
            assert all(sum(fw["events"][m][i]["norm"].values()) == delta for m in METHODS[:2])
            norm += delta
        writes[1, :5, j] = writes[0, :5, j] + norm
        for folder in (fine, full):
            cold_prices(folder, archives, whole, prices[:, :, :, j])
        for r, request in enumerate(REQUESTS):
            m = prior[request][j]
            prices[r, 5, :, j] = prices[r, m, :, j]
            writes[r, 5, j] = writes[r, m, j]
    assert np.min(prices) > 0 and common == 25_618_944
    sums = prices.sum(axis=3)
    layer_tail = np.quantile(prices, .95, axis=(2, 3), method="inverted_cdf")
    position_tail = np.quantile(sums, .95, axis=2, method="inverted_cdf")
    wins = (sums < sums[:, 2:3, :]).sum(axis=2)
    life = prices.sum(axis=2) + writes
    for row in rows(BASE / "lifecycle.csv"):
        if row["phase"] != "new_32":
            continue
        r, m = REQUESTS.index(row["criterion"]), METHODS.index(row["method"])
        ix = slice(None) if row["layer"] == "all" else LAYERS.index(int(row["layer"]))
        assert int(row["build_B"]) == writes[r, m, ix].sum()
        assert int(row["cold_sum_B"]) == prices[r, m, :, ix].sum()
        assert int(row["including_common_B"]) == (life[r, m, ix] + common // 3).sum()
    text = (PANEL / "qwen.md").read_text()
    for r, label in enumerate(("Mass", "RMS")):
        for m, reader in enumerate(LABELS):
            count = "—" if m == 2 else f"{wins[r, m]}/32"
            total = life[r, m].sum() + common
            row = (f"| {label} | {reader} | {total:,} | {layer_tail[r, m]:,} | "
                   f"{position_tail[r, m]:,} | {count} |")
            assert text.count(row) == 1
            print(row)
        assert life[r, :5].sum(axis=1).argmin() == 0
        assert life[r, 5].sum() < life[r, 0].sum()
        for m in (0, 5):
            assert layer_tail[r, m] > layer_tail[r, 2] and position_tail[r, m] < position_tail[r, 2]
            margin = sums[r, 2] - sums[r, m]
            assert margin.min() > 0
            print(label, LABELS[m], "smallest position saving", margin.min())
        print(label, "earlier choices minus cap8 by layer", life[r, 5] - life[r, 0])
    i = POSITIONS.index(16445)
    diff = prices[1, 5, i] - prices[1, 2, i]
    assert tuple(diff) == (202624, 0, -720512)
    print("RMS at 16445, earlier choices minus append", diff, "sum", diff.sum())


def weight_floors(scores):
    # Each negative exponent has denominator 2^40 times sqrt(128).
    # Decimal sqrt and exp round to nearest, so take their adjacent values.
    # Round division and scaling outwards. Monotonicity uses score < top.
    with localcontext() as ctx:
        ctx.prec = 82
        d = Decimal(128 << 80).sqrt()
        small, large = d.next_minus(), d.next_plus()
        top = int(scores.max())
        weights = []
        for score in scores.tolist():
            if score == top:
                weights.append(1 << 160)
                continue
            a = Decimal(score - top)
            ctx.rounding = ROUND_FLOOR
            lo = int((a / small).exp().next_minus() * (1 << 160))
            ctx.rounding = ROUND_CEILING
            hi = int((a / large).exp().next_plus() * (1 << 160))
            assert 0 <= lo == hi < 1 << 160
            weights.append(lo)
        return weights


def witness(ref):
    layer, pos = ref["layer"], ref["position"]
    assert ref["head"] == 1 and ref["method"] == "cap8"
    folder = BASE / f"results/layer-{layer:02}/fine"
    n = pos + 1
    with np.load(BASE / f"capture/layer-{layer:02}.npz") as archive:
        i = archive["query_positions"].tolist().index(pos)
        q = native(archive["query_words"][i, 1], 14)
        k = native(archive["key_words"][:n], 26)
        v = native(archive["value_words"][:n], 30)
    assert int(np.max(np.abs(k))) * sum(map(abs, q.tolist())) < 2**63
    ws = weight_floors(k @ q)
    tickets = [w >> 107 for w in ws]
    norm = sum(ws)
    cols = [col.tolist() for col in v.T]
    nums = [sum(x * w for x, w in zip(col, ws)) for col in cols]
    signs = [(sum(min(0, x) for x in col), sum(max(0, x) for x in col)) for col in cols]
    energy = sum(sum(x * x * w for x, w in zip(col, ws)) for col in cols)
    high_energy = energy + sum(sum(x * x for x in col) for col in cols)
    assert energy > 0
    trace = (folder / "addresses.zstreams").read_bytes()
    calls = read(folder / "receipt.json")["calls"]
    call, = [c for c in calls if c["position"] == pos]
    expected = {r["criterion"]: r for r in ref["results"]}
    assert set(expected) == set(REQUESTS)
    for row in call["decisions"]:
        if row["method"] != "cap8":
            continue
        kind = row["criterion"]
        head = row["heads"][1]
        spec = row["diagnostic_address_streams"]["head1_retained_order"]
        ids = addresses(spec, trace, n)
        den = sum(tickets[i] for i in ids)
        assert den == head["retained_lower_ticks"] > 0
        raw = bytes.fromhex(head["FP32_words_little_endian_hex"])
        outputs = np.frombuffer(raw, "<f4")
        assert len(outputs) == 128 and np.isfinite(outputs).all()
        miss = norm - sum(ws[i] for i in ids)
        mass = [10**8 * miss // (norm + n), (10**8 * (miss + n - len(ids)) + norm - 1) // norm]
        low = high = Fraction(0)
        for j, y in enumerate(outputs):
            ideal = Fraction(sum(tickets[i] * cols[j][i] for i in ids), den << 30)
            exact = Fraction(float(y))
            # Every checked result is strictly closer than either FP32 neighbor.
            for direction in (-np.inf, np.inf):
                neighbor = Fraction(float(np.nextafter(y, np.float32(direction))))
                assert abs(exact - ideal) < abs(neighbor - ideal)
            a, b = signs[j]
            # The true scaled numerator belongs to [nums+a, nums+b].
            # The original weight sum belongs to [norm, norm+n].
            term = (1 << 30) * exact
            lo = norm * term + min(0, n * term) - (nums[j] + b)
            hi = norm * term + max(0, n * term) - (nums[j] + a)
            low += max(0, lo, -hi)**2
            high += max(abs(lo), abs(hi))**2
        rms = [isqrt(low * 10**16 // ((norm + n) * high_energy)),
               isqrt(high * 10**16 // (norm * energy)) + 1]
        assert expected.pop(kind) == dict(criterion=kind, retained=len(ids), mass_x1e8=mass,
                                          error_over_original_RMS_x1e8=rms,
                                          FP32_sha256=sha256(raw).hexdigest())
        if kind == REQUESTS[0]:
            assert mass[1] < 2_500_000 and (layer != 27 or rms[0] > 5_000_000)
        else:
            assert rms[1] < 5_000_000 and (layer != 13 or mass[0] > 2_500_000)
        print(layer, pos, kind, "retained", len(ids), "mass x 1e8", mass, "error/RMS x 1e8", rms)
    assert not expected


if __name__ == "__main__":
    comparison()
    refs = read(PANEL / "qwen-audit/cross.json")
    assert sorted((r["layer"], r["position"]) for r in refs) == [(13, 16569), (27, 16580)]
    for ref in refs:
        witness(ref)

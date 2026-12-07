
import gzip
import json
from pathlib import Path
import struct
import sys

import numpy as np

from audit_paid_signed import Paid
from check_mass_formats import DeflateCache, DeflateReader
from replay_signed_prefix import SignedCache, SignedPlan
import replay_split_prefix as base
import replay_kv_progressive_key_mass as packed


ROOT = Path(__file__).resolve().parent.parent
LAYOUT = (0, 1, 2, 3, 7)
ARM = "row/signed/0-1-2-3-7"


def load(path):
    with gzip.open(path, "rt") as source:
        return json.load(source)


class TracedPaid(Paid):
    def __init__(self, *args):
        self.opened_rows = {stage: set() for stage in LAYOUT[1:]}
        super().__init__(*args)

    def open(self, ids, stage, next_stage):
        self.opened_rows[next_stage].update(int(i) for i in ids)
        return super().open(ids, stage, next_stage)


def geometry(cache, paid, words, exact_test):
    n, _ = struct.unpack_from("<QQ", cache.metadata)
    assert n == len(words)
    entries = struct.unpack_from("<" + "Q" * (n // 128 + 1), cache.metadata, 16)
    fixed = len(cache.metadata) + 256 * len(paid.tail)
    addresses = set()
    for page, entry in enumerate(entries[:-1]):
        start, head_lines = divmod(entry, 65536)
        end = entries[page + 1] // 65536
        assert start % 128 == end % 128 == 0
        if head_lines == 65535:
            assert end - start == 32768
            fixed += 32768
            assert np.all(paid.level[page * 128:(page + 1) * 128] == 7)
            continue
        head_end = start + head_lines * 128
        assert end - head_end == 14336
        fixed += head_lines * 128
        offset = head_end
        for prev, stage in zip(LAYOUT, LAYOUT[1:]):
            width = 16 * (stage - prev)
            selected_rows = [i % 128 for i in paid.opened_rows[stage] if i // 128 == page]
            seen = set()
            for row in selected_rows:
                first, last = row * width // 128, ((row + 1) * width - 1) // 128
                seen.update(range(first, last + 1))
            assert seen == set(np.flatnonzero(paid.bands[stage].loaded[page]))
            assert paid.bands[stage].starts[page] == offset
            for line in seen:
                address = offset + 128 * line
                assert address not in addresses
                addresses.add(address)
            offset += 128 * width
        assert offset == end
    assert fixed == paid.fixed
    assert fixed + len(addresses) * 128 == paid.bytes
    for stage in LAYOUT:
        use = paid.level == stage
        columns = paid.widths[stage][use]
        if use.any():
            low_bits = (np.left_shift(np.uint16(1), columns) - 1).astype(np.uint16)
            assert np.array_equal(paid.prefix[use], words[use] & ~low_bits)
    if exact_test:
        assert np.all(paid.level == 7)
        assert paid.bytes == len(cache.metadata) + len(cache.stream) + len(paid.tail) * 256
    return len(addresses)


def signed_cache(words):
    plan = SignedPlan.encode(words)
    exp = ((words >> 7) & 255).astype(np.uint8)
    widths = base.exact_widths(exp, LAYOUT, "row")
    return SignedCache.encode(words, widths, plan, LAYOUT, "row"), plan, widths


def append_boundary():
    rng = np.random.default_rng(2207)
    exp = rng.integers(0, 255, (384, 128), dtype=np.uint16)
    exp[:128] = 127
    exp[256:] = 121
    mantissa = rng.integers(0, 128, (384, 128), dtype=np.uint16)
    sign = rng.integers(0, 2, (384, 128), dtype=np.uint16) << 15
    words = (exp << 7) | mantissa | sign
    words[0, :6] = [0, 0x8000, 1, 0x8001, 0x7f7f, 0xff7f]
    previous = None
    for n in (128, 256, 384):
        cache, plan, _ = signed_cache(words[:n])
        full, level, read = cache.read()
        assert np.array_equal(full, words[:n])
        assert (level == 7).all()
        assert read == len(cache.metadata) + len(cache.stream)
        if previous:
            count = (n // 128) - 1
            assert cache.stream.startswith(previous.stream)
            endpoint = 16 + 8 * count
            assert cache.metadata[16:endpoint] == previous.metadata[16:endpoint]
            old_stop = struct.unpack_from("<Q", previous.metadata, endpoint)[0] // 65536
            new_start = struct.unpack_from("<Q", cache.metadata, endpoint)[0] // 65536
            assert old_stop == new_start == len(previous.stream)
        previous = cache
    assert plan.raw_pages.tolist() == [False, True, False]
    one = {stage: np.zeros((3, 16 * (stage - prev)), bool)
           for prev, stage in zip(LAYOUT, LAYOUT[1:])}
    for stage in LAYOUT[1:]:
        one[stage][0, 0 if stage < 7 else 2] = True
    partial, row_level, byte_count = cache.read(one)
    assert np.flatnonzero(row_level[:128] == 7).tolist() == [4, 5]
    assert np.all(row_level[128:256] == 7) and np.all(row_level[256:] == 0)
    assert np.array_equal(partial[row_level == 7], words[row_level == 7])
    assert byte_count == sum(plan.fixed(0, len(words))) + 4 * 128
    # Identical scores force exact keys, including all packed refinements.
    q = np.zeros((2, 128), dtype=np.float64)
    tail = np.zeros((1, 128), dtype=np.float64)
    reader = TracedPaid(cache, LAYOUT, q, tail)
    expected = base.scores(q, np.vstack((base.li.decode(words), tail)))
    pivot = reader.pivot()
    assert np.array_equal(pivot[0], expected[0].max(1))
    assert np.array_equal(pivot[1], expected[1].max(1))
    assert geometry(cache, reader, words, exact_test=True) == 224
    print("Signed append boundary and raw fallback passed; single short-band line completes eight rows, final-band line two.", flush=True)


def signed_sample(captures, manifest, archive, stops):
    receipt = load(ROOT / "prefix" / "signed-panel.json.gz")
    panel = {base.identity(row): row for row in receipt["rows"]}
    physical = load(ROOT / "prefix" / "signed-physical.json.gz")
    chosen = {base.identity(row) for row in physical["rows"]}
    for workload in ("pg19", "ruler"):
        rows = [r for r in receipt["rows"] if r["workload"] == workload]
        chosen.add(base.identity(max(rows, key=lambda r: r["methods"][ARM]["excess_over_sample_floor"] / r["pool"])))
    result = []
    for pi, prompt in enumerate(manifest["prompts"]):
        name = prompt["id"]
        for file, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[-1])
            cases = sorted(k for k in chosen if k[:2] == (name, layer))
            if not cases:
                continue
            qwords, kwords, _ = base.read_operands(captures, prompt, file, expected)
            compiled = {}
            for key in cases:
                known = panel[key]
                n, m, offset, group = (known[k] for k in ("n", "pool", "offset", "group"))
                words = kwords[:m, group]
                if (m, group) not in compiled:
                    compiled[m, group] = signed_cache(words)
                cache, plan, widths = compiled[m, group]
                q = base.li.decode(qwords[offset, group * 6:group * 6 + 6])
                tail = base.li.decode(kwords[m:n, group])
                u = 1. - np.random.Generator(np.random.PCG64(
                    np.random.SeedSequence([7, pi, layer, group, key[-1]]))).random(m)
                reader = TracedPaid(cache, LAYOUT, q, tail)
                pivot = reader.pivot()
                levels = np.array(known["levels"])
                events, heavy = reader.entry_and_heavy(u, levels, pivot)
                # The captured exact keys are first used here, after decisions.
                assert base.digest(events.astype("<u2")) == known["censored_first_entry_sha256"]
                assert base.digest(heavy) == known["exact_heavy_sha256"]
                sample = (events < base.END).any(0)
                assert base.digest(sample) == known["exact_sample_sha256"]
                key_bytes = reader.bytes
                assert key_bytes == known["methods"][ARM]["paid_key_bytes"]
                line_count = geometry(cache, reader, words, exact_test=False)
                keys = base.li.decode(kwords[:n, group])
                cuts, p_lo, p_hi, raw_lo, raw_hi = base.make_cuts(
                    q, words, keys, n, levels, u, widths, events)
                assert np.array_equal(pivot[0], p_lo) and np.array_equal(pivot[1], p_hi)
                ledger, masks, _ = base.ledger(LAYOUT, cuts, plan, n, m, sample, heavy, q, keys,
                                               p_lo, p_hi, raw_lo, raw_hi, u, levels, events, False)
                assert key_bytes == ledger["paid_key_bytes"]
                differing = {stage: int(np.count_nonzero(reader.bands[stage].loaded != mask))
                             for stage, mask in masks.items()}
                print("signed", key, key_bytes, line_count, differing, flush=True)
                result.append((key, key_bytes, line_count, differing))
    return result


def mass_mask_sum():
    paired = load(ROOT / "mass" / "paired.json.gz")
    formats = load(ROOT / "mass" / "formats.json.gz")
    rows = {base.identity(row): row for row in paired["rows"]}
    layouts = {(r["prompt"], r["layer"], r["group"], r["pool"]): r["layouts"]
               for r in formats["layouts"]}
    for row in formats["rows"]:
        c = rows[base.identity(row)]
        m, n = c["pool"], c["n"]
        assert c["raw_page_bytes"] == 0
        arms = {"sample": c["sample"]}
        for denominator in ("40", "20"):
            group = c["arms"][denominator]
            arms["pure" + denominator] = group["pure"]
            arms["joint" + denominator] = group["joint"]
        for arm, record in arms.items():
            packed_mask = bytes.fromhex(record["opened_hex"])
            assert len(packed_mask) * 8 == m // 2
            opened = int.from_bytes(packed_mask, "little").bit_count()
            assert opened == record["lines"]
            assert n * 256 == row["dense"]
            assert (n - m) * 256 == c["tail_bytes"]
            for codec, format_row in row["treatments"].items():
                layout = layouts[row["prompt"], row["layer"], row["group"], m][codec]
                assert layout["raw"] == 0
                assert format_row["packed"] == layout["packed"] + c["tail_bytes"]
                assert format_row["keys"][arm] == (
                    layout["fixed"] + layout["prefix"] + c["tail_bytes"] + 128 * opened)
                if codec == "original":
                    assert format_row["keys"][arm] == record["paid_key_bytes"]
    assert len(rows) == 256
    print("Mass receipt masks and byte arithmetic agree on 256 calls, five arms and three formats.", flush=True)


def sparse_mass(captures, manifest):
    paired = load(ROOT / "mass" / "paired.json.gz")
    rows = {base.identity(row): row for row in paired["rows"]}
    formats = {base.identity(row): row for row in load(ROOT / "mass" / "formats.json.gz")["rows"]}
    for prompt in (manifest["prompts"][0], manifest["prompts"][4]):
        file, digest = next(iter(prompt["layer_file_sha256"].items()))
        layer = int(Path(file).stem.rsplit("_", 1)[-1])
        qwords, keys, _ = base.read_operands(captures, prompt, file, digest)
        for group in (0, 1):
            for offset in (0, 63):
                identity = prompt["id"], layer, group, prompt["query_positions"][offset]
                row = rows[identity]
                format_row = formats[identity]
                n, m = row["n"], row["pool"]
                words = keys[:m, group]
                q = base.li.decode(qwords[offset, group * 6: group * 6 + 6])
                tail = base.li.decode(keys[m:n, group])
                cache = DeflateCache()
                first = packed.Cache(first_dictionary=True)
                for start in range(0, m, 371):
                    cache.append(words[start:start + 371])
                    first.append(words[start:start + 371])
                reader = DeflateReader(cache)
                reference = packed.Reader(first)
                prefix = [reader.peek(page) for page in range(m // 128)]
                for page, (word, widths) in enumerate(prefix):
                    ref_word, ref_widths = reference.peek(page)
                    assert np.array_equal(word, ref_word)
                    assert np.array_equal(widths, ref_widths)
                    stop = int(reader.entries[page + 1]) >> 16
                    start = (int(reference.entries[page]) >> 16) + packed.PREFIX_BYTES
                    assert bytes(reader.stream[stop - 8192:stop]) == bytes(reference.stream[start:start + 8192])
                lo_word = np.concatenate([word for word, _ in prefix])
                hi_word = np.concatenate([word | ((1 << width) - 1).astype(np.uint16)
                                          for word, width in prefix])
                a, b = base.li.decode(lo_word), base.li.decode(hi_word)
                _, hi = base.box_scores(q, np.minimum(a, b), np.maximum(a, b))
                tail_lo, tail_hi = base.scores(q, tail)
                shift = np.maximum(hi[1].max(1), tail_hi.max(1))
                assert np.array_equal(shift, row["mass_shift"])
                unknown_hi = base.exp_bounds(base.down(hi[1] - shift[:, None]),
                                             base.up(hi[1] - shift[:, None]))[1]
                unknown_hi = np.minimum(unknown_hi, 1.)
                pair_hi = base.up(unknown_hi[:, ::2] + unknown_hi[:, 1::2])
                for name, denom, kind in (("joint40", "40", "joint"), ("pure20", "20", "pure")):
                    arm = row["arms"][denom][kind]
                    opened = np.unpackbits(np.frombuffer(bytes.fromhex(arm["opened_hex"]), dtype="u1"),
                                           bitorder="little").astype(bool)
                    reader.suffix = 0
                    actual = []
                    for page, (word, widths) in enumerate(prefix):
                        chosen = np.flatnonzero(opened[64 * page:64 * (page + 1)])
                        decoded = reader.reveal(page, word, widths, chosen)
                        known = words[128 * page:128 * (page + 1)].reshape(64, 2, 128)
                        assert np.array_equal(decoded, known[chosen].reshape(-1, 128))
                        actual.append(decoded)
                    keep = np.vstack((tail, base.li.decode(np.concatenate(actual))))
                    retained_lo = base.scores(q, keep)[0]
                    low_mass = base.exp_bounds(base.down(retained_lo - shift[:, None]),
                                               base.up(retained_lo - shift[:, None]))[0]
                    from kv_cert_intervals import positive_sum_bounds
                    d_lo = positive_sum_bounds(low_mass, axis=1)[0]
                    u_hi = positive_sum_bounds(pair_hi[:, ~opened], axis=1)[1]
                    cap = base.up(u_hi / base.down(d_lo + u_hi))
                    assert np.all(cap <= base.down(1. / int(denom)))
                    assert reader.fixed + reader.prefix + reader.suffix + (n - m) * 256 == format_row[
                        "treatments"]["deflate"]["keys"][name]
                print("mass sparse", identity, flush=True)


def main():
    captures, manifest_path, archive, stops = map(Path, sys.argv[1:])
    manifest = json.loads(manifest_path.read_text())
    append_boundary()
    mass_mask_sum()
    sparse_mass(captures, manifest)
    result = signed_sample(captures, manifest, archive, stops)
    note = dict(signed_calls=len(result), differing_masks=sum(any(d.values()) for _, _, _, d in result),
                result=result)
    (ROOT / "review-compressed" / "geometry.json").write_text(json.dumps(note, indent=2) + "\n")


if __name__ == "__main__":
    main()


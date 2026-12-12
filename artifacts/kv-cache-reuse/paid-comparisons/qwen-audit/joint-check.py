"""Independent original-word and pre-observer gate check. Run from the repository root."""
from decimal import Decimal, localcontext
from hashlib import sha256
from math import isqrt
from pathlib import Path
import csv
import json
import zlib

import numpy as np

ROOT = Path("artifacts/kv-cache-reuse")
ARCHIVE = ROOT / "li-k-search/seal-boundary"
EXPECTED = ROOT / "paid-comparisons/qwen-audit/joint.json"
POSITIONS = [*range(16439, 16455), *range(16567, 16583)]
METHODS = ("cap8", "quadratic", "append_complete_blocks", "whole_prefix_seven", "raw_K")
MASS, RMS = "mass_1_over_40", "RMS_value"
ROUTE = {0: METHODS[0], 13: METHODS[2], 27: METHODS[1]}
TICK = 1 << 53


def digest(data):
    return sha256(data).hexdigest()


def scaled(words):
    """Make an exact integer array by promoting the original BF16 bits."""
    x = (words.astype("<u4") << 16).view("<f4").astype(np.float64)
    assert np.all(np.isfinite(x))
    exponent = int(np.frexp(x[x != 0])[1].min()) - 8
    z = np.ldexp(x, -exponent).astype(np.int64)
    assert np.array_equal(np.ldexp(z, exponent), x)
    return z, exponent


def tickets(k, q, exponent):
    assert int(abs(k).max()) * sum(map(abs, q.tolist())) < 1 << 62
    dots = k @ q
    with localcontext() as ctx:
        ctx.prec = 36
        den = Decimal(128 << (-2 * exponent)).sqrt()
        lower, upper = den.next_minus(), den.next_plus()
        floors = []
        for delta in (dots - dots.max()).tolist():
            if delta == 0:
                floors.append(TICK)
                continue
            # Negative dividend. Expand each rounded operation by one decimal step.
            d = Decimal(delta)
            lo = ((d / lower).next_minus().exp().next_minus() * TICK).next_minus()
            hi = ((d / upper).next_plus().exp().next_plus() * TICK).next_plus()
            assert 0 <= lo <= hi and int(lo) == int(hi) < TICK
            floors.append(int(lo))
    return np.array(floors, dtype=np.int64)


def moment(t, v):
    # Split weights into 12-bit limbs to make every integer dot exact in int64.
    assert len(t) * 4095 * int(abs(v).max()) < 1 << 63
    limbs = [(t >> b) & 4095 for b in range(0, 54, 12)]
    products = (np.stack(limbs) @ v).tolist()
    return [sum(x << (12 * i) for i, x in enumerate(col)) for col in zip(*products)]


def units(vector):
    return [int(x) for x in np.ldexp(vector.astype(np.float64), 149)]


def dense(t, v, energy, shift):
    a = sum(t.tolist())
    b = sum(w * e for w, e in zip(t.tolist(), energy, strict=True))
    assert a > 0 and b > 0
    return a, b, [x << shift for x in moment(t, v)], isqrt(max(energy)) + 1


def test_head(t, v, info, retained, key_ids, shift, head, fine):
    a, b, m, radius = info
    kept = np.zeros(len(t), dtype=bool)
    kept[retained] = True
    ceiling = t + (t != TICK)
    lower = sum(t[kept].tolist())
    omitted = sum(ceiling[~kept].tolist())
    assert omitted == head["dense_omitted_upper_ticks"]
    if fine:
        bought = np.zeros(len(t), dtype=bool)
        bought[key_ids[:head["source_keys_at_stop"]]] = True
        assert bought[retained].all() and t[bought].max() == TICK
        unknown = head["unknown_mass_bound_at_checkpoint"]
        assert unknown >= sum(ceiling[~bought].tolist())
        u = unknown + sum(ceiling[bought & ~kept].tolist())
        assert u == head["unopened_upper_ticks"] and lower == head["retained_lower_ticks"]
        assert len(retained) == head["retained_rows"]
    else:
        u = omitted
        assert u == head["unopened_upper"] and lower == head["retained_floor"]
    gate = 39 * u <= lower
    mass_ok = 39 * omitted <= lower
    assert mass_ok or 39 * (a - lower) > sum(ceiling[kept].tolist())
    assert not gate or mass_ok

    data = bytes.fromhex(head["FP32_words_little_endian_hex"])
    assert len(data) == 512 and digest(data) == head["FP32_sha256"]
    y = np.frombuffer(data, "<f4")
    assert np.all(np.isfinite(y))
    emitted = units(y)
    below = units(np.nextafter(y, np.float32(-np.inf)))
    above = units(np.nextafter(y, np.float32(np.inf)))
    for num, lo, z, hi, word in zip(moment(t[kept], v[kept]), below, emitted, above,
                                    y.view("<u4").tolist(), strict=True):
        twice = num << (shift + 1)
        left, right = lower * (lo + z), lower * (z + hi)
        assert left < twice < right or (word % 2 == 0 and twice in (left, right))

    # Bound the entire residual vector with one Euclidean perturbation radius.
    r = isqrt(sum((x - a * z)**2 for x, z in zip(m, emitted, strict=True)))
    spread = int(np.count_nonzero(t != TICK))
    slack = spread * (radius + isqrt(sum(z*z for z in emitted)) + 1)
    rms_ok = (20 * (r + 1 + slack))**2 <= a * b
    high = (a + spread) * (b + spread * radius**2)
    assert rms_ok or (20 * max(r - slack, 0))**2 > high
    return mass_ok, rms_ok, gate


def check_rms_gate(head, fine):
    fields = (("retained_lower_ticks", "unopened_upper_ticks", "retained_rounding_allowance_ticks",
               "retained_lower_weight_times_norm", "retained_lower_weight_times_squared_norm",
               "retained_rounding_times_norm", "unopened_upper_weight_times_norm") if fine else
              ("retained_floor", "unopened_upper", "rounding_allowance", "retained_norm",
               "retained_norm2", "rounding_norm", "unopened_norm_upper"))
    a, u, rounding, norm, energy, delta, other = (head[k] for k in fields)
    assert a > 0 and min(u, rounding, norm, energy, delta, other) >= 0
    loss = u + rounding
    if u or 512 * loss > a:
        assert 0 < energy and loss <= a
        error = a * (other + delta) + loss * norm
        assert (64500 * error)**2 <= 2944**2 * a**3 * energy


def addresses(row, blob, n):
    arrays = {}
    for name, spec in row["diagnostic_address_streams"].items():
        off = spec["start_B"]
        data = zlib.decompress(blob[off:off+spec["payload_B"]])
        assert digest(data) == spec["u32le_sha256"]
        ids = np.frombuffer(data, "<u4")
        assert len(ids) == len(np.unique(ids)) == spec["count"] and ids.max() < n
        arrays[name] = ids
    return arrays


def layer(number):
    label = f"layer-{number:02}"
    with np.load(ARCHIVE / "capture" / f"{label}.npz") as words:
        assert words["query_positions"].tolist()[18:] == POSITIONS
        raw_k, raw_v = words["key_words"], words["value_words"]
        k, ek = scaled(raw_k)
        q, eq = scaled(words["query_words"][18:])
        v, ev = scaled(raw_v)
    shift = ev + 149
    energy = [sum(x*x for x in row) << (2 * shift) for row in v.tolist()]
    batches = []
    for side in ("fine", "full"):
        base = ARCHIVE / "results" / label / side
        receipt = json.loads((base / "receipt.json").read_bytes())
        assert receipt["layer"] == number
        assert [c["position"] for c in receipt["calls"]] == POSITIONS
        batches.append((receipt["calls"], (base / "addresses.zstreams").read_bytes()))
    counts = {m: [0, 0, 0] for m in METHODS}
    missed = []
    for i, pos in enumerate(POSITIONS):
        n = pos + 1
        ts = [tickets(k[:n], h, ek + eq) for h in q[i]]
        original = [dense(t, v[:n], energy[:n], shift) for t in ts]
        seen = {}
        full_hash = digest(raw_k[:n].tobytes())
        for calls, blob in batches:
            for row in calls[i]["decisions"]:
                method, kind = row["method"], row["criterion"]
                assert row["status"] == "issued" and (method, kind) not in seen
                table = addresses(row, blob, n)
                fine = method in METHODS[:2]
                keys = table.get("K_first_paid_order")
                vals = table["V_first_paid_order"]
                paid = row["sources"]
                assert sum(paid.values()) == row["cold_B"]
                assert paid["original_V_B" if fine else "selected_original_V_B"] == 256 * len(vals)
                assert paid["value_norm_metadata_B" if fine else "norm_B"] == (
                    256 * ((n - 64) // 128) if kind == RMS else 0)
                if fine:
                    assert paid["original_K_B"] == 256 * len(keys)
                    assert digest(raw_k[np.sort(keys)]) == row["postdecision_original_K_words_in_ID_order_sha256"]
                    assert digest(raw_v[np.sort(vals)]) == row["postdecision_original_V_words_in_ID_order_sha256"]
                else:
                    assert row["decoded_full_K_rows"] == n and row["decoded_full_K_sha256"] == full_hash
                ids = [table[f"head{h}_retained_order"] for h in range(2)]
                assert np.array_equal(np.union1d(*ids), np.sort(vals))
                tests = []
                for h, head in enumerate(row["heads"]):
                    assert digest(ids[h]) == head["retained_ID_order_sha256" if fine else "order"]
                    if fine:
                        count = head["source_keys_at_stop"]
                        assert count == row["opening"]["initial_K"] + head["additional_K_probes"] <= len(keys)
                    tests.append(test_head(ts[h], v[:n], original[h], ids[h], keys, shift, head, fine))
                    if kind == RMS:
                        check_rms_gate(head, fine)
                        if method == "quadratic" and not tests[-1][2]:
                            missed.append((pos, h))
                            if (number, pos, h) == (0, 16448, 1):
                                assert count == 3472 and len(ids[h]) == 304
                                a = head["retained_lower_ticks"]
                                u = head["unopened_upper_ticks"]
                                partial = head["unknown_mass_bound_at_checkpoint"]
                                assert 39 * partial <= a < 39 * u and tests[-1][0]
                                print("Layer 0, position 16448, head 1", a, partial, u,
                                      head["dense_omitted_upper_ticks"])
                assert len(tests) == 2
                both_mass, both_rms, both_gate = map(all, zip(*tests))
                seen[method, kind] = [(digest(x), head["FP32_sha256"]) for x, head in zip(ids, row["heads"])]
                if kind == MASS:
                    assert both_mass and both_gate
                    counts[method][0] += int(not both_rms)
                else:
                    assert kind == RMS and both_rms
                    counts[method][1] += int(not both_mass)
                    counts[method][2] += int(both_gate)
        assert len(seen) == 10
        for kind in (MASS, RMS):
            assert seen[METHODS[2], kind] == seen[METHODS[3], kind] == seen[METHODS[4], kind]
    assert len(missed) == {0: 5, 13: 14, 27: 0}[number]
    if number == 0:
        assert (16448, 1) in missed
    return counts


def main():
    assert digest((ARCHIVE / "evidence.sha256").read_bytes()) == (
        "d917d6c1c30ed81b8a09f2e5183bc4069ecd7e1ae7417deff1a545eb5f4dddf1")
    for line in (ARCHIVE / "evidence.sha256").read_text().splitlines():
        pin, name = line.split(None, 1)
        if name.endswith((".npz", "receipt.json", "addresses.zstreams", "lifecycle.csv")):
            assert digest((ARCHIVE / name).read_bytes()) == pin
    with (ARCHIVE / "lifecycle.csv").open() as ledger:
        totals = {(r["method"], r["criterion"]): int(r["including_common_B"]) for r in csv.DictReader(ledger)
                  if r["phase"] == "new_32" and r["layer"] == "all"}
    for request in (MASS, RMS):
        assert totals["cap8", request] < totals["quadratic", request]
    columns = ("mass_outputs_failing_RMS", "RMS_outputs_failing_mass", "RMS_outputs_passing_paid_mass_gate")
    results = {n: layer(n) for n in ROUTE}
    target = json.loads(EXPECTED.read_bytes())
    assert target["two_head_calls_per_method_per_request"] == 96
    for n, counts in results.items():
        assert {m: dict(zip(columns, c)) for m, c in counts.items()} == target["by_layer"][str(n)]
    for method in (*METHODS, "preselected_layer_route"):
        cells = [results[n][method if method in METHODS else ROUTE[n]] for n in results]
        totals = list(map(sum, zip(*cells)))
        assert dict(zip(columns, totals)) == target["totals"][method]
        print(method, *totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

"""Check both properties of each issued Qwen vector on the two new bursts.

Run from the repository root with NumPy and assertions enabled. This is a
postdecision audit with every original row. It never changes a reader's stop.
"""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
import struct
import zlib

import numpy as np

from cross import TICK, bf16, binary32_units, bounds, sha, tickets

ROOT = Path(__file__).resolve().parents[2] / "li-k-search" / "seal-boundary"
LAYERS = (0, 13, 27)
POSITIONS = (*range(16439, 16455), *range(16567, 16583))
MASS, RMS = "mass_1_over_40", "RMS_value"
FULL = "append_complete_blocks"
METHODS = ("cap8", "quadratic", FULL, "whole_prefix_seven", "raw_K")
ROUTE = {0: "cap8", 13: FULL, 27: "quadratic"}


def original(k, q, v):
    """Return ticket floors, denominator, score-weighted value and energy enclosures."""
    k, ke = bf16(k)
    q, qe = bf16(q)
    v, ve = bf16(v)
    assert int(np.abs(k).max()) * sum(map(abs, q.tolist())) < 2**62
    dot = k @ q
    t = tickets(dot.max() - dot, ke + qe)
    assert len(t) == len(v) and max(t) == TICK
    shift = ve + 149
    assert shift >= 0
    centers, widths = [], []
    energy = extra = 0
    for col in v.T:
        xs = col.tolist()
        squares = [x*x for x in xs]
        centers.append(sum(a*x for a, x in zip(t, xs)) << shift)
        widths.append(sum(map(abs, xs)) << shift)
        energy += sum(a*s for a, s in zip(t, squares))
        extra += sum(squares)
    assert energy > 0
    return t, sum(t), centers, widths, energy << (2*shift), (energy + extra) << (2*shift)


def passes(interval, threshold):
    lower, upper = interval
    assert upper <= threshold or lower > threshold, ("ambiguous threshold", interval, threshold)
    return upper <= threshold


def measure(physical, row, stream, h):
    t, total, centers, widths, energy_lo, energy_hi = physical
    n = len(t)
    head = row["heads"][h]
    info = row["diagnostic_address_streams"][f"head{h}_retained_order"]
    start = info["start_B"]
    payload = zlib.decompress(stream[start:start + info["payload_B"]])
    assert sha(payload) == info["u32le_sha256"]
    ids = struct.unpack(f"<{info['count']}I", payload)
    assert len(set(ids)) == len(ids) and max(ids) < n
    a = sum(t[i] for i in ids)
    assert a == head.get("retained_lower_ticks", head.get("retained_floor")) and a > 0
    u = head.get("unopened_upper_ticks", head.get("unopened_upper"))
    miss = total - a
    assert u >= miss + n - len(ids) - (t.count(TICK) - sum(t[i] == TICK for i in ids))
    mass = bounds(miss, total + n, miss + n - len(ids), total)
    output = bytes.fromhex(head["FP32_words_little_endian_hex"])
    assert sha(output) == head["FP32_sha256"]
    lo = hi = 0
    for word, center, width in zip(struct.unpack("<128I", output), centers, widths, strict=True):
        y = binary32_units(word)
        magnitude = abs(center - total*y)
        radius = width + n*abs(y)
        lo += max(0, magnitude - radius)**2
        hi += (magnitude + radius)**2
    rms = bounds(lo, (total + n)*energy_hi, hi, total*energy_lo, sqrt=True)
    mass_ok, rms_ok = passes(mass, 2_500_000), passes(rms, 5_000_000)
    priced_mass = 39*u <= a
    assert not priced_mass or mass_ok
    if row["criterion"] == MASS:
        assert priced_mass and mass_ok
    else:
        assert row["criterion"] == RMS and rms_ok
    return mass_ok, rms_ok, priced_mass, info["u32le_sha256"], head["FP32_sha256"]


def layer_counts(layer):
    counts = {method: Counter() for method in METHODS}
    tag = f"layer-{layer:02}"
    recordings = []
    for side in ("fine", "full"):
        path = ROOT / "results" / tag / side
        calls = json.loads((path / "receipt.json").read_bytes())["calls"]
        assert [r["position"] for r in calls] == list(POSITIONS)
        recordings.append((calls, (path / "addresses.zstreams").read_bytes()))
    with np.load(ROOT / "capture" / (tag + ".npz")) as words:
        k, q, v, pos = (words[f] for f in ("key_words", "query_words", "value_words", "query_positions"))
    assert pos[18:].tolist() == list(POSITIONS)
    for i, p in enumerate(POSITIONS):
        n = p + 1
        actual = [original(k[:n], q[18+i, h], v[:n]) for h in range(2)]
        paired = {}
        for calls, stream in recordings:
            for row in calls[i]["decisions"]:
                method, kind = row["method"], row["criterion"]
                assert row["status"] == "issued" and (method, kind) not in paired
                answers = [measure(actual[h], row, stream, h) for h in range(2)]
                paired[method, kind] = answers
                c = counts[method]
                if kind == MASS:
                    c["mass_outputs_failing_RMS"] += int(not all(x[1] for x in answers))
                else:
                    c["RMS_outputs_failing_mass"] += int(not all(x[0] for x in answers))
                    c["RMS_outputs_passing_paid_mass_gate"] += int(all(x[2] for x in answers))
        assert len(paired) == len(METHODS)*2
        for kind in (MASS, RMS):
            assert all(paired[method, kind] == paired[FULL, kind] for method in METHODS[3:])
    return counts


def report(layers):
    by_layer = {layer: layer_counts(layer) for layer in layers}
    totals = {}
    for method in (*METHODS, "preselected_layer_route"):
        bill = Counter()
        for layer in layers:
            choice = ROUTE[layer] if method == "preselected_layer_route" else method
            bill.update(by_layer[layer][choice])
        totals[method] = bill
    return dict(two_head_calls_per_method_per_request=len(layers)*len(POSITIONS),
                by_layer=by_layer, totals=totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--layer", type=int, choices=LAYERS)
    args = parser.parse_args()
    print(json.dumps(report(LAYERS if args.layer is None else (args.layer,)), sort_keys=True, indent=2))

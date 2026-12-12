"""Tiny BF16 controls for the paid short reader. Run from the repository root."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parents[2]))
from short import query
from short_walk import Compiler
from oracle16 import compare
from calibrate import BASE, PHASE, PHASES
from dyadic_index import Writer
from issue import Run


def example(template):
    # One 128-row sealed page, retained sink and 64-row suffix.
    base = np.zeros(1, dtype=BASE)
    base["basis"][0] = 4096*np.eye(128)
    base["bits"][:, 0] = 2
    base["bits"][:, 1] = 4
    phases = np.zeros(len(PHASES), dtype=PHASE)
    phases["g"] = 1.
    phases["a"][:, :, :template] = 1.
    w = Writer(192, base.tobytes() + phases.tobytes(), (PHASES[0],))
    k, v = np.zeros((2, 192, 128), "<f4")
    q = np.zeros((4, 128))
    v[1:128, 0] = 1
    if template == 2:
        k[1:128:2, 0] = k[2:128:2, 1] = -24
        q[:, :2] = 16
    else:
        for i in range(1, 128):
            k[i, 0] = -((i//4 + 2*(i % 4)) % 19)
        q[:, 0] = [8, 12, 16, 20]
        v[0, 0], v[128:, 0] = 8, 1.5
    w.append(*[(arr.view("<u4") >> 16).astype("<u2") for arr in (k, v)])
    assert not w.disabled
    return w, q, [int(z) for z in k[:128, 0]]


@cache
def weight(dot):
    """Dyadic dot <= 0, zero reference. Bracket sqrt and exp on both sides."""
    if not dot:
        return F(1), F(1)
    assert dot < 0
    with localcontext() as context:
        context.prec = 70
        x = Decimal(dot.numerator) / Decimal(dot.denominator)
        root = Decimal(128).sqrt()
        low = (x/root.next_minus()).next_minus().exp().next_minus()
        high = (x/root.next_plus()).next_plus().exp().next_plus()
        return F(low), F(high)


def passes(w, tau, u=(1, 1)):
    if w[0] >= tau * u[1]:
        return True
    assert w[1] < tau * u[0]
    return False


def coupled(w, q, full):
    enc = Compiler(w, q, PHASES[0], full)
    wire = enc.enc.finish()
    # Feed a fresh paid call from a one-way iterator without phase or node access.
    w.phases = w.nodes = None
    data = iter(wire)

    def bits(k):
        assert k > 0 and k % 64 == 0
        return int.from_bytes(bytes(next(data) for _ in range(k//8)), "big")

    live = query(w, q, None, bit_source=bits)
    assert next(data, None) is None
    meter = live.log["random"]
    assert not meter["requires_dense"] and not meter["gap_bits"]
    handles = dict(live.tape._marks.items())
    assert set(handles) == set(range(1, 128))
    used = sum(h.size for h in handles.values())
    assert used == meter["mark_bits"]
    assert used + meter["unused_reservoir_bits"] == 8*len(wire) == meter["random_bits"]
    assert int.from_bytes(wire, "big") % (1 << meter["unused_reservoir_bits"]) == 0
    # The old completed-tape intervals use original affine bands. The paid
    # reader has only unit bands. Every digit prefix must refer to the same U.
    marks = {}
    for i, h in handles.items():
        low, high = marks[i] = full.interval(i, max(160, h.size+32))
        assert h.band.lower == 0 and h.band.span == 1 << h.band.grid
        assert int(low*(1 << h.size)) == int(high*(1 << h.size)) == h.prefix
        if h.rounded is not None:
            assert h.rounded == full[i]
    assert meter == live.tape.receipt()
    assert live.log["joint_plus_source_B"] == live.log["traffic"]["joint_B"] + 128*((len(wire)+127)//128)
    return live, marks, used, wire


def masks_and_words(r, marks, x):
    first = [{} for _ in range(4)]
    for j, h, rows, hot, levels, out, stop in r.events:
        a, tau = int(r.q[h, 0]), r.grid[h][j]
        lower = upper = 0
        heavy, hits = [], []
        for i, u in marks.items():
            w = weight(a*x[i])
            if passes(w, tau, u):
                first[h].setdefault(i, j)
                hits.append(i)
                heavy.append(passes(w, tau))
                lower += max(tau, w[0])
                upper += max(tau, w[1])
        assert hits == rows.tolist() and heavy == hot.tolist()
        assert levels.tolist() == [first[h][i] for i in hits]
        # The 65 retained rows have unit weights and values summing to 104.
        # Each sampled value is 1. Verify the entire possible ideal range
        # lies strictly inside the observed FP32 word's rounding interval.
        center = F(float(out[0]))
        left, right = (F(float(np.nextafter(out[0], np.float32(y)))) for y in (0, 4))
        assert (left+center)/2 < (104+upper)/(65+upper) <= (104+lower)/(65+lower) < (right+center)/2
        assert out[1:].tobytes() == bytes(127*4)
        if stop:
            assert out.tobytes() == r.output[h].tobytes() and j == r.stops[h]
    return 256*(65 + len(set().union(*first)))


def price(r, x, marks, values, unit):
    """Independent first and second cell edges on a one-coordinate [-18,0] rail."""
    first, second, raw = set(), set(), set()
    for j in range(max(r.stops)+1):
        active = [h for h in range(4) if r.stops[h] >= j]
        for i, u in marks.items():
            def accepted(k):
                return any(passes(weight(int(r.q[h, 0])*k), r.grid[h][j], u) for h in active)

            block = i//4
            if unit or accepted(max(x[max(1, 4*block):4*block+4])):
                first.add(i)

            def edge(bins):
                cell = min(bins-1, (x[i]+18)*bins//18)
                return -18 + F(18*(cell+1), bins)

            if i in first and accepted(edge(4)):
                second.add(i)
                if accepted(edge(16)):
                    raw.add(i)
    p1, p2 = (128*len({i//4 for i in rows}) for rows in (first, second))
    k = 256*(65+len(raw))
    metadata = 128 + 33024 + 2688 + 512 + 128 + 512
    if unit:
        assert [first, second] == r.access.prefix_rows
        assert raw | {0} | set(range(128, 192)) == set(r.access.key_rows)
        assert r.log["traffic"]["joint_B"] == metadata + p1 + p2 + k + values - 2688 - 512
    return [len(first), p1, p2, k, metadata + p1 + p2 + k + values]


def trial(template):
    w, q, x = example(template)
    ref = Run(w, q, PHASES[0], 33173)
    full = ref.tape.complete(128)
    assert ref.stops == [2, 3, 3, 3]
    t = ref.log["traffic"]
    k = t["K_terms_B"]
    base = dict(offset=0, issued=1, output_sha256=ref.log["output_sha256"], joint_B=t["joint_B"],
                random_bits=ref.log["random"]["random_bits"], levels="2/3/3/3",
                mark_sha256=sha256(np.asarray(full).tobytes()).hexdigest(),
                coarse_B=36992, V_B=t["V_B"], proposals=len(ref.proposed),
                prefix_1_B=k["prefix_1"], prefix_2_B=k["prefix_2"],
                raw_K_B=k["raw_keys"], split_joint_B=None)
    grants = compare(ref, w, base, None)["cases"]
    live, marks, used, wire = coupled(w, q, full)
    assert ref.grid == live.grid and ref.stops == live.stops and live.log["issued"]
    assert ref.output.tobytes() == live.output.tobytes()
    assert len(live.events) == len(ref.events) == 15
    for a, b in zip(ref.log["attempts"], live.log["attempts"], strict=True):
        assert a["checks"] == b["checks"]
    values = masks_and_words(live, marks, x)
    assert values == masks_and_words(ref, marks, x)
    assert values == t["V_B"] == live.log["traffic"]["V_B"]
    assert price(live, x, marks, values, False) == grants["oracle"][:5]
    assert price(live, x, marks, values, True) == grants["unit"][:5]
    extra = sorted(map(int, set(live.access.key_rows) - set(ref.access.key_rows)))
    if template == 1:
        assert extra == [24, 100, 112] and len(live.access.prefix_rows[1] - ref.access.prefix_rows[1]) == 9
        # One successful word, then an outage. Both source and sunk lines remain charged.
        once = iter([int.from_bytes(wire[:8], "big")])
        failed = query(w, q, None, bit_source=lambda k: next(once))
        assert failed.log["random"]["requires_dense"] and failed.log["random"]["random_bits"] == 64
        assert failed.log["sunk"]["K_terms_B"]["prefix_1"] == 4096
        assert failed.log["joint_plus_source_B"] == 192*512 + 128 + 33024 + 512 + 128 + 4096 + 128
    print("template", template, "stops", live.stops, "oracle B", grants["oracle"][4],
          "short B", live.log["traffic"]["joint_B"], "extra K", extra, "bits used/bought", used, 8*len(wire))


def boundary():
    w, q, _ = example(2)
    ref = Run(w, q, PHASES[0], 123)
    live, _, _, _ = coupled(w, q, ref.tape.complete(128))
    assert [head[:5] for head in ref.grid] == live.grid
    assert ref.log["grid"]["all_light"] and ref.stops == [5]*4
    assert not live.log["grid"]["all_light"] and live.log["dense_reason"] == "grid exhaustion"
    assert live.log["traffic"]["joint_B"] == 136192
    print("terminal boundary", ref.stops, "to", live.log["dense_reason"],
          "weight caps", ref.b.hi.max(), live.b.hi.max())


if __name__ == "__main__":
    trial(0)
    trial(1)
    boundary()

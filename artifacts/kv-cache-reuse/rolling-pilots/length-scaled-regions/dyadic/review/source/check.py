"""Independent, CPU-only audit of the deferred source schedule.

Run from the repository root with assertions enabled. Inputs are READER
followed, for the full replay, by RAW MPFR PAIRS from the review notes.
No import of the archive encoder, pairing logic or deferred screen helper.
"""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import random
import sys

import numpy as np

if not __debug__ or len(sys.argv) not in (2, 5):
    raise SystemExit("python -B check.py READER [RAW MPFR PAIRS]")
D = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(D))

from bounds import Access, Bounds
from calibrate import BANK, OFFSETS, PHASES
from deferred import DeferredRun
from dyadic_index import Writer
from inputs import checksum, decode, digest, history
from issue import Run


def supply(payload, charges):
    # A forward-only reader. Expose no row labels, offsets or length.
    read = BytesIO(payload).read

    def source(n):
        assert n > 0 and n % 64 == 0
        block = read(n//8)
        if len(block)*8 != n:
            raise EOFError
        charges.append(n)
        return int.from_bytes(block, "big")

    return source


def source_bill(run, charges):
    bill = run.log["random"]
    count = bill["gap_bits"] + bill["mark_bits"]
    bits = 64*((count+63)//64)
    lines = (bits+1023)//1024
    assert bits == bill["random_bits"] == sum(charges)
    assert bits-count == bill["unused_reservoir_bits"] < 64
    assert run.log["joint_plus_source_B"] == run.log["traffic"]["joint_B"] + lines*128
    assert bill["entropy_calls"] == len(charges) + bill["entropy_failures"]
    return dict(logical_bits=count, reservoir_bits=bits-count, purchased_bits=bits,
                source_lines=lines, source_B=128*lines, line_padding_bits=1024*lines-bits)


def boundary():
    # All proposal rates equal one. Only row 1 has a nonunit weight.
    phase = PHASES[-3]
    q = np.zeros((4, 128))
    q[:, 0] = 16.
    k = np.zeros((192, 128), "<u2")
    k[1, 0] = 0xc140
    w = Writer(192, BANK.read_bytes(), (phase,))
    w.append(k, np.full_like(k, 0x3f80))
    assert decode(k)[1, 0] == -12.
    runs = {}
    # First prefix through the rounding midpoint just above 1/2.
    hit_midpoint = (1 << 1215) + (1 << 1162)
    e = Run(w, q, phase, bit_source=supply(hit_midpoint.to_bytes(152, "big"), []))
    assert e.log["random"]["precision_limit"] == e.log["random"]["mark_bits"] == 1216
    assert not e.log["issued"] and e.log["random"]["precision_exits"] == 1
    runs["eager_midpoint"] = e.log["dense_reason"]
    for power, bits, decisions in [(1, 8, "000"), (9, 64, "000"), (17, 96, "100"),
                                   (21, 96, "110"), (22, 96, "111")]:
        # All other marks begin with the same 64 conditional bits for 1/2.
        x = (1 << (bits-power)).to_bytes(bits//8, "big")
        payload = x[:1] + b"\x80"*126 + x[1:] + bytes(7*126)
        charges = []
        r = DeferredRun(w, q, phase, bit_source=supply(payload+bytes(7), charges))
        a = r.access
        result = "".join(str(int(1 in rows)) for rows in (a.prefix_rows[1], a.key_rows, a.value_rows))
        assert result == decisions and r.log["issued"] and r.stops == [0]*4
        assert r.log["random"]["gap_bits"] == 0 and r.tape._handle(1).size == bits
        assert r.log["random"]["mark_bits"] == 126*64+bits and np.all(r.output == 1)
        runs[f"prefix_2^-{power}"] = dict(row1_bits=bits, second_K_V=result, **source_bill(r, charges))
    # Fail while buying the last full mark, after both strings have been paid.
    charges = []
    r = DeferredRun(w, q, phase, bit_source=supply(payload[:1008], charges))
    assert not r.log["issued"] and r.log["random"]["entropy_failures"] == 1
    assert r.log["sunk"]["K_terms_B"]["prefix_2"] > 0
    assert r.log["traffic"]["V_B"] == r.log["traffic"]["K_terms_B"]["raw_keys"] == 192*256
    assert np.all(r.output == 1)
    runs["short_source"] = dict(reason=r.log["dense_reason"], **source_bill(r, charges))
    # A single binary64 mark word can induce either true decision. Between
    # them, a 320-bit interval enclosing the exact cut has to go dense.
    with localcontext() as ctx:
        ctx.prec = 150
        cut = F((Decimal(-192)/Decimal(128).sqrt()).exp()) / r.grid[0][0]
    rounded = set()
    for sign in (-1, 0, 1):
        x = (int(cut*(1 << 320)) + sign*(1 << 220)).to_bytes(40, "big")
        payload = x[:1] + b"\x80"*126 + x[1:12] + bytes(7*126) + x[12:]
        charges = []
        r = DeferredRun(w, q, phase, bit_source=supply(payload, charges))
        rounded.add(float(r.marks[0]))
        assert source_bill(r, charges)["purchased_bits"] == 126*64+320
        assert r.log["random"]["max_mark_bits"] == 320
        if sign:
            assert r.log["issued"] and r.counters["exact_mark_refinements"] == 4
            assert (1 in r.access.value_rows) == (sign < 0)
        else:
            assert r.log["dense_reason"] == "event precision exit"
            assert r.log["traffic"]["V_B"] == r.log["traffic"]["K_terms_B"]["raw_keys"] == 192*256
    assert len(rounded) == 1
    runs["same_word"] = dict(word=rounded.pop().hex(), row1_bits=320, outcomes=["hit", "dense", "miss"])
    return runs


def dispatch():
    import check_reader as fixture
    import deferred
    import issue
    q, k, v = fixture.data(4096)
    w = fixture.store(k, v)
    args = (w, q, fixture.PHASE, 2026121117)
    small = DeferredRun(*args)
    assert small.stops == [5]*4 and small.counters["terminal_checks"] == 4
    assert small.log["random"]["mark_bits"] == 14*8 + 34*64
    # Dispatch through the asymptotic branch on this same small operand.
    # The only override is the common dispatch limit, restored on exit.
    saved = issue.LIMIT, deferred.LIMIT
    try:
        issue.LIMIT = deferred.LIMIT = 0
        large = DeferredRun(*args)
        assert large.log == Run(*args).log and large.stops == [0]*4
        assert large.counters["rational_mark_tests"] > 0 and not hasattr(large, "upper_words")
    finally:
        issue.LIMIT, deferred.LIMIT = saved
    return dict(visible=w.n, small_terminal=small.log["output_sha256"],
                forced_large=large.log["output_sha256"])


def below(x):
    return np.nextafter(x, -np.inf)


def above(x):
    return np.nextafter(x, np.inf)


def keep(cap, ids, tau, marks):
    floor = below(tau[:, None] * np.maximum(0., below(marks[ids])))
    return ids[(cap[:, ids] >= floor).any(axis=0)]


# The two seeded interiors have no gap retries or true-cut refinements.
# Reconstruct each band's original random lane bytes, then independently
# serialize exactly those bytes that the two screens should need.
def assemble(e, w, expected):
    rng = random.Random(e.log["seed"])
    original, forward = bytearray(), bytearray()
    pos = 0
    unit = 1 << 64
    m = e.m
    marks = np.full(m, np.nan)
    low, high = marks.copy(), marks.copy()
    ticks = [0]*(m//8)
    lanes, paid = {}, {}
    trace, stages = [], []
    assert e.width == 8 and not e.log["random"]["gap_retries"]
    assert not e.log["random"]["mark_interval_calls"]
    caps = [np.zeros((4, m)), np.zeros((4, m))]
    observer = Bounds(Access(w), e.q, e.origins, e.log["phase"])
    for begin in range(1, m, 1024):
        ids = np.arange(begin, min(m, begin+1024))
        code = None
        for depth in range(2):
            code, _, caps[depth][:, ids] = observer.refine(ids, depth, code)

    def take(n):
        nonlocal pos
        if pos+n > len(original):
            original.extend(rng.getrandbits(64).to_bytes(8, "big"))
        pos += n
        return bytes(original[pos-n:pos])

    def endpoints(x, a, b):
        s = unit << (8*len(x))
        y = (a << (8*len(x))) + (b-a)*int.from_bytes(x, "big")
        return float(F(y, s)), float(F(y+b-a, s))

    def sample(i, a, b):
        block = take(8)
        while True:
            l, u = endpoints(block, a, b)
            if l == u:
                marks[i] = l
                return block
            block += take(4)
            assert len(block) <= 160

    def resolve(ids):
        count = 0
        for i in ids:
            if paid[i] == 1:
                forward.extend(lanes[i][1:])
                paid[i] = len(lanes[i])
                low[i] = high[i] = marks[i]
                count += 1
        return count

    gaps = 0
    for j, (active, rates, batch) in enumerate(e.bands):
        tau = below(e.nom[active, j])
        p = np.minimum(1., above(observer.hi[active]/tau[:, None]).max(axis=0))
        np.testing.assert_array_equal(rates, p)
        new = {}
        for r, rate in enumerate(rates):
            a, b = ticks[r], math.ceil(F(float(rate))*unit)
            if b <= a:
                continue
            free = [i for i in range(max(1, 8*r), 8*r+8) if i not in lanes]
            while free:
                skip = 0
                if b < unit:
                    block = take(8)
                    forward.extend(block)
                    gaps += 1
                    coin = int.from_bytes(block, "big")
                    # Exact inversion on the eight possible survival powers.
                    for t in range(1, len(free)+1):
                        numerator = unit*(unit-b)**t
                        denominator = (unit-a)**t
                        if coin*denominator > numerator:
                            break
                        assert (coin+1)*denominator <= numerator
                        skip = t
                if skip == len(free):
                    break
                new[free[skip]] = (a, b)
                free = free[skip+1:]
            ticks[r] = b
        assert list(new) == batch.tolist()
        for i, (a, b) in new.items():
            block = lanes[i] = sample(i, a, b)
            low[i], high[i] = endpoints(block[:1], a, b)
            forward.append(block[0])
            paid[i] = 1
        ids = np.flatnonzero(np.isfinite(marks))
        if new:
            trace.append(("first", batch.tolist(), len(forward)*8))
        first, second = (cap[active] for cap in caps)
        amb = np.setdiff1d(keep(first, ids, tau, low), keep(first, ids, tau, high))
        early = resolve(amb)
        middle = keep(first, ids, tau, low)
        np.testing.assert_array_equal(middle, keep(first, ids, tau, marks))
        if len(middle):
            trace.append(("second", middle.tolist(), len(forward)*8))
        candidates = keep(second, middle, tau, low)
        late = resolve(candidates)
        native = keep(second, middle, tau, low)
        np.testing.assert_array_equal(native, keep(second, middle, tau, marks))
        if len(native):
            trace.append(("native", native.tolist(), len(forward)*8))
        stages.append(dict(fresh=len(new), first_ambiguous=early, second=len(middle),
                           finished_for_native=late, native=len(native)))
    rec = e.log["random"]
    assert 8*len(original) == rec["random_bits"] and 8*pos == rec["gap_bits"]+rec["mark_bits"]
    assert 64*gaps == rec["gap_bits"] and 8*sum(paid.values()) == 8*len(forward)-64*gaps
    for i in np.flatnonzero(np.isnan(marks)):
        sample(i, ticks[i//8] if i else 0, unit)
    assert digest(marks) == expected
    assert np.array_equal(marks[e.proposed], e.marks)
    return bytes(forward), marks, trace, stages, lanes, paid


class Trace(DeferredRun):
    """Observe the address and logical bit count *at* each backing request."""
    def sparse(self, phase):
        self.trace = []
        tape = self.tape
        fetch = self.access.codes

        def observe(kind, ids):
            meter = tape._meter
            self.trace.append((kind, ids.tolist(), meter.mark_bits + meter.gap_bits))

        def codes(level, ids):
            observe(("first", "second")[level], ids)
            return fetch(level, ids)

        self.observe = observe
        self.access.codes = codes
        self.in_trial = False
        super().sparse(phase)

    def refine(self, level, active):
        self.in_trial = True
        result = super().refine(level, active)
        self.in_trial = False
        return result

    def dots(self, ids):
        if self.in_trial and len(ids):
            self.observe("native", ids)
        return super().dots(ids)


def dense_check(run, marks, population):
    # Reuse the published MPFR weight enclosures. Make decisions separately,
    # from *every* eligible address, including rows without paid mark tails.
    ret, origins, lo, hi, values = population
    m = run.m
    assert np.array_equal(ret, run.retained) and np.array_equal(origins, run.origins)
    assert run.log["issued"] and run.log["call_risk"] == "1/20"
    first = np.full((4, m), -1)
    stops = [None]*4
    signals = sha256()
    for j, h, rows, heavy, entry, x, passed in run.events:
        assert stops[h] is None
        t = float(run.grid[h][j])
        lower = below(below(t)*np.maximum(0., below(marks)))
        upper = above(above(t)*np.minimum(1., above(marks)))
        hit = lo[h, :m] >= upper
        hot = lo[h, :m] >= above(t)
        assert (hit | (hi[h, :m] < lower)).all() and (hot | (hi[h, :m] < below(t))).all()
        hit[0] = hot[0] = False
        assert not (hot & ~hit).any()
        first[h, hit & (first[h] < 0)] = j
        np.testing.assert_array_equal(np.flatnonzero(hit), rows)
        np.testing.assert_array_equal(hot[hit], heavy)
        np.testing.assert_array_equal(first[h, hit], entry)
        weights = np.zeros(run.n)
        fixed = np.r_[ret, np.flatnonzero(hot)]
        weights[fixed] = .5*(lo[h, fixed]+hi[h, fixed])
        weights[np.flatnonzero(hit & ~hot)] = t
        output = ((weights @ values) / math.fsum(weights)).astype("<f4")
        assert x.tobytes() == output.tobytes()
        note = next(c for c in run.log["attempts"][j]["checks"] if c["head"] == h)
        assert passed == (note["rms_upper"] <= .05)
        if passed:
            stops[h] = j
            assert run.output[h].tobytes() == output.tobytes()
        for part in (hit, hot, first[h].astype("<i2"), output):
            signals.update(part.tobytes())
    assert stops == run.stops and None not in stops
    return dict(head_levels=len(run.events), candidate_words=128*len(run.events), output_words=512,
                stops=stops, masks_first_words_sha256=signals.hexdigest(),
                output_sha256=digest(run.output), complete_mark_sha256=digest(marks))


def core(log):
    return {k: v for k, v in log.items() if k not in {"random", "joint_plus_source_B", "seed"}}


def interior(w, q, off, mpfr, pairs, capture):
    from audit_paid import population
    name = f"pg19-65536-{off}.json"
    base = D/"evidence"/name
    doc = json.loads(base.read_bytes())
    filename = pairs/f"pg19-65536-65536-{off}-source.json"
    pair = json.loads(filename.read_bytes())
    row = pair["row"]
    seed = 2026121117+w.n-65216
    phase = w.n-1
    assert capture == pair["source"] == doc["layer_sha256"]
    assert checksum(BANK) == pair["bank"] == doc["bank_sha256"]
    e = Run(w, q, phase, seed)
    assert e.log == doc["reader"]
    wire, marks, trace, stages, lanes, paid = assemble(e, w, doc["population"]["complete_mark_sha256"])
    padding = (-len(wire)) % 8
    payload = wire + bytes(padding)
    assert sha256(payload).hexdigest() == row["wire_sha256"]
    charges = []
    r = Trace(w, q, phase, bit_source=supply(payload, charges))
    bill = source_bill(r, charges)
    assert r.trace == trace and core(r.log) == core(e.log)
    assert pair["receipt"] == r.log["random"]
    assert row["deferred_bits"] == bill["purchased_bits"] == 8*len(payload)
    assert row["eager_bits"] == e.log["random"]["random_bits"]
    assert row["deferred_joint_B"] == r.log["joint_plus_source_B"]
    assert row["address_sha256"] == r.log["traffic"]["address_sha256"]
    assert row["trace_sha256"] == sha256(json.dumps(r.log["attempts"], sort_keys=True).encode()).hexdigest()
    counts = Counter(paid.values())
    assert row["partial"] == counts[1] and row["full"] == len(paid)-counts[1]
    assert row["proposals"] == len(paid) and row["mark_bits"] == sum(paid.values())*8
    assert row["gap_bits"] == bill["logical_bits"] - row["mark_bits"]
    assert row["issued"] and row["output_sha256"] == digest(e.output) == digest(r.output)
    assert set(paid) == set(map(int, r.proposed))
    for (i, h), (k, g) in zip(e.tape._marks.items(), r.tape._marks.items(), strict=True):
        assert i == k and h.band == g.band and h.size == len(lanes[i])*8
        assert h.prefix == int.from_bytes(lanes[i], "big")
        assert g.size == 8*paid[i] and g.prefix == h.prefix >> (h.size-g.size)
        assert g.rounded == (None if g.size == 8 else marks[i])
    assert np.array_equal(r.proposed, e.proposed)
    for i, x in zip(r.proposed, r.marks, strict=True):
        assert x <= marks[i] <= r.upper_words[i]
        if paid[i] != 1:
            assert x == marks[i] == r.upper_words[i]
    # Change all unused reservoir bits and extend the stream. Give a fresh,
    # uninstrumented reader no reference, no encoder and no request labels.
    altered = []
    repeat = DeferredRun(w, q, phase, bit_source=supply(wire + b"\xff"*(padding+128), altered))
    assert charges == altered and repeat.log == r.log
    full = population(q, w.k[:w.n], w.v[:w.n], w.m, mpfr)
    checks = dense_check(r, marks, full)
    assert dense_check(e, marks, full) == checks
    # Same numeric seed in the standalone reader generally reassigns bits.
    independent = DeferredRun(w, q, phase, seed)
    initial = independent.tape.receipt()
    new_marks = np.asarray(independent.tape.complete(w.m))
    assert independent.tape.receipt() == initial and not np.array_equal(marks, new_marks)
    serial = dense_check(independent, new_marks, full)
    return dict(offset=off, seed=seed, source_sha256=checksum(filename), eager_sha256=checksum(base),
                eager_bits=row["eager_bits"], gap_bits=row["gap_bits"], mark_bits=row["mark_bits"],
                mark_counts={str(8*k): v for k, v in counts.items()},
                wire_sha256=row["wire_sha256"], deferred_B=row["deferred_joint_B"],
                saving_vs_split_B=doc["split"]["joint_B"]-row["deferred_joint_B"],
                bill=bill, stages=stages, paired=checks, direct_same_seed=serial)


def audit(raw, mpfr, pairs):
    q, k, v, pos = history(raw, "pg19-65536")
    capture = checksum(raw/"pg19-65536"/"layer_17.npz")
    w = Writer(len(k), BANK.read_bytes(), tuple(map(int, pos[list(OFFSETS)])))
    results = []
    for i in range(256):
        n = int(pos[i])+1
        w.append(k[w.n:n], v[w.n:n])
        if i in (127, 255):
            results.append(interior(w, decode(q[i]), i, mpfr, pairs, capture))
    return dict(capture=capture, interiors=results)


if __name__ == "__main__":
    files = ("deferred.py", "deferred_replay.py", "issue.py", "gaps.py", "bounds.py",
             "dyadic_index.py", "audit_paid.py", "prefill-bank.bin", "check_reader.py")
    report = dict(sha256={f: checksum(D/f) for f in files}, boundary=boundary(), dispatch=dispatch())
    if len(sys.argv) > 2:
        report.update(audit(*map(Path, sys.argv[2:])))
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))


"""Replay the two sign contracts and bound representable disagreements exactly."""
from collections import Counter, defaultdict
from math import nextafter, inf
import json

from affine import (F, OLD, BUILDERS, GRID, KINDS, load, read, bank, table, packet,
                    valid, mask_hash)
from checks import bits, checked, check_rays

RESOLUTION = 1 << 112
IDS = range(64)


def zeros(ends):
    return {i: F(a, a - c) for i, (a, c) in enumerate(ends) if a != c and a * c <= 0}


def gaps(points):
    edges = sorted({F(0), F(1)} | points)
    return {(a+b)/2: (a, b) for a, b in zip(edges, edges[1:])}


def oracle(ends, t):
    p, q = t.numerator, t.denominator
    return sum(1 << i for i, (a, c) in enumerate(ends) if a * (q - p) + c * p > 0)


def depth(n, k):
    """Comparison count for the cached numerical midpoint search at prefix k."""
    count, lo, hi = 0, 0, n
    while lo < hi:
        count += 1
        j = (lo + hi) // 2
        if k > j:
            lo = j + 1
        else:
            hi = j
    assert lo == k
    return count


class Trace:
    """Record actual affine-row reads while running the builders under test."""
    def __init__(self, rows):
        self.rows = rows
        self.ids = []

    def __getitem__(self, i):
        self.ids.append(i)
        return self.rows[i]

    def __iter__(self):
        for i in range(len(self)):
            yield self[i]

    def __len__(self):
        return len(self.rows)


def evaluate(rows, ends, points):
    assert rows == tuple((a, c-a) for a, c in ends)
    masks = {t: oracle(ends, t) for t in points}
    initial, order = packet(rows)
    switches = sorted(order)
    m = len(order)
    sparse_ids = {}
    charges = Counter()
    for name, build in BUILDERS.items():
        traced = Trace(rows)
        run = build(traced)
        charges["setup_reads_" + name] = len(traced.ids)
        peak = 0
        for t in points:
            traced.ids.clear()
            mask = masks[t]
            assert run(t) == mask, (name, t)
            count = len(traced.ids)
            peak = max(peak, count)
            if name == "sparse":
                assert len(set(traced.ids)) == count <= m.bit_length()
                k = (initial ^ mask).bit_count()
                assert count == depth(m, k)
                sparse_ids[t] = tuple(traced.ids)
            elif name == "sorted":
                assert count <= 7
            elif name == "trits":
                assert traced.ids == switches
            elif name == "direct":
                assert count == 64
            else:
                assert count == 0
            if t in GRID_SET:
                charges["grid_" + name] += count
                if name == "sparse":
                    charges["grid_numeric_comparisons"] += depth(m, k)
                    charges["grid_toggles"] += k
        charges["max_" + name] = peak
    roots = zeros(ends)
    charges.update(switches=m, payload=64 + 6*m, numeric_mask_bits=64 * (m+1),
                   numeric_key_bits=sum(2 + r.numerator.bit_length() + r.denominator.bit_length()
                                        for i, r in roots.items() if i in switches),
                   grid_transition_comparisons=len(GRID)*sum(b != 0 for a, b in rows))
    return masks, sparse_ids, charges


GRID_SET = set(GRID)


def transfer(rows, normalized, bounds, t, probes):
    """Check the normalized replies along the exact raw search transcript."""
    p, q = t.numerator, t.denominator
    fallback = 0
    for i in probes:
        a, b = normalized[i]
        margin = ((a * q + b * p) << 53)
        width = bounds[i] * q
        if margin > width:
            reply = True
        elif margin <= -width:
            reply = False
        else:
            # Uncertain. The real policy reads this raw row exactly once.
            fallback += 1
            continue
        x, y = rows[i]  # validation only
        assert reply == (x*q + y*p > 0)
    return fallback


def atoms(lo, hi):
    """One singleton or open interval. Return binary64 count and coarsest dyadic."""
    if lo == hi:
        exact = F(float(lo)) == lo
        power = lo.denominator & (lo.denominator - 1) == 0
        return int(exact), lo if power else None, lo if exact else None
    first, last = float(lo), float(hi)
    if F(first) <= lo:
        first = nextafter(first, inf)
    if F(last) >= hi:
        last = nextafter(last, -inf)
    assert F(nextafter(first, -inf)) <= lo < F(first)
    assert F(last) < hi <= F(nextafter(last, inf))
    count = max(0, bits(last) - bits(first) + 1)
    assert (count > 0) == (lo < F(first) < hi)
    # Once the grid step is strictly smaller than the interval, a point exists.
    den = 1
    while True:
        value = F(int(lo * den) + 1, den)
        if value < hi:
            return count, value, F(first) if count else None
        assert (hi - lo) * den <= 1
        den *= 2


def sample(idx, ray, t, ends, scales):
    values = [oracle(e, t) for e in ends]
    delta = values[0] ^ values[1]
    assert delta
    i = (delta & -delta).bit_length() - 1
    out = dict(idx=idx, ray=ray, candidate=i, t=str(t))
    for k, e, scale in zip(KINDS, ends, scales, strict=True):
        a, c = e[i]
        out[k] = str((a*(1-t) + c*t) / (4*scale))
    return out


def controls():
    ends = [(1, -1), (-1, 1), (0, 1), (1, 0), (-1, 0), (0, -1), (0, 0), (1, 1)]
    rows = tuple((a, b - a) for a, b in ends)
    initial, order = packet(rows)
    assert order == (2, 0, 1, 3)
    assert not valid(rows, initial ^ 1, order)
    for bad in (order[:-1], order + (2,), (2, 1, 0, 3), (0, 2, 1, 3), (2, 0, 1, 4)):
        assert not valid(rows, initial, bad)
    for build in BUILDERS.values():
        run = build(rows)
        assert [run(F(j, 4)) for j in range(5)] == [137, 141, 140, 142, 134]
    for rows, cap in ((tuple((0, 0) for _ in IDS), 0),
                      (tuple((-i-1, 65) for i in IDS), 7)):
        e = [(a, a+b) for a, b in rows]
        _, _, cost = evaluate(rows, e, GRID)
        assert cost["max_sparse"] == cap
    # Two affine endpoints per row, with stored length 1.5. Rounding loses order.
    x, y = nextafter(1.75, inf), 1.75
    assert x/1.5 == y/1.5
    exact = [(-F(x), F(y)), (-F(y), F(y))]
    raw = [(int(a * 2**52), int((b-a) * 2**52)) for a, b in exact]
    # The common rounded endpoint magnitude can be divided out.
    proxy = [(-1, 2), (-1, 2)]
    old = packet(proxy)
    assert old == (0, (0, 1)) and packet(raw) == (0, (1, 0))
    assert not valid(raw, *old)
    midpoint = (F(1, 2) + F(x)/(F(x)+F(y)))/2
    assert oracle(exact, midpoint) == 2  # the second ID alone, not a prefix of (0,1)
    assert atoms(F(1, 2), F(1, 2))[:2] == (1, F(1, 2))
    assert atoms(F(1, 3), F(1, 3)) == (0, None, None)
    assert atoms(F(1, 2), F(nextafter(0.5, inf)))[0] == 0
    assert atoms(F(1, 2), F(1, 2) + F(1, 2**52))[0] == 1
    return dict(mixed_tie_masks=[137, 141, 140, 142, 134], all_switch_cap=7,
                no_switch_cap=0, reversed_order_t=str(midpoint), reversed_order_mask=2)


def audit():
    synthetic = controls()
    results = defaultdict(Counter)
    methods = {k: Counter() for k in KINDS}
    saved = read(OLD / "reports/paths.json")["rows"]
    counts = Counter()
    paths = []
    coarsest, example, witness = None, None, None
    first_root = F(1)
    for idx in range(26):
        panel, req = load(idx)
        check_rays(req["query_grams"]["full"]["four"])
        tab, scale = checked(panel, req, "full")
        raw, raw_scale = table(panel, req, "raw")
        scales = (scale, raw_scale)
        bounds = [4*max(map(abs, row)) for row in tab]
        banks = [bank(panel, req, k) for k in KINDS]
        for j in range(4):
            ends = [tuple((sum(row), 4*row[j]) for row in cols) for cols in (tab, raw)]
            rows = [b[j] for b in banks]
            zn, zd = map(zeros, ends)
            assert set(zn) == set(zd) and all(0 < zn[i] < 1 and 0 < zd[i] < 1 for i in zn)
            assert packet(rows[0]) == packet(rows[1])
            assert len(zn) == len(packet(rows[0])[1])
            counts["switches"] += len(zn)
            counts["moved"] += sum(zn[i] != zd[i] for i in zn)
            counts["max_switches"] = max(counts["max_switches"], len(zn))
            counts["shared_packets"] += 1
            nr, dr = set(zn.values()), set(zd.values())
            common = nr | dr
            first_root = min(first_root, min(common))
            cells = gaps(common)
            nm, dm = set(gaps(nr)), set(gaps(dr))
            categories = dict(grid=GRID_SET, natural={F(0), F(1)}, normalized_roots=nr,
                              raw_roots=dr, normalized_midpoints=nm, raw_midpoints=dm,
                              original=GRID_SET | nr | nm, raw_control=GRID_SET | dr | dm,
                              union_midpoints=set(cells), union_roots=common,
                              refinement=GRID_SET | set(cells) | common)
            categories["all"] = set().union(*categories.values())
            points = sorted(categories["all"])
            answers = []
            for k, r, e in zip(KINDS, rows, ends, strict=True):
                masks, reads, cost = evaluate(r, e, points)
                answers.append(masks)
                if k == "normalized":
                    prior = saved[idx]["cutoff"]["paths"][j]
                    assert len(categories["original"]) == prior["verified_requests"]
                    for field in ("grid_direct", "grid_sorted", "switches", "numeric_mask_bits"):
                        assert cost[field] == prior[field]
                    assert cost["numeric_key_bits"] == prior["numeric_payload_width_sum"]
                else:
                    raw_probes = reads
                for field, n in cost.items():
                    if field.startswith("max_"):
                        methods[k][field] = max(methods[k][field], n)
                    else:
                        methods[k][field] += n
            norm, dots = answers
            guard = {t: transfer(rows[1], rows[0], bounds, t, raw_probes[t]) for t in points}
            for category, subset in categories.items():
                diff = [t for t in subset if norm[t] != dots[t]]
                hist = results[category]
                hist.update(requests=len(subset), changed=len(diff), changed_paths=int(bool(diff)),
                            bits=sum((norm[t]^dots[t]).bit_count() for t in diff),
                            normalized_only=sum((norm[t] & ~dots[t]).bit_count() for t in diff),
                            raw_only=sum((dots[t] & ~norm[t]).bit_count() for t in diff),
                            proxy_reads=sum(len(raw_probes[t]) for t in subset),
                            fallback_reads=sum(guard[t] for t in subset),
                            fallback_requests=sum(guard[t] > 0 for t in subset))
                assert all(guard[t] for t in diff)
            # These disjoint atoms account for every parameter. Root endpoints
            # are processed as singletons to preserve strict decisions.
            assert norm[0] == dots[0] and norm[1] == dots[1]
            width, distinct = F(0), 0
            for t in sorted(common | set(cells)):
                if norm[t] == dots[t]:
                    continue
                lo, hi = cells.get(t, (t, t))
                width += hi - lo
                n, dyadic, first = atoms(lo, hi)
                distinct += n
                counts["binary64_atoms"] += int(n > 0)
                counts["binary64_root_atoms"] += int(n > 0 and lo == hi)
                if first is not None:
                    assert oracle(ends[0], first) != oracle(ends[1], first)
                if dyadic is not None and (coarsest is None or dyadic.denominator < coarsest.denominator):
                    coarsest = dyadic
                    example = sample(idx, j, dyadic, ends, scales)
            ticks = width * RESOLUTION
            counts["width_lower_ticks"] += int(ticks)
            counts["width_upper_ticks"] += -(-ticks.numerator // ticks.denominator)
            counts["binary64_parameters"] += distinct
            counts["binary64_paths"] += int(distinct > 0)
            if idx == j == 0:
                t = F(1888660894898697007, 1902742880686461107)
                witness = sample(idx, j, t, ends, scales)
                assert witness["candidate"] == 35 and witness["normalized"] == "0"
                assert F(witness["raw"]) == F(15910864331541945, 4184175843965532408084969816064)
            paths.append(dict(idx=idx, subject=req["subject"], ray=j, switched=len(zn),
                              binary64=distinct, width_lower_ticks=int(ticks),
                              grid_hash=mask_hash([norm[t] for t in GRID]),
                              normalized_hash=mask_hash([norm[t] for t in points]),
                              raw_hash=mask_hash([dots[t] for t in points])))
    assert counts["switches"] == counts["moved"] == 2402
    assert results["original"]["requests"] == 31440
    assert results["original"]["changed"] == results["normalized_roots"]["changed"] == 1165
    assert results["original"]["changed_paths"] == 99
    assert results["grid"]["changed"] == results["normalized_midpoints"]["changed"] == 0
    for k in KINDS:
        assert methods[k]["grid_sparse"] == methods[k]["grid_numeric_comparisons"] == 117494
        assert methods[k]["max_sparse"] == 6 and methods[k]["payload"] == 21068
    assert counts["binary64_parameters"] == 3079 and counts["binary64_paths"] == 101
    assert counts["binary64_root_atoms"] == 0
    assert coarsest == F(21685473444501, 1 << 45)
    assert first_root > F(1, 1 << 13)
    return dict(first_root=str(first_root), counts=counts, methods=methods, categories=results, controls=synthetic,
                width_ticks_per_unit=RESOLUTION, review_witness=witness,
                coarsest_dyadic=example, paths=paths)


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True, indent=1))

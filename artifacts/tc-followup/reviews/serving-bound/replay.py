"""Independent replay from the two packed streams. No solver or screen imports."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from json import loads
from pathlib import Path
from struct import unpack

SERVING = Path(__file__).resolve().parents[2] / "serving"
SAVED = SERVING / "saved"


def shift_width(values, signed=False):
    bits = 0
    for v in values:
        bits |= abs(v)
    if not bits:
        return 0, 1
    low = (bits & -bits).bit_length() - 1
    return low, bits.bit_length() - low + signed


def frame(stream, tag):
    raw = stream.read(24)
    key, rows, k, size, s, a, t, b = unpack(">4sIIIHHHH", raw)
    g = rows // 64
    table = tag == b"SWB1"
    assert key == tag and 64*g == rows and 1 <= size <= 10**6
    assert size == g if table else size <= 1 << (g+8)
    counts = (2, 10*g+8) if table else (2*size, size)
    arrays = []
    for n, r, width, signed in ((counts[0], s, a, False), (counts[1], t, b, table)):
        data = stream.read((n*width + 7)//8)
        raw += data
        state = int.from_bytes(data, "little")
        vals = []
        for _ in range(n):
            state, val = divmod(state, 1 << width)
            if signed:
                assert val != 1
                val = (val//2) * (-1 if val & 1 else 1)
            vals.append(val << r)
        assert not state and shift_width(vals, signed) == (r, width)
        arrays.append(vals)
    check = stream.read(32)
    assert check == sha256(raw).digest()
    buf = raw + check
    return [rows, k], *arrays, len(buf), sha256(buf).hexdigest()


def signs(constant, marginal, fixed):
    # Twice the center and radius of an affine image of a binary box.
    center, radius = 2*constant, 0
    for i, v in enumerate(marginal):
        if i in fixed:
            center += 2*fixed[i]*v
        else:
            center += v
            radius += abs(v)
    return center >= radius, center <= -radius


def residual(c, v, g):
    weight = [v[t:2*g:2] for t in range(2)]
    act = v[2*g:2*g+8]
    cross = [v[2*g+8+j::8] for j in range(8)]
    w, x = {}, {}
    while True:
        count = len(w) + len(x)
        for j in range(8):
            pos, neg = signs(act[j], cross[j], w)
            if j not in x and (pos or neg):
                x[j] = int(not pos)
        for i in range(g):
            bounds = [signs(weight[t][i], [cross[j][i] if j//4 == t else 0
                                           for j in range(8)], x) for t in range(2)]
            pos, neg = map(all, zip(*bounds))
            if i not in w and (pos or neg):
                w[i] = int(not pos)
        if count == len(w) + len(x):
            break
    free = [i for i in range(g) if i not in w]
    branches = {}
    for bits in product(*[(x[j],) if j in x else (0, 1) for j in range(8)]):
        pair = []
        for t in range(2):
            on = [j for j, b in enumerate(bits) if b and j//4 == t]
            coeff = [weight[t][i] + sum(cross[j][i] for j in on) for i in range(g)]
            offset = c[t] + sum(act[j] for j in on) + sum(a*coeff[i] for i, a in w.items())
            pair.append((offset, [coeff[i] for i in free]))
        branches[sum(b << j for j, b in enumerate(bits))] = pair
    high = max(c[t] + sum(a for a in weight[t] if a > 0) for t in range(2))
    high += sum(a for a in v[2*g:] if a > 0)
    return free, w, branches, max(1, high.bit_length() - shift_width(c+v)[0])


def certify(g, u, branches, width, table):
    n, m = 2**u, len(branches)
    # Sum full binary levels, then charge every potential pair at each merge.
    work = m*sum(2**i for i in range(u+1)) + sum(j*n for j in range(2, m+1))
    peak = 2*m*n
    assert work <= 50_000_000 and peak <= 1_000_000

    def price(h):
        return 56 + (2*width*h+7)//8 + ((g+8)*h+7)//8

    remaining = set(range(n))
    successor = {}
    counts, rules, cuts = [n], [], []
    trials = checks = earlier = 0
    for degree in range(2, min(u, 3)+1):
        if price(len(remaining)) < table:
            break
        for pos, p in product(combinations(range(u), degree), range(2**degree)):
            mask = sum(1 << i for i in pos)
            old = sum(1 << i for j, i in enumerate(pos) if (p >> j) & 1)
            hits = {a for a in remaining if a & mask == old}
            if not hits:
                continue
            trials += 1
            # Enumerate all joint activations, including ones never optimal.
            diffs = [tuple(sum(-d[i] if old & (1 << i) else d[i] for i in pos)
                           for _, d in branch) for branch in branches.values()]
            good = all(max(d) <= 0 and min(d) < 0 for d in diffs)
            upper = list(map(max, zip(*diffs)))
            assert good == (max(upper) <= 0 and min(upper) < 0)
            if not good:
                continue
            checks += len(diffs)
            rules.append([list(pos), p])
            for a in hits:
                successor[a] = a ^ mask
                earlier += (a ^ mask) in successor
            remaining -= hits
            cuts.append((len(remaining), price(len(remaining))))
            if price(len(remaining)) < table:
                break
        counts.append(len(remaining))
    longest = 0
    for a in successor:
        seen = set()
        while a in successor:
            assert a not in seen
            seen.add(a)
            a = successor[a]
        assert a in remaining
        longest = max(longest, len(seen))
    assert remaining
    result = dict(weights=n, branches=m, counts=counts, trials=trials, rules=rules,
                  bound=price(len(remaining)), width=width, table=table, work=work,
                  peak=peak, status="smaller" if price(len(remaining)) < table else "abstain")
    return result, remaining, (checks, earlier, longest, cuts)


def skyline(pairs):
    out = []
    for y, x in sorted(pairs):
        if not out or x < out[-1][1]:
            out.append((y, x))
    return out


def audit(g, free, fixed, branches, remaining, losses, witnesses):
    front, charges = [], []
    best = [None] * (2**len(free))
    for pair in branches.values():
        values = []
        for c, d in pair:
            v = [c]
            for inc in d:
                v += [z+inc for z in v]
            values.append(v)
        for a, xy in enumerate(zip(*values)):
            best[a] = tuple(map(min, xy, best[a])) if best[a] else xy
        # Full sort at every trade, in the solver's decreasing gain/cost order.
        (x, dx), (y, dy) = pair
        trades = []
        for p, q in zip(dx, dy):
            if (q, p) < (0, 0):
                x, y = x+p, y+q
                p, q = -p, -q
            if p < 0:
                trades.append((q, p))
        row = [(y, x)]
        charges.append((1, len(front)+1))
        for q, p in sorted(trades, key=lambda a: Fraction(a[1], a[0])):
            charges.append((2*len(row), len(front)+3*len(row)))
            row = skyline(row + [(y+q, x+p) for y, x in row])
        total = len(row) + len(front)
        if front:
            charges.append((total, 2*total))
        front = skyline(front+row)
    assert front == skyline((y, x) for x, y in best)
    assert front == list(zip(losses[::2], losses[1::2]))
    efficient = set(front)
    assert all(i in remaining for i, (x, y) in enumerate(best) if (y, x) in efficient)
    for (y, x), z in zip(front, witnesses, strict=True):
        assert all((z >> i & 1) == b for i, b in fixed.items())
        a = sum((z >> i & 1) << j for j, i in enumerate(free))
        actual = tuple(c + sum(d[j] for j in range(len(free)) if a >> j & 1)
                       for c, d in branches[z >> g])
        assert actual == best[a] == (x, y)
    return sum(t[0] for t in charges), max(t[1] for t in charges)


def main():
    saved = loads((SAVED/"pairs.json").read_bytes())["rows"]
    cases = loads((SERVING/"bound/cases.json").read_bytes())
    assert len(cases) == len(saved) == 336
    totals = Counter()
    with (SAVED/"table.bin").open("rb") as tables, (SAVED/"curve.bin").open("rb") as curves:
        for i in range(168):
            shape, c, v, size, digest = frame(tables, b"SWB1")
            g = shape[0]//64
            free, fixed, branches, width = residual(c, v, g)
            out, keep, stats = certify(g, len(free), branches, width, size)
            checks, earlier, longest, cuts = stats
            dims, losses, masks, cost, fingerprint = frame(curves, b"SWF1")
            assert dims == shape and cost <= out["bound"] < size
            assert shift_width(losses)[1] <= width and max(masks).bit_length() <= g+8
            work, peak = audit(g, free, fixed, branches, keep, losses, masks)
            assert work <= out["work"] and peak <= out["peak"]
            assignments = out["weights"] * out["branches"]
            old = 56 + (2*assignments*width+7)//8 + (assignments*(g+8)+7)//8
            for r in (0, 1):
                a, b = cases[168*r+i], saved[168*r+i]
                assert (a["i"], a["rotation"], a["out"]) == (i, r, out)
                assert b["limit"] == old and a["screen"] > 0 and a["audit"] > 0
                assert (b["i"], b["rotation"], b["shape"], b["knots"]) == (i, r, shape, len(masks))
                for key, n, h in (("table", size, digest), ("curve", cost, fingerprint)):
                    rec = b[key]
                    assert (rec["bytes"], rec["digest"], rec["work"], rec["peak"]) == (n,h,work,peak)
            totals.update(dict(weights=2**len(free), branches=len(branches),
                               assignments=assignments, old_abstentions=int(old >= size), checks=checks,
                               trials=out["trials"], exclusions=len(cuts), earlier=earlier,
                               knots=len(masks), work=work, actual=cost, bound=out["bound"], table=size))
            totals["peak"] = max(totals["peak"], peak)
            if cuts:
                print(i, "survivors and byte bounds after each exclusion", cuts)
                print("rules, activation checks, earlier targets, longest chain",
                      len(cuts), checks, earlier, longest)
            if i == 131:
                assert cuts[-3:] == [(232,8872), (216,8264), (204,7808)]
                assert [len(p) for p, _ in out["rules"]] == [2]*26 + [3]*2
        assert not tables.read(1) and not curves.read(1)
    print("Per pass", dict(totals))
    both = [r["out"] for r in cases[:168]]
    print("fully fixed", sum(o["weights"] == o["branches"] == 1 for o in both))
    for key in ("work", "peak"):
        print("maximum", key, "and index", max((o[key], i) for i, o in enumerate(both)))
    for lo, hi in ((0,14), (14,168)):
        print(lo, hi-1, "stage counts", Counter(len(o["counts"]) for o in both[lo:hi]))
        print("bound and table bytes", *(sum(o[k] for o in both[lo:hi]) for k in ("bound","table")))
        for r in (0, 1):
            group = cases[r*168+lo:r*168+hi]
            print(r, "archived screen and audit ns", *(sum(a[k] for a in group) for k in ("screen","audit")))


if __name__ == "__main__":
    assert __debug__
    main()

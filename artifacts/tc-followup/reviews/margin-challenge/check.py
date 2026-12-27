"""Independent rational controls for the strict endpoint and the promised cube."""
from fractions import Fraction as F
from itertools import combinations, product

RHO, GAP = F(4, 5), F(1, 320)
D, H = RHO - GAP, RHO + GAP
R = 63
PAIRS = list(combinations(range(R), 2))
EXP = [i + 126*i*i for i in range(R)]


def separator():
    def scores(t):
        rows = [F(0), F(-1024)]
        rows.extend(2*(t-2*j+1) for j in range(1, 16))
        rows.extend(2*j-t for j in range(1, 16))
        rows.extend(t-31 + F(1, 32)*sum(t-32-j for j in range(1, s+1)) for s in range(32))
        assert all(isinstance(value, F) for value in rows)
        return rows

    start, end = scores(F(0)), scores(F(260))
    proj = [b-16*a for a, b in zip(start, end, strict=True)]
    masks = {}
    for j in range(64):
        values = scores(F(2*j+1, 2))
        order = sorted(range(64), key=values.__getitem__, reverse=True)
        assert values[order[15]] > values[order[16]]
        mask = frozenset(order[:16])
        masks[mask] = sum(proj[i] for i in mask)-sum(proj)/4
    dots = list(masks.values())
    assert len(dots) == R
    assert (max(dots[:31]), min(dots[31:])) == (F(-2875, 8), F(2925, 8))
    nu2 = (min(map(abs, dots))/(2**54 * 4096 * 24))**2 / 514
    loss = F(63, 62)*nu2
    assert isinstance(loss, F) and loss > 0
    print("strict masks", len(dots), "separator extrema", max(dots[:31]), min(dots[31:]))
    print("guaranteed loss", loss)


def boundary():
    # Constant diagonal c and constant off-diagonal z. The least eigenvalue is c-z.
    c = 1+GAP
    assert D < c*D < H < c*H < c
    assert c-c*H > F(1, 320) and RHO < H/c < H
    print("common diagonal", c, "cosines", D, H/c, H)


def decode(x, blocks, free, norm):
    # The oracle gives the squared norm divided by gamma.
    result = {}
    for left, right in blocks:
        ids = left + right
        edges = [e for e in free if e[0] in ids]
        if right and len(ids) == 2:
            i, j = ids
            result[edges[0]] = (norm({i: 1, j: 1})-x[i]-x[j])/2
        elif right and len(ids) == 3:
            (i,), (j, k) = sorted((left, right), key=len)
            value = norm({i: 3, j: 1, k: 2})-9*x[i]-x[j]-4*x[k]
            [(a, b)] = [(a, b) for a, b in product((D, H), repeat=2)
                        if 4*D <= value-6*(a+2*b) <= 4*H]
            result[tuple(sorted((i, j)))] = a
            result[tuple(sorted((i, k)))] = b
        else:
            w = {i: 1 << EXP[i] for i in ids}
            if right:
                flip = {i: w[i] if i in left else -w[i] for i in ids}
                signal = (norm(w)-norm(flip))/4
            else:
                signal = (norm(w)-sum(x[i]*w[i]**2 for i in ids))/2
            code = (signal-D*sum(w[i]*w[j] for i, j in edges))/(H-D)
            assert code.denominator == 1
            for i, j in edges:
                result[i, j] = (D, H)[(code.numerator >> (EXP[i]+EXP[j])) & 1]
    return result


def cube(sign):
    # Unit clique, 2 by 2, star, then 27 isolated reciprocal pairs.
    a, b, *rest = [F(t+1, t)**sign for t in range(1000, 1029)]
    lengths = [F(1), F(1), a, a, 1/a, 1/a, b, 1/b, 1/b]
    lengths.extend(v for t in rest for v in (t, 1/t))
    x = [v*v for v in lengths]  # The common 63 diagonal replies.
    assert len(x) == R and 1-GAP <= min(x) <= max(x) <= 1+GAP
    groups = {}
    for i, value in enumerate(x):
        groups.setdefault(value, []).append(i)
    blocks = [(groups[1], [])] + [(g, groups[1/v]) for v, g in groups.items() if v > 1]
    free = [(i, j) for i, j in PAIRS if x[i]*x[j] == 1]
    assert len(free) == 34
    for extreme in (0, 1):
        z = {}
        for i, j in PAIRS:
            scale = lengths[i]*lengths[j]
            if scale != 1:
                value = (H if scale < 1 else D)*scale**extreme
                assert D <= value <= H
                assert (value/scale >= H) == (x[i]*x[j] < 1)
                assert (value/scale <= D) == (x[i]*x[j] > 1)
                z[i, j] = value
        for pattern in range(128):
            # Exhaust the first seven bits and cycle them over the isolated pairs.
            target = {e: (D, H)[(pattern >> (j % 7)) & 1] for j, e in enumerate(free)}
            z.update(target)
            calls = 0

            def norm(w):
                nonlocal calls
                calls += 1
                return sum(w[i]*w[j]*(x[i] if i == j else z[min(i, j), max(i, j)])
                           for i in w for j in w)

            observed = [norm({i: 1}) for i in range(R)]
            assert observed == x and calls == 63
            linear_calls = calls+1
            assert decode(observed, blocks, free, norm) == target and calls == 94
            linear = sum(z[e]*(1 << j) for j, e in enumerate(free))
            code = (linear-D*((1 << len(free))-1))/(H-D)
            assert code.denominator == 1 and linear_calls == 64
            assert all((D, H)[(code.numerator >> j) & 1] == target[e] for j, e in enumerate(free))
    print("orientation", sign, "cases 256, forced", len(PAIRS)-len(free), "free", len(free),
          "linear", linear_calls, "norms", calls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    assert len({EXP[i]+EXP[j] for i, j in PAIRS}) == 1953
    separator()
    boundary()
    cube(1)
    cube(-1)

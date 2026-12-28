"""Exact primal/dual checks for the quadratic segment-count examples."""
from fractions import Fraction as Q
from itertools import product


def make_instance(k, n):
    scale = Q(1, 4*k)
    eps = Q(1, n+1)
    s = [0] + [(-1)**(i+1) for i in range(1, k+1)]
    slopes = [s[i] - s[i-1] for i in range(1, k+1)] + [0]
    controls = []
    for i in range(1, k+1):
        d = slopes[i-1] - slopes[i]
        controls.append((Q(1, 2), d > 0, scale*abs(d)*i, scale*abs(d)))
    probes = [(Q(j, 2*(n+1)), False, scale*eps, scale*eps)
              for j in range(1, n+1)]
    rows = []
    for p, opposite, w1, w2 in controls + probes:
        z = ((1+w1)/2, (1 + (-w2 if opposite else w2))/2)
        residuals = [v - p/2 for v in z]
        raw = tuple(h + int(h > 0) - int(h < 0) for h in residuals)
        clipped = tuple(max(-1, min(1, x)) for x in raw)
        assert max(map(abs, raw)) <= 2
        assert all(x in (-1, 0, 1) for x in clipped)
        table = {(x, y, t): (x*y+clipped[t] - (p/2+raw[t]))**2
                 for x, y, t in product((0, 1), repeat=3)}
        rows.append((p, opposite, w1, w2, table))
    roots = []
    for r in range(1, k):
        for j in range(n+1):
            level = eps*(n-j)
            lam = r + (level - s[r])/(s[r+1]-s[r])
            assert r < lam < r+1
            roots.append((lam, j))
    return rows, roots


def witness(rows, k, q, lam):
    states = [(1, 1, q), (0, 0, q), (1, 0, Q(1, 2)-q), (0, 1, Q(1, 2)-q)]
    errors = [Q(0), Q(0)]
    for i, (p, opposite, w1, w2, table) in enumerate(rows):
        total = Q(0)
        for y, z, prob in states:
            if not prob:
                continue
            if i < k:
                x = y if w1 > lam*w2 else int(z != opposite)
                on = x*prob
            elif z == 0:
                on = Q(0)
            elif y == 1:
                on = min(p, q)
            else:
                on = max(Q(0), p-q)
            assert 0 <= on <= prob
            total += on
            for t, bit in enumerate((y, z)):
                errors[t] += on*table[1, bit, t] + (prob-on)*table[0, bit, t]
        assert total == p
    return errors


def check(k, n):
    rows, roots = make_instance(k, n)
    atoms = []
    for bits in product((0, 1), repeat=len(rows)+2):
        weighted = [sum(row[-1][xi, bits[t-2], t] for row, xi in zip(rows, bits))
                    for t in (0, 1)]
        atoms.append((bits, weighted))
    assert len(set(lam for lam, _ in roots)) == (k-1)*(n+1)
    for lam, j in roots:
        alpha = Q(0)
        potential = []
        h_same = h_opposite = Q(0)
        for i, (p, opposite, w1, w2, table) in enumerate(rows):
            alpha += table[0, 0, 0] + lam*table[0, 0, 1]
            h = min(w1, lam*w2) if (i < k or i >= k+j) else Q(0)
            if opposite:
                h_opposite += h
            else:
                h_same += h
            potential.append(-w1 - (0 if opposite else lam*w2) + h)
        assert h_same == h_opposite
        potential.extend([-h_opposite, Q(0)])
        dual = alpha + sum(u*row[0] for u, row in zip(potential, rows)) - h_opposite/2
        # Pointwise inequalities over every atom, no joint law assumed.
        for bits, (d1, d2) in atoms:
            assert d1 + lam*d2 >= alpha + sum(u*x for u, x in zip(potential, bits))
        left, right = [witness(rows, k, Q(i, 2*(n+1)), lam) for i in (j, j+1)]
        for d1, d2 in (left, right):
            assert d1 + lam*d2 == dual
        assert abs(left[1]-right[1]) == Q(1, 4*k*(n+1))
    print(f"K={k} P={n}, certified {len(roots)} distinct exposed segments, "
          + f"{len(atoms)} atoms per supporting line")


if __name__ == "__main__":
    for sizes in ((2, 1), (3, 2), (4, 3), (4, 4)):
        check(*sizes)

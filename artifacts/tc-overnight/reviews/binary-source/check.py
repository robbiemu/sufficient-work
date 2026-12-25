"""Exact independent tests for binary-source.md. No imports from the target."""
from fractions import Fraction as F
from itertools import product


def gain(point):
    p, a, b = point
    if p in (0, 1):
        assert a == b == 0
        return (F(0), F(0))
    return tuple(x*x/(p*(1-p)) for x in (a, b))


def edges(atoms):
    # Enumerate all cube edges. Retain those exposed in the moment projection.
    total = sum(w for w, x, y in atoms)
    mean = [sum(F(row[0], total)*row[k] for row in atoms) for k in (1, 2)]
    generators = [(F(w, total), F(w, total)*(x-mean[0]), F(w, total)*(y-mean[1]))
                  for w, x, y in atoms]
    full, exposed = [], []
    for j, (_, a, b) in enumerate(atoms):
        others = [k for k in range(len(atoms)) if k != j]
        offsets = [(atoms[k][1]-a, atoms[k][2]-b) for k in others]
        lines = {F(y, x) if x else None for x, y in offsets}
        before = len(exposed)
        for bits in product((0, 1), repeat=len(others)):
            point = tuple(sum(t*generators[k][i] for t, k in zip(bits, others))
                          for i in range(3))
            step = generators[j]
            end = tuple(a+b for a, b in zip(point, step))
            full.append((point, step, (gain(point), gain(end))))
            # Signed offsets fit in an open half-plane iff one of them starts
            # a counterclockwise sweep covering all of them in less than pi.
            signed = [((2*t-1)*x, (2*t-1)*y) for t, (x, y) in zip(bits, offsets)]
            if any(all(u*y > v*x or (u*y == v*x and u*x+v*y > 0)
                       for x, y in signed) for u, v in signed):
                exposed.append(full[-1])
        assert len(exposed)-before == 2*len(lines)
    return full, exposed


def sign(x):
    return (x > 0) - (x < 0)


def radical(u, v, d):
    # Exact sign of u+v*sqrt(d) for rational arguments and d >= 0.
    if not d or not v:
        return sign(u)
    if not u or sign(u) == sign(v):
        return sign(v)
    return sign(u)*sign(u*u-v*v*d)


def compare(pool, f, z):
    """Sign of optimal first gain minus f at second floor z, or -2 if infeasible."""
    best = -2
    for (p, a, b), (w, x, y), ends in pool:
        for g, h in ends:
            if h >= z:
                best = max(best, sign(g-f))
        # At an interior endpoint Q(s)=A s^2+B s+C vanishes for coordinate 2.
        A, B, C = y*y+z*w*w, 2*b*y-z*w*(1-2*p), b*b-z*p*(1-p)
        d = B*B-4*A*C
        if not A or d < 0:
            continue
        for e in (-1, 1):
            if radical(-B, e, d) <= 0 or radical(2*A+B, -e, d) <= 0:
                continue
            # Reduce coordinate 1 modulo Q before testing the root.
            U, V, W = x*x+f*w*w, 2*a*x-f*w*(1-2*p), a*a-f*p*(1-p)
            m, k = A*V-B*U, A*W-C*U
            best = max(best, radical(2*A*k-B*m, e*m, d))
    return best


def signs():
    for c in map(F, ("0", "1/3", "2/3", "1")):
        atoms = [(1+c*x*y, x, y) for x, y in product((-1, 1), repeat=2) if 1+c*x*y]
        full, exposed = edges(atoms)
        det = {g for _, _, ends in full for g in ends}
        h = (1+c)/(3-c)
        cases = {F(0): F(1)}
        for j in range(6):
            q = h+(1-h)*j/5
            r = (1+c-(1-c)*q)**2/(4*q)
            cases[q], cases[r] = r, q
        for z, f in cases.items():
            assert compare(full, f, z) == compare(exposed, f, z) == 0
            feasible = [a for a, b in det if b >= z]
            assert max(feasible) == (1 if z <= c*c else h if z <= h else c*c)
            mix = [a+(x-a)*(z-b)/(y-b) for a, b in det for x, y in det if b < z < y]
            assert max(feasible+mix) == min(1, 1+c*c-z)
        assert compare(full, 0, F(6, 5)) == -2
        print("signs", c, "exact budgets", len(cases), "edges", len(exposed), "of", len(full))


def finite():
    # Nonuniform masses. Second coordinate constant in the first case.
    cases = {
        "constant": [(1, -3, 1), (2, 0, 1), (3, 5, 1)],
        "line": [(3, -2, 4), (1, 1, -2), (4, 2, -4), (2, 3, -6)],
        "ties": [(2, -1, 0), (5, 0, 0), (3, 1, 0), (1, 0, -1), (4, 0, 1)],
        "parabola": [(1+x, x, x*x) for x in range(5)],
    }
    for name, atoms in cases.items():
        full, exposed = edges(atoms)
        xmax, ymax = (max(g[i] for _, _, ends in full for g in ends) for i in (0, 1))
        tests = {(i*xmax/4, j*ymax/4) for i, j in product(range(6), repeat=2)}
        tests.update(g for _, _, ends in full for g in ends)
        for f, z in tests:
            assert compare(full, f, z) == compare(exposed, f, z)
        print(name, "gain tests", len(tests), "edges", len(exposed), "of", len(full))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    signs()
    finite()

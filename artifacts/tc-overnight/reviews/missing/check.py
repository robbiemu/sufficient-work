"""Independent rational checks of the prescribed-budget example."""
from fractions import Fraction as Q
from math import isqrt

E0, E1, E2 = (tuple(Q(i == j) for i in range(3)) for j in range(3))
HALF = Q(1, 2)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y, strict=True))


def scale(k, x):
    return tuple(k * a for a in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def err(x, y):
    return sum((a - b)**2 for a, b in zip(x, y, strict=True))


def apply(U, v):
    return add(scale(v[0], U[0]), scale(v[1], U[1]))


def coordinates(frame, f):
    return tuple(dot(v, f) for v in frame)


def solve(v, z, f, g):
    """Interpolate two columns by inverting the private input matrix."""
    d = v[0] * z[1] - v[1] * z[0]
    assert d
    return (scale(1/d, add(scale(z[1], f), scale(-v[1], g))),
            scale(1/d, add(scale(-z[0], f), scale(v[0], g))))


def rotation(a, b):
    return Q(b*b - a*a, b*b + a*a), Q(2*a*b, b*b + a*a)


def source(angles):
    t = len(angles)
    n = 6*t + 3
    columns = []
    for c, s in angles:
        assert c > 0 and s > 0 and c*c + s*s == 1
        for sign in [-1, 1]:
            columns.extend([(0, c, sign*s), (0, s, -sign*c), E0])
    columns.extend([E0, E0, E2])
    jobs = [(0, j, Q(1, 2*n), f) for j, f in enumerate(columns)]
    jobs += [(i+1, 3*i, Q(1, 4*t), E0) for i in range(2*t)]
    assert sum(m for _, _, m, _ in jobs) == 1
    atoms = []
    lengths = []
    # The two-plane comparison changes the shared labels and their law.
    alt_U = [(E0, E1), (E2, E1)]
    alt_V = [(1, 0) if f == E0 else (f[2], f[1]) for f in columns]
    assert len(alt_U) <= 2*t+1 and len(alt_V) == n
    assert all(abs(x) <= 1 for v in alt_V for x in v)
    for gamma, (i, j, m, f) in enumerate(jobs, 1):
        X = scale(gamma, f), scale(gamma, E1)
        Y = (Q(1, gamma), 0), (0, Q(1, gamma))
        lengths.append((sum(dot(v, v) for v in X), *(dot(y, y) for y in Y)))
        first, second = (apply(X, y) for y in Y)
        assert (first, second) == (f, E1)
        u = alt_U[int(first != E0)]
        assert apply(u, alt_V[j if i == 0 else n-2]) == first
        assert apply(u, (0, 1)) == second
        atoms.append((i, j, m, first, second))
    assert all(len(set(field)) == n+2*t for field in zip(*lengths))
    return atoms


def route(atoms, t, mask):
    n = 6*t + 3
    joint = {}
    neighbors = [set() for _ in range(2*t+1)]
    conditional = {}
    for i, j, m, f, g in atoms:
        if i == 0 and j < 6*t and not mask & (1 << (j//6)):
            j += 2 - 2*(j % 3)
        b = int(i != 0)
        assert (i, j, b) not in joint
        joint[i, j, b] = m, f, g
        for slot, goal in [(j, f), (n+b, g)]:
            neighbors[i].add(slot)
            assert dot(goal, goal) == 1
            prior = conditional.setdefault((i, slot), goal)
            assert prior == goal
    assert neighbors[0] == set(range(n+1))
    assert all(row == {3*i, n+1} for i, row in enumerate(neighbors[1:]))
    assert {key: data[0] for key, data in joint.items()} == {
        (i, j, int(i != 0)): m for i, j, m, _, _ in atoms}
    columns = [conditional[0, j] for j in range(n)]
    for p in range(3):
        for q in range(3):
            h1 = sum(m*f[p]*f[q] for (i, _, _), (m, f, g) in joint.items() if not i)
            h2 = sum(m*g[p]*g[q] for (i, _, _), (m, f, g) in joint.items() if not i)
            assert h1 == (p == q)*Q((2*t+2, 2*t, 2*t+1)[p], 2*n)
            assert h2 == (p == q == 1)*HALF
    for i in range(t):
        assert dot(columns[6*i], columns[-2]) == 1 - ((mask >> i) & 1)
    return columns, joint


def check_code(joint, frame, B, active, U, V, Z, cap):
    n, t = len(V), (len(U)-1)//2
    assert all(dot(a, b) == (i == j) for i, a in enumerate(frame) for j, b in enumerate(frame))
    assert all(apply(frame, coordinates(frame, u)) == u for u in U[0])
    words = [*V, *Z, *(u for matrix in U for u in matrix)]
    assert len(Z) == 2 and sum(map(len, words)) == 6*(2*t+1) + 2*n + 4
    if cap is not None:
        assert all(abs(x) <= cap for v in words for x in v)
    D1 = D2 = small = change = 0
    for (i, j, b), (m, f, g) in joint.items():
        y = apply(U[i], V[j])
        D1 += m*err(y, f)
        D2 += m*err(apply(U[i], Z[b]), g)
        if i:
            small += m*err(y, f)
        else:
            change += m*err(y, apply(frame, coordinates(frame, f)))
    eps = D1 - (2*t + 1 - min(Q(1), 2*B))/(2*n)
    assert D2 <= B and eps >= 0
    assert D1 + D2/n >= Q(2*t+1, 2*n) and D1 >= Q(t, n)
    tilt = 1 - sum(dot(u, E0)**2 for u in frame)
    floor = (1 - sum(dot(u, E1)**2 for u in frame))/2
    assert D2 >= floor
    assert eps == tilt/(2*n) + change + small + (min(B, HALF)-floor)/n
    if cap is not None and B <= HALF:
        if eps < Q(1, 32*n):
            assert B - floor <= n*eps and tilt <= 2*n*eps and change <= eps
            assert abs(frame[1][2]**2/2 - B) <= n*eps
            # The two shifted Gram matrices must be positive definite in these cases.
            rows = tuple(zip(*(coordinates(frame, apply(U[0], v)) for v in V)))
            for (a, b), shift in [(rows, 1), (U[0], 1/(2*n*cap**2))]:
                aa, bb = dot(a, a) - shift, dot(b, b) - shift
                assert aa > 0 and aa*bb > dot(a, b)**2
            for j in range(0, 6*t, 3):
                assert dot(V[j], V[j]) >= 1/(24*cap**2)
                y = apply(U[0], V[j])
                assert dot(y, y) >= Q(1, 48*n)/cap**4
        # Bound the RHS of (3) from above using lower integer square roots.
        for h, eta in active.items():
            upperC = Q(1, 2*isqrt(12*n))
            lowerL = 2*isqrt(2*n) + 2*n/eta
            test = max(0, upperC/cap**2 - 2*abs(B-h)/eta)
            assert eps >= min(Q(1, 32*n), (test/lowerL)**2)
    return eps, D2


def check(angles):
    t = len(angles)
    atoms = source(angles)
    n = 6*t + 3
    sizes = (2*t+1, n, 2)
    fields = [(m-1).bit_length() for m in sizes]
    assert all(2**(b-1) < m <= 2**b for m, b in zip(sizes, fields, strict=True))
    levels = [(s, c) for c, s in angles]
    levels += [rotation(i, j) for i, j in [(0, 1), (1, 1), (2, 3),
                                          (10000, 30001), (10000, 29999)]]
    trials = crossings = capped = near = improved = 0
    for mask in range(1 << t):
        columns, joint = route(atoms, t, mask)
        active = {c*c/2: min(c, s) for i, (c, s) in enumerate(angles) if mask >> i & 1}
        seen = set()
        cases = [(x, y, y*y/2) for x, y in levels] + [(Q(0), Q(1), Q(3, 4))]
        for x, y, B in cases:
            killed = []
            for sign in [-1, 1]:
                trials += 1
                frame = E0, (0, x, sign*y)
                coords = [coordinates(frame, f) for f in columns]
                assert any(a*d != b*c for a, b in coords for c, d in coords)
                zero = [j for j in range(0, 6*t, 3) if not any(coords[j])]
                assert len(zero) == int(B in active)
                if zero:
                    crossings += 1
                    killed.extend(zero)
                    seen.add(B)
                for cap in [None, Q(1), Q(2), Q(7, 2)]:
                    A = Q(1) if cap is None else cap
                    U = [tuple(scale(1/A, v) for v in frame)]
                    V = [scale(A, v) for v in coords]
                    Z = [scale(A, coordinates(frame, E1)), (A, A)]
                    for j in range(0, 6*t, 3):
                        a, b = V[j]
                        if not a and not b and cap is None:
                            V[j] = (0, Q(1, 17))
                        if not a and cap is not None and abs(b) < 1/A:
                            V[j] = (0, (-1 if b < 0 else 1)/A)
                        U.append(solve(V[j], Z[1], E0, E1))
                    eps, second = check_code(joint, frame, B, active, U, V, Z, cap)
                    assert second == min(B, HALF)
                    if cap is None:
                        assert eps == Q(len(zero), 2*n*17**2)
                        continue
                    capped += 1
                    d = min((abs(h-min(B, HALF)) for h in active), default=Q(1))
                    assert eps <= Q(t, n)*max(0, 1/A**2-2*d)**2
                    for h, eta in active.items():
                        lowerC = Q(1, 2*(isqrt(12*n)+1))
                        if 0 < 2*abs(B-h)/eta < lowerC/A**2:
                            assert eps > 0
                            near += 1
                    if t == 1 and zero and cap == 2 and sign == 1:
                        improved += 1
                        V[zero[0]] = scale(Q(72, 73), V[zero[0]])
                        better, second = check_code(joint, frame, B, active, U, V, Z, cap)
                        assert (B, eps, better, second) == (Q(9, 50), Q(1, 288), Q(1, 292), B)
            if B in active:
                assert len(set(killed)) == 2
        assert seen == set(active)
    assert improved == int(t == 1)
    print(f"t={t} atoms={len(atoms)} bits={sum(fields)} masks={1<<t} "
          f"free={trials} blocked={crossings} capped={capped} positive_near={near}")


def tilted(angles):
    """Feasible examples with a rotated anchor, slack and inexact small products."""
    columns, joint = route(source(angles), 1, 1)
    h, active = Q(9, 50), {Q(9, 50): Q(3, 5)}
    A = Q(16)
    count = 0
    for k in [-1, 1]:
        x, y = Q(4, 5), k*Q(3, 5)
        for l in [-1, 1]:
            c, s = rotation(l, 400)
            frame = (c, -s*y, s*x), (0, x, y)
            U = [tuple(scale(1/A, v) for v in frame)]
            V = [scale(A, coordinates(frame, f)) for f in columns]
            V[-1] = add(V[-1], (0, A*s/10))
            b = add(coordinates(frame, E1), (s/10, 0))
            Z = [scale(A, b), (A, A)]
            for j in [0, 3]:
                U.append(solve(V[j], Z[1], scale(1-s/8, E0), add(E1, scale(s/10, E2))))
            # Apply an invertible shear and rescaling to all private inputs.
            G = (Q(9, 10), 0), (-Q(1, 20), Q(9, 10))
            changed = ([solve(*G, *u) for u in U], [apply(G, v) for v in V],
                       [apply(G, z) for z in Z])
            assert dot(*changed[0][0]) != 0
            for shift in [-1, 0, 1]:
                B = h + shift*s*s/16
                eps, second = check_code(joint, frame, B, active, U, V, Z, A)
                assert 0 < eps < Q(1, 288) and second < B
                assert 2*abs(B-h)/active[h] < Q(1, 22)/A**2
                assert check_code(joint, frame, B, active, *changed, A) == (eps, second)
                count += 2
    print(f"tilted feasible codes with slack and positive bound={count}")


if __name__ == "__main__":
    one = [(Q(3, 5), Q(4, 5))]
    check(one)
    check([(Q(20, 101), Q(99, 101)), (Q(99, 101), Q(20, 101))])
    check(one + [(Q(4, 5), Q(3, 5)), (Q(5, 13), Q(12, 13))])
    tilted(one)
    print("A=2 h=9/50 improved feasible excess 1/288 -> 1/292")
    print("free label law with the same field capacities and cap 1 gives zero losses")

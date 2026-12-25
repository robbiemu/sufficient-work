"""Independent rational checks for scalar-rate.md. Run with assertions enabled."""
from fractions import Fraction as Q
from itertools import product


def source(b):
    h = 2 ** (b - 1)
    r = 16 * h
    c = 4 * r ** (h - 1)
    draws = [(0, 1, 0), (1, c, 0)] + [(4, r**j, 1) for j in range(h - 1)]
    return h, c, draws


def splits(b):
    n = 2**b
    for u in range(1, n + 1):
        for v in range(1, n // u + 1):
            for w in range(1, n // (u * v) + 1):
                yield u, v, w


def separation(b):
    h, c, draws = source(b)
    targets = sorted(x * a for x, a, _ in draws)
    d = Q(1, 100*c)
    cp = 16 - Q(12, h)
    budget = 16 - Q(16, h)
    assert len(targets) == h + 1 and min(v-u for u, v in zip(targets, targets[1:])) == 4
    assert {s for s in splits(b) if s[2] == 1 and s[0] > 1 and s[1] >= h} == {(2, h, 1)}
    assert all(u*v <= h for u, v, w in splits(b) if w > 1)
    assert Q(32*(h-1), h+1) > cp > budget and budget/cp + Q(1, 8*h) < 1
    assert (h+1)*d*d < cp and (4-8*d/(4-d))**2 > cp
    for i, x in enumerate(targets[1:-1], 1):
        y = targets[i+1]
        assert (x+3)/(4-d) < (y-3)/(d if y == c else 4+d)
        rho = (y-d)/(x+d)
        assert rho >= 8*h and 16*(rho-1)**2 > cp*(1+rho*rho)


def costs(draw, u, v, w):
    x, a, d = draw
    return (x*a-u*v)**2, (x*d-u*w)**2


def dominance(b):
    """Probe perturbed tables at the exact sufficient cap, using u/A, A*v, A*w."""
    h, c, draws = source(b)
    d = Q(1, 100*c)
    m = 10000*c*c*h
    count = 0
    for small, low_row, sign, direction in product((True, False), (0, 1), (-1, 1), (-1, 1)):
        if small and low_row:
            continue
        for z in ((d/8, Q(0)) if low_row else (d/8,)):
            e = Q(299, 100) if small else d*Q(99, 100)
            u = [z, Q(1)]
            v = {a: 4*a+sign*(-1)**j*e for j, (_, a, _) in enumerate(draws[2:])}
            v[c] = (c+direction*e)/u[low_row]
            w = 4+direction*d/2 if small else 4*(h-1)/(h-1+z*z+u[low_row]**2)
            assert 0 < min(v.values()) <= max(v.values()) <= m and 0 < w <= m
            assert len(u)*len(v) == 2**b
            second = 0
            for draw in draws:
                x, a, _ = draw
                preferred = {0: 0, 1: low_row, 4: 1}[x]
                chosen = costs(draw, u[preferred], v[a], w)
                assert chosen[0] < (9 if small else d*d)
                if small:
                    assert chosen[1] < d*d
                second += chosen[1]
                for i, val in product(range(2), v.values()):
                    alt = costs(draw, u[i], val, w)
                    ref = costs(draw, u[i], v[a], w) if x == 1 and low_row else chosen
                    assert all(a <= b for a, b in zip(ref, alt))
                    # The two product signs can vary independently for a single message.
                    for t, r in product((-1, 1), repeat=2):
                        signed = costs(draw, u[i], t*val, r*w)
                        assert all(a <= b for a, b in zip(alt, signed))
            assert second < 16-Q(12, h)
            count += 1
    return count


def low_end(b, A):
    """Bound the endpoint and the unique stationary point in T = A^2 z."""
    h, c, _ = source(b)
    k, m = h-1, A*A
    assert m >= 10000*c*c*h
    root_lo = c-Q(16*c, m*m)
    def f(t):
        return 16*t - m*m*(c-t)*(1+Q(t*t, m*m))**2
    assert f(root_lo) < 0 < f(c)
    for r in (Q(3), Q(1), Q(1, A), Q(0)):
        t = c-r
        E = 32*t*t/(m*m)
        assert 0 < E < Q(1, 16*(100*c)**2)
        max_t2 = m*m*k*E/(2*(16*k-E))
        gap = Q(2*c**3, k*m*m)
        assert t*t < max_t2 < (t+gap)**2
        if r:
            lo, hi = t, t+gap
            assert hi < root_lo
        else:
            lo, hi = root_lo, Q(c)
        lower = min(8, (c-hi)**2 + 16*lo*lo/(m*m+lo*lo))
        upper = min(8, (c-lo)**2 + 16*hi*hi/(m*m+hi*hi))
        assert lower <= upper
        if r == 3:
            assert lower == upper == 8
        elif r:
            assert 0 < r-gap and (r-gap)**2 <= lower and upper < r*r+Q(16*c*c, m*m)
        else:
            assert 1-Q(2*c*c, m*m) < lower*m*m/(16*c*c) <= upper*m*m/(16*c*c) <= 1


def upper_end(b, A):
    """Certify three mixed-message witnesses using a supporting price at fixed books."""
    h, c, draws = source(b)
    k, m = h-1, A*A
    for scale in (1, 16, 32):
        eta = Q(scale, m*m)
        z, tau = eta, eta/(1-eta)
        y = 4*k/(h-eta)
        E = 16*k*(1-eta)/(h-eta)
        u = [z, Q(1)]
        v = {a: Q(4*a) for _, a, _ in draws[2:]}
        v[1] /= 1+z*z
        v[c] = Q(c)
        assert max(v.values()) <= m and y <= m and 0 < tau < 1
        p = c*c*(1-z)**2/(y*y*(1-z*z))
        L = D = 0
        for draw in draws:
            x, a, _ = draw
            mass = {0: 1, 1: tau, 4: 0}[x]
            all_costs = [costs(draw, i, j, y) for i, j in product(u, v.values())]
            value = min(l+p*d for l, d in all_costs)
            for i, prob in zip(u, (mass, 1-mass)):
                l, d = costs(draw, i, v[a], y)
                if prob:
                    assert l+p*d == value
                L += prob*l
                D += prob*d
        assert D == E < Q(16*k, h)
        assert L == c*c*eta - (c*c-16/(1+eta**2))*eta**2 < c*c*eta
        if scale == 1:
            assert L < min(8, Q(c*c, 4), Q(4*c*c, m*m)/(1+Q(c*c, 4*m*m)))
        # Uniform two-branch bounds for these budgets, conditional on the reduction.
        zmax = Q(2*c, m)
        assert 16*zmax**2/(1+zmax**2) > Q(16*c*c, m*m)
        assert (eta+zmax**2)/(1-zmax**2) < Q(1, 2)
        t = c-Q(4*c, m)
        d_lo = 16*t*t/(m*m+t*t)
        s_lo = c*c*eta*(1-zmax)**2/(1+zmax**2)
        estimate = min(Q(16*c*c, m*m), c*c*eta)
        assert (1-5*zmax)*estimate < min(d_lo, s_lo) <= min(L, Q(16*c*c, m*m+c*c)) <= estimate


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    for bits in (0, 1):
        assert all(sum(i > 1 for i in s) <= 1 for s in splits(bits))
    for bits in range(2, 9):
        separation(bits)
    print("All splits through 8 bits and adjacent separation bounds passed")
    n = sum(dominance(bits) for bits in range(2, 6))
    print(n, "perturbed representatives passed joint action and sign checks")
    for bits in (2, 3, 4):
        _, c, _ = source(bits)
        for A in (300*c, 1200*c):
            low_end(bits, A)
            upper_end(bits, A)
    print("24 small-budget enclosures and 18 upper-end supporting prices passed")
    print("6 strict randomized improvements over the deterministic bound passed")

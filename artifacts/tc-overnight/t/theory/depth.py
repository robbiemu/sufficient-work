"""Exact replay of a softsign stack and its limiting order comparisons."""
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
from runpy import run_path

base = run_path(str(Path(__file__).with_name("signal.py")))
inner, linear, outer, product, pullback, norm2, signed2, direction, ranking = (
    base[name] for name in "inner linear outer product pullback norm2 signed2 direction ranking".split())
K, N, M, sign, pool, sources, beta, c, R, e, b, v, f = (
    base[name] for name in "K N M sign pool sources beta c R e b v f".split())
theta = Q(2, 3)
kappa = R/beta**2 + Q(1, 2)
lim_energy = kappa + 4/(1-theta**2)
lim_signal = R/(4*beta**2) + Q(1, 2) + 1/(1-theta**2)
eta = {i: Q(i, 10*M) for i in sources}


def a_after(a, j):
    return a/(1+j*a)


def energy(a, depth):
    return (kappa*a_after(a, depth)**2 +
            4*sum(theta**(2*(depth-j))*a_after(a, j)**2 for j in range(1, depth+1)))


def direct(depth):
    p = theta**(2*depth)
    ssum = (1-p)/(1-theta**2)
    width = p/(1+4*ssum)
    B = R + beta**2*(Q(1, 8) + 4*p + Q(4, 9)*ssum)
    W = R/4 + beta**2*(Q(1, 2) + 4*p + ssum)
    cap = beta**2*(energy(Q(11, 10), depth) + 6*p)
    lower = (W - cap/(2*K))/(W + cap/(2*K))
    assert cap < Q(5, 3)*W and lower > Q(91, 101)
    E, C = {}, {f: {e: 1}, v: {b: Q(-1, 2), f: Q(1, 2)}}
    scale = {f: Q(2), v: Q(3, 2)}
    for i in sources:
        x, y = ("x", i), ("y", i)
        E[i] = {e: 1, b: sign[i], x: 1-eta[i]}
        C[y] = {x: (1+width*eta[i])/(1-eta[i])}
    avg = linear((Q(1, M), E[i]) for i in sources)
    E[-1], E[-2] = {**avg, v: -2}, {**avg, v: 2}

    heads, full, radii = {}, {}, []
    for i in sources:
        h = [product(C, E[i])]
        acts = []
        for _ in range(depth):
            u = {j: x/(1+abs(x)) for j, x in h[-1].items()}
            acts.append(u)
            h.append({j: scale.get(j, 1)*x for j, x in u.items()})
        logits = product(E, h[-1])
        assert logits == {-1: sign[i], -2: -sign[i]}
        mass = {j: Q(2)**int(logits.get(j, 0)) for j in E}
        total = sum(mass.values())
        label = -1 if sign[i] > 0 else -2
        err = {j: w/total - int(j == label) for j, w in mass.items()}
        heads[i] = outer("E", err, h[-1])
        terms = [(1, heads[i])]
        grad = pullback(E, err)
        for j in reversed(range(depth)):
            terms.append((1, outer(j, grad, acts[j])))
            grad = {l: delta*scale.get(l, 1)/(1+abs(h[j].get(l, 0)))**2
                    for l, delta in grad.items()}
        terms.append((1, outer("E", {i: 1}, pullback(C, grad))))
        terms.append((1, outer("C", grad, E[i])))
        full[i] = linear(terms)
        radius = beta**2*(energy(1+width*eta[i], depth) + p*(2+4*(1-eta[i])**2))
        radii.append(radius)
        assert radius < cap
        assert norm2(full[i]) == B + W + radius + 2*sign[i]*beta*c*theta**depth
        if i:
            assert inner(full[i], full[0]) == B + sign[i]*W + (1+sign[i])*beta*c*theta**depth
    assert all(x > y for x, y in zip(radii, radii[1:]))
    H, F = [ranking({i: signed2(g[i], g[0]) for i in pool}) for g in (heads, full)]
    assert H == list(range(1, 2*K+1)) + list(range(N, 2*K, -1))
    assert F == list(range(2*K, 0, -1)) + list(range(2*K+1, N+1))
    S, T = set(H[:K]), set(F[:K])
    score = signed2(direction(full, pool, S), direction(full, pool, T))
    assert score >= lower**2
    trunc = isqrt(score.numerator*10**9*10**9 // score.denominator)
    print(f"depth {depth}, overlap {len(S&T)}/{K}, cosine x 1e9 floor {trunc}, "
          f"bound x 1e9 floor {lower*10**9//1}")


def limit_order(lam, expected):
    # Limiting key for within-label comparisons, not a finite depth experiment.
    vals = {i: 4*eta[i]**2 + 2*(lam*lim_energy-4)*eta[i] for i in pool}
    assert len(set(vals.values())) == N
    H = sorted(pool, key=lambda i: (-sign[i], sign[i]*eta[i]))
    F = sorted(pool, key=lambda i: (-sign[i], sign[i]*vals[i]))
    pos = {i: j for j, i in enumerate(F)}
    count = sum(pos[i] > pos[j] for u, i in enumerate(H) for j in H[u+1:])
    ans = len(set(H[:K]) & set(F[:K])), 1-Q(2*count, comb(N, 2))
    assert ans == expected
    print(f"eventual order, lambda {lam}, overlap {ans[0]}/{K}, tau {ans[1]}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for degree in [0, 1, 4, 8]:
        direct(degree)
    print(f"limiting coefficient for disjoint selections {lim_energy/(K*lim_signal)}")
    limit_order(Q(2, 5), (0, Q(1, 63)))
    limit_order(Q(47, 100), (1, Q(73, 126)))
    limit_order(Q(1, 2), (K, 1))

"""Exact moments of an induced edge count through order four."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def counts(m, w, s, a, b, f, l, t, h, c, w2):
    """Multiplicities indexed by edge count, then by vertex count."""
    p = b - 3*t
    z = (m - 2)*w - 3*t - 3*s - 2*p
    fork = f - 2*h
    path = l - 4*c - 2*h - 3*t
    ep = (m-3)*p - 4*c - 2*h - 2*fork - 2*path
    es = (m-3)*s - 4*a - h - fork
    ew = w2 - 3*s - 3*t - p - 3*a - fork - path - 2*c - 2*h
    et = (m-3)*t - h
    h4 = c+h
    h5 = fork+path+a+et
    h6 = ep+es+ew
    h7 = (w*(m-2)*(m-3)//2 - 4*c - 5*h - 6*a - 4*fork - 3*path
          - 3*et - 2*ep - 3*es - 2*ew)
    return (
        {0: 1},
        {2: m},
        {3: w, 4: comb(m, 2)-w},
        {3: t, 4: s+p, 5: z, 6: comb(m, 3)-t-s-p-z},
        {4: h4, 5: h5, 6: h6, 7: h7, 8: comb(m, 4)-h4-h5-h6-h7},
    )


def functional(poly, n, k, m):
    """Expectation coefficients on 1,W,S,A,B,F,L,T,H,C,choose(W,2)."""
    d = [poly(i) for i in range(5)]
    delta = []
    while d:
        delta.append(d[0])
        d = [j-i for i, j in zip(d, d[1:])]

    def model(index):
        v = [int(i == index) for i in range(1, 11)]
        return sum(delta[i] * val * Q(comb(k, t), comb(n, t))
                   for i, cols in enumerate(counts(m, *v))
                   for t, val in cols.items())

    base = model(0)
    return [base] + [model(i)-base for i in range(1, 11)]


def minorant(r, t, s):
    def f(x):
        return (x-r)*(x-r-1)*(x-t)

    slope = Q(1, f(s+1)) - Q(1, f(s))
    return lambda x: f(x)*(Q(1, f(s)) + (x-s)*slope)


def stats(n, edges):
    ng = [set() for _ in range(n)]
    for i, j in edges:
        ng[i].add(j)
        ng[j].add(i)
    d = list(map(len, ng))
    w, s, a = [sum(comb(i, k) for i in d) for k in (2, 3, 4)]
    b = sum((d[i]-1)*(d[j]-1) for i, j in edges)
    f = sum(comb(d[i]-1, 2)*(d[j]-1)+comb(d[j]-1, 2)*(d[i]-1)
            for i, j in edges)
    l = sum((d[i]-1)*(d[j]-1) for k in range(n)
            for i, j in combinations(ng[k], 2))
    t = sum(len(ng[i] & ng[j]) for i, j in edges)//3
    h = sum(len(ng[i] & ng[j])*(d[i]+d[j]-4) for i, j in edges)//2
    c = sum(comb(len(ng[i] & ng[j]), 2) for i, j in combinations(range(n), 2))//2
    return w, s, a, b, f, l, t, h, c, comb(w, 2)


def brute_check():
    all_edges = list(combinations(range(8), 2))
    cases = 0
    for m in range(5):
        for edges in combinations(all_edges, m):
            table = counts(m, *stats(8, edges))
            for r in range(1, 5):
                actual = Counter(len(set().union(*x)) for x in combinations(edges, r))
                assert all(actual[i] == u for i, u in table[r].items())
            cases += 1
    poly = minorant(21, 25, 30)
    mixed = 0
    for edges in (all_edges, all_edges[::2], all_edges[1::3], all_edges[::5]):
        coeffs = functional(poly, 8, 5, len(edges))
        predicted = sum(x*y for x, y in zip(coeffs, (1, *stats(8, edges))))
        actual = sum(poly(sum(i in sample and j in sample for i, j in edges))
                     for sample in combinations(range(8), 5))/comb(8, 5)
        assert predicted == actual
        mixed += 1
    print("graphs of up to four edges on eight vertices", cases, "additional graphs", mixed)

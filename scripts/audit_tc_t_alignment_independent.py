#!/usr/bin/env python3
"""Independent finite checks for the T2 affine-row and moment claims. Standard library only."""
import itertools
import json
import math
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache


def paired_rows(sign, q=F(2), upper=F(4)):
    # Endpoint pins occur first in both groups so even the first extremizer is common.
    asymmetric, flat = (F(1), q*q), (q, q)
    high, low = (asymmetric, flat) if sign else (flat, asymmetric)
    return [(m, group) for group, pair in ((1, high), (-1, low))
            for m in (F(1), upper, *pair)]


def formal_row(level, group, index, h, v, n):
    # Two rational coefficient vectors multiply log(2) and log(3), respectively.
    # The final coefficient is the affine bias. One table is reused at every query.
    midpoint = F(1, 2) if index >= 0 else F(group == 1)
    w2 = -F(level) / (v - h)
    w3 = midpoint / (v - h)
    c3 = [F(0)] * n
    if index >= 0:
        c3[index] = F(group, 2)
    return [(w2, *([F(0)]*n), level-h*w2), (w3, *c3, -h*w3)]


def dot(xs, ys):
    return sum(x*y for x, y in zip(xs, ys, strict=True))


def signs(word, n):
    return tuple(1 if (word >> j) & 1 else -1 for j in range(n))


def full_affine_test():
    n = 4
    C = 8*(n+2)
    counts = Counter()
    for H in (1, C):
        h = math.isqrt((H-1)//2)
        v = F(H-1, h) if h else F(1)
        candidate = (h, *([0]*n), 1)
        for word in range(1 << n):
            xs = signs(word, n)
            rows = []
            for i, ori in enumerate((1, -1, *xs)):
                for a, group in paired_rows(ori == 1):
                    level = {1: 0, 2: 1, 4: 2}[a]
                    rows.append((formal_row(level, group, i-2, h, v, n), level, group, i))
            for query in range(1 << n):
                ws = signs(query, n)
                validation = (v, *ws, 1)
                assert dot(candidate, validation) == H
                A, B = [], []
                for basis, level, eta, i in rows:
                    za = tuple(dot(vec, candidate) for vec in basis)
                    zb = tuple(dot(vec, validation) for vec in basis)
                    assert za == (level, 0)
                    selector = 1 if i < 2 else ws[i-2]
                    assert zb == (0, int(eta == selector))
                    A.append(2**int(za[0]))
                    B.append(3**int(zb[1]))
                # y_v=0 hits an A=1 pin, y=5 hits a B=1 pin in the first anchor.
                ZA, ZB = sum(A), sum(B)
                score_num = 0
                for j, (a, b) in enumerate(zip(A, B, strict=True)):
                    gc = [q*(a-ZA*int(j == 5)) for q in candidate]
                    gv = [q*(b-ZB*int(j == 0)) for q in validation]
                    score_num += dot(gc, gv)
                s = F(score_num, ZA*ZB)
                assert s == F(H, C) * (F(3, 38) + F(dot(xs, ws), 38*(n+2)))
                counts[H] += 1
    # Aggregate uncentered 2×2 Gram in normalized (log A, log B) units.
    def summary(block):
        coords = [(dict([(1,0),(2,1),(4,2)])[a], int(g==1)) for a,g in block]
        scatter = tuple(sum(r[i]*r[j] for r in coords) for i,j in ((0,0),(0,1),(1,1)))
        weighted_second = sum((3 if z else 1)*level*level for level,z in coords)
        names = tuple(level*level+z*z for level,z in coords)
        hull = set((lev, eta) for lev, eta in coords if lev in (0, 2))
        return scatter, weighted_second, names, hull
    left, right = summary(paired_rows(True)), summary(paired_rows(False))
    assert left[0] == right[0] == (14,4,4) and left[3] == right[3]
    assert (left[1],right[1]) == (30,26) and left[2] != right[2]
    return {"formal_dense_pairs_per_H":dict(counts),
            "aggregate_gram_upper_triangle":left[0], "weighted_second_moments":[left[1],right[1]]}


def promise_tree(n, k):
    lo = sum(1 << w for w in range(1 << n) if w.bit_count() == k)
    hi = sum(1 << w for w in range(1 << n) if w.bit_count() == n-k)
    columns = [sum(1 << w for w in range(1 << n) if (w >> j) & 1) for j in range(n)]
    @lru_cache(None)
    def depth(live):
        if not live & lo or not live & hi:
            return 0
        branches = [(live & c, live & ~c) for c in columns]
        return 1 + min(max(depth(a),depth(b)) for a,b in branches if a and b)
    out = depth(lo | hi)
    assert out == 2*k+1
    return out


def zero_cutoff_and_trees():
    q = F(5,3)
    n = 4
    S = n+2
    cuts = {}
    for upper in (F(31,9),F(59,18)):
        blocks = {d: paired_rows(d,q,upper) for d in (False,True)}
        sums = [sum(a for a,g in blocks[v]) for v in (False,True)]
        dots = [[sum(a*(3 if group==w else 1) for a,group in blocks[ori])
                 for w in (-1,1)] for ori in (False,True)]
        assert sums[0] == sums[1]
        total = sums[0]
        K = F(4,9)
        assert dots[1][1] == 2*total+K and dots[1][0] == 2*total-K
        assert dots[1] == dots[0][::-1]
        for x in range(1 << n):
            for w in range(1 << n):
                xs, ws = signs(x,n), signs(w,n)
                mix = sum(dots[int(i==1)][int(j==1)]
                          for i,j in zip((1,-1,*xs),(1,1,*ws),strict=True))
                s = 8*S*(mix/(total*S*16*S)-1/(total*S)-F(1,16*S))
                if upper == F(31,9):
                    target = F(dot(xs,ws),72*S)
                    if abs(dot(xs,ws)) == n//2:
                        assert abs(s) >= F(1,216)
                else:
                    target = F(2,141)*(F(dot(xs,ws),S)-F(3,4))
                assert target == s
        cuts[str(upper)] = str(total)
    depths = {str(n):[promise_tree(n,k) for k in range((n+1)//2)]
              for n in (3,4,5,6,7,8)}
    return {"total_masses_at_two_upper_pins":cuts, "dense_checks":2*16*16,
            "optimal_tree_depth_by_minority_count":depths}


def abstract_advice():
    # Check the polynomial dimension bound for every advice cell in four dimensions,
    # including its local short-certificate variant used for randomized preprocessing.
    n = 4
    words = 1 << n
    subsets = sorted(range(words), key=int.bit_count)
    slices = [[sum(1 << z for z in range(words) if not ((z^x)&mask)) for mask in subsets]
              for x in range(words)]
    counts = [[0]*(1<<words) for _ in range(n+1)]
    bounds = [sum(math.comb(n,j) for j in range(k+1)) for k in range(n+1)]
    for cell in range(1,1 << words):
        exact = [0]*(n+1)
        rem = cell
        while rem:
            bit = rem & -rem
            x = bit.bit_length()-1
            rem ^= bit
            k = next(m.bit_count() for m,sl in zip(subsets,slices[x],strict=True)
                     if sl & cell == bit)
            exact[k] += 1
        total = 0
        for k,v in enumerate(exact):
            total += v
            counts[k][cell] = total
            assert total <= bounds[k]
    full = (1<<words)-1
    return {"distinct_cells":full+1, "V":bounds,
            "largest_one_cell_short_set":[max(v) for v in counts],
            "largest_two_cell_short_set":[max(v[d]+v[full^d] for d in range(full+1))
                                          for v in counts]}


def greedy_code():
    n = 16
    close = [w for w in range(1 << n) if w.bit_count() < 4]
    covered = bytearray(1 << n)
    code = []
    for x in range(1 << n):
        if not covered[x]:
            code.append(x)
            for offset in close:
                covered[x^offset] = 1
    assert all(covered) and len(code)*len(close) >= (1 << n)
    basis = {}
    for x in code:
        while x:
            p = x.bit_length()-1
            if p not in basis:
                basis[p] = x
                break
            x ^= basis[p]
    assert len(code) == 2**len(basis)
    weights = Counter((x^z).bit_count() for x in code for z in code)
    assert min(k for k in weights if k) == 4
    slacks, zero_slacks = [], []
    for d in weights:
        corr = F(n-2*d,n+2)
        s = F(3,38)+corr/38
        assert (s>F(15,152)) == (d==0)
        slacks.append(abs(s-F(15,152)))
        z = F(2,141)*(corr-F(3,4))
        assert (z>0) == (d==0)
        zero_slacks.append(abs(z))
    assert min(slacks) >= F(1,304) and min(zero_slacks) >= F(1,564)
    return {"size":len(code), "rank":len(basis), "pairs":len(code)**2,
            "distance_spectrum_ordered_pairs":dict(sorted(weights.items())),
            "radius_three_ball":len(close), "min_raw_margin":str(min(slacks)),
            "min_zero_cutoff_variant_margin":str(min(zero_slacks))}


def warm_cases():
    # Work exclusively with integer score numerators over ZA*ZB to keep this exhaustive.
    n=4
    cases=0
    ties=Counter()
    for a in itertools.product((1,3,5),repeat=n):
        za = sum(a)
        span = max(a)-min(a)
        for b in itertools.product((1,2,4),repeat=n):
            zb = sum(b)
            for yv in range(n):
                u = [v-zb*int(j==yv) for j,v in enumerate(b)]
                overlap = dot(a,u)
                negative_open = [yv]
                ordered = sorted((j for j in range(n) if j!=yv),key=b.__getitem__,reverse=True)
                for k in range(n):
                    opened = negative_open+ordered[:k]
                    tail = ordered[k:]
                    remaining = sum(a[j] for j in tail)
                    cap = max((u[j] for j in tail),default=0)
                    fixed = sum(a[j]*u[j] for j in opened)
                    for y in range(n):
                        for H in (-3,0,2):
                            exact = H*(overlap-za*u[y])
                            base = H*(fixed-za*u[y])
                            lo,hi = sorted((base,base+H*remaining*cap))
                            assert lo<=exact<=hi and (hi-lo)*(k+1)<=abs(H)*za*zb
                            assert abs(exact+H*za*u[y])<=abs(H)*span*zb
                            assert span*n*min(a)<=za*(max(a)-min(a))
                            for tau in (lo,hi,exact-1,exact,exact+1):
                                if lo>tau:
                                    assert exact>tau
                                elif hi<=tau:
                                    assert exact<=tau
                            if exact==hi:
                                ties["certified_reject_at_true_tie"]+=1
                            else:
                                ties["unresolved_at_true_tie"]+=1
                            cases+=1
    return {"intervals":cases, "at_true_cutoff_ties":dict(ties)}


def exact_algebraic_temperature_rows():
    five = [F(i,3) for i in range(3,8)]
    s0 = sum(five)
    p2,p3 = [sum(v**k for v in five) for k in (2,3)]
    e5 = math.prod(five)
    e4 = e5*sum(1/t for t in five)
    s = s0 + F(1,10000)
    e2 = (s*s-p2)/2
    e3 = (p3-s*p2+s*e2)/3
    def val(x):
        return ((((x-s)*x+e2)*x-e3)*x+e4)*x-e5
    endpoints = [F(v,6) for v in (6,7,9,11,13,15)]
    values = [val(x) for x in endpoints]
    signs_at_bounds = [(y>0)-(y<0) for y in values]
    assert signs_at_bounds == [-1,1,-1,1,-1,1]
    # A degree-five monic polynomial has precisely one distinct real root in each
    # of the five disjoint intervals by these exact signs. Vieta now evaluates all
    # four retained nonconstant sums and the missed one without approximating a root.
    assert s*s-2*e2 == p2
    assert s*p2-s*e2+3*e3 == p3
    assert e4/e5==sum(1/t for t in five)
    pins = 2*(1+F(5,2))
    A = s0+s+pins
    K = s-s0
    width = 14
    cutoff = F(1,2)-width/A
    gamma = K/(6*A)
    assert (A,K,cutoff,gamma)==(F(710003,30000),F(1,10000),F(-129997,1420006),F(1,1420006))
    return {"isolating_endpoints":[str(x) for x in endpoints], "polynomial_signs":signs_at_bounds,
            "e2":str(e2), "e3":str(e3), "e4":str(e4), "e5":str(e5), "p2":str(p2), "p3":str(p3),
            "rows":width, "mass":str(A), "contrast":str(K), "cutoff":str(cutoff),"gamma":str(gamma)}


def relative_empirical():
    # An extremal dual solved analytically with V=span(1,z).
    m = 1-1/(math.e-1)
    ratio = (math.e-1)/math.exp(m)
    E = (ratio-1)/(ratio+1)
    scale = 2/(1+ratio)
    def rel(z):
        return 1-scale*(1+(math.e-1)*z)*math.exp(-z)
    for z, target in ((0,E),(m,-E),(1,E)):
        assert abs(rel(z)-target)<1e-14
    measured = {}
    for N in (10,100,1000,10000):
        avg = F(round(N*m),N)
        # μ has integer (1-avg)N and avg*N endpoint counts, ν all N copies at avg.
        assert avg*N==int(avg*N)
        top = 1+(math.e-1)*float(avg)
        bot = math.exp(float(avg))
        measured[N] = (top-bot)/(top+bot)
        assert 0<measured[N]<=E+1e-14
    # An independent two-variable exact reserve correction for V=span(1,z,z²).
    # Atoms 0,1/4,1/2,3/4 have signed counts (-1,3,-3,1).
    mu=[(F(1,4),3),(F(3,4),1)]
    nu=[(F(0),1),(F(1,2),3)]
    for k in (0,1,2): assert sum(p*x**k for x,p in mu)==sum(p*x**k for x,p in nu)
    old=[F(1,3),F(2,3)]
    eps=F(2,5)
    reserve_results={}
    for N in (55,1005,100005):
        count=int(eps*N/2)
        M=N-2*count
        m0=M*3//4
        n0=M//4
        left=[(mu[0][0],m0),(mu[1][0],M-m0)]
        right=[(nu[0][0],n0),(nu[1][0],M-n0)]
        def gap(k):
            return (sum(ct*x**k for x,ct in right)-sum(ct*x**k for x,ct in left))/count
        S=sum(old)+gap(1)
        T=sum(x*x for x in old)+gap(2)
        product=(S*S-T)/2
        discriminant=2*T-S*S
        # Both roots of x²−Sx+product lie in (0,1). The first two power sums
        # are exactly S,T, hence moving all count reserved copies matches moments.
        assert discriminant>0 and 0<S<2 and product>0 and 1-S+product>0
        def residual(k,new_power):
            return count*(new_power-sum(x**k for x in old)-gap(k))
        assert residual(1,S)==residual(2,S*S-2*product)==0
        roots=[(float(S)+sgn*math.sqrt(float(discriminant)))/2 for sgn in (-1,1)]
        assert 0<roots[0]<roots[1]<1
        motion=max(abs(y-float(x)) for x,y in zip(old,roots,strict=True))
        reserve_results[N]={"sum":str(S),"sum_of_squares":str(T),"max_motion":motion}
    return {"affine_E":E, "extremal_common_mean":m, "equal_count_ratios":measured,
            "two_moment_exact_reserve_corrections":reserve_results}


def main():
    result = {
        "affine":full_affine_test(),
        "zero_cutoff_and_decision_trees":zero_cutoff_and_trees(),
        "all_abstract_advice_cells":abstract_advice(),
        "actual_greedy_length_16_code":greedy_code(),
        "warm_margin":warm_cases(),
        "four_matched_function_algebraic_fixture":exact_algebraic_temperature_rows(),
        "relative_dual_and_equal_empirical_counts":relative_empirical(),
    }
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()

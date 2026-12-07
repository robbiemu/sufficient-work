"""Finite exact checks of ordinary proxy certificates and the beacon bound."""
from fractions import Fraction as F
from heapq import heappush, heappop
from itertools import product
from collections import Counter, defaultdict

def exhaustive():
    # Two dyadic roots, one of height two, the other of height one, tied
    # maxima across headers and leaves. Model sum/max fields independently
    # of exact weights held behind the leaves.
    n, roots, B, kappa = 6, [(0, 4), (4, 6)], 1, 2
    pairs = ((1, 1), (1, 2), (2, 2), (2, 4))
    number, ties, at_zero, at_bound = 0, 0, 0, 0
    for rows in product(pairs, repeat=n):
        w, u = zip(*rows)
        fields = {(j, j+1): (u[j], u[j]) for j in range(n)}
        for length in (2, 4):
            for lo in range(0, n - length + 1, length):
                hi, mid = lo+length, lo+length//2
                l, r = fields[lo, mid], fields[mid, hi]
                fields[lo, hi] = (max(l[0], r[0]), l[1]+r[1])
        for window, eta, B in product((1, 6, 50), (F(1,5), F(1,2), F(4,5)), (1, 2)):
            U, A = sum(fields[rt][1] for rt in roots), window
            heap, parents, leaves, starts = [], [], [], []
            def push(lo, hi):
                heappush(heap, (-fields[lo, hi][0], hi-lo, lo, hi))
            for rt in roots:
                push(*rt)
            while U * (1 - eta) > eta*A:
                if sum(e[0] == heap[0][0] for e in heap) > 1:
                    ties += 1
                _, width, lo, hi = heappop(heap)
                if width > B:
                    parents.append((lo, hi))
                    starts.append((lo, hi))
                    mid = (lo+hi)//2
                    push(lo, mid)
                    push(mid, hi)
                else:
                    # Every expanded node since the last open contains it.
                    assert all(left <= lo and hi <= right for left, right in starts)
                    starts.clear()
                    leaves.append((lo, hi))
                    U -= fields[lo, hi][1]
                    A += sum(w[lo:hi])
            assert not starts
            D = sum(w) + window
            k = 0
            remaining = sum(w)
            for wi in sorted(w, reverse=True):
                if remaining <= eta * D / kappa:
                    break
                remaining -= wi
                k += 1
            assert len(leaves) <= k
            assert D-A <= eta*D
            assert all(value <= k for value in Counter(hi-lo for lo, hi in parents).values())
            number += 1
            at_zero += k == 0
            at_bound += k == len(leaves) and k != 0
    assert ties and at_zero and at_bound
    print("dyadic proxy configurations", number, "maximum ties encountered", ties,
          "k=0", at_zero, "positive leaf-count equalities", at_bound)

def boundaries():
    n_checks = 0
    for n, kappa, eta in product(range(1, 42), (F(21,20), F(3,2), F(3)),
                                 (F(1,40), F(1,5), F(1,2))):
        gamma = eta / (1-eta)
        good = []
        for r in range(n+1):
            a, b = 1+r*gamma/n, (n-r)*kappa*gamma/n
            if b/(a+b) <= eta:
                good.append(r)
        raw = n*(kappa-1)/(kappa+gamma)
        assert min(good) == -(-raw.numerator//raw.denominator)
        n_checks += 1
    eta = F(1,401)
    assert eta/(1-eta) == F(1,400)
    # Equality witness for the vector bound, using one-dimensional values.
    p = (1-eta, eta)
    v = (-eta/(1-eta), F(1))
    err = sum(pi*vi for pi,vi in zip(p,v)) - v[0]
    rms2 = sum(pi*vi*vi for pi,vi in zip(p,v))
    assert err*err / rms2 == F(1,400)
    print("interval-completion configurations", n_checks,
          "RMS factor squared at eta=1/401", err*err/rms2)

def beacons(max_n=8192):
    # Use monotone endpoint bounds for the entire continuous query intervals;
    # keep actual dense sums for endpoint checks, sign and scalar separately.
    totals, beacons, largest = defaultdict(F), defaultdict(list), defaultdict(F)
    calls = 0
    for i in range(1, max_n+1):
        e = i.bit_length()-1
        marker = 0
        if e and i == 1 << e:
            marker = 4*(e+1)
        if e and i == (1 << e) + 1:
            marker = -4*(e+1)
        for x in (F(3,4),F(-3,4), F(1), F(-1)):
            exp = marker*x
            assert exp.denominator == 1
            weight = F(2)**exp.numerator
            totals[x] += weight
            if exp > 0:
                beacons[x].append(weight)
            if i < 128:
                continue
            calls += 1
            lead = beacons[x][-1]
            assert lead >= 2**(3*e)
            missed = totals[x] - sum(beacons[x][-4:])
            fraction = missed/totals[x]
            largest[x] = max(largest[x], fraction)
            assert fraction <= F(i, 2**(3*e)) + F(1,3584) <= F(23,57344)
    print("signed endpoint prefix cases", calls, "largest fraction <=",
          max(largest.values()), "continuum bound", F(23,57344))
    assert F(23,57344) < F(1,1604)

if __name__ == "__main__":
    exhaustive()
    boundaries()
    beacons()

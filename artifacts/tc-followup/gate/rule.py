"""Prospective decisions using visible data, a length contract and paid replies.

No reference order, reference losses or unpurchased hidden dots enter.
Key endpoints in units 2^-96 for Grams in units 2^-192.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, isqrt
from angles import roof, free_test, refine

IDS = tuple(range(64))
K = 16
LIMIT = 256
TARGETS = ('hits', 'exact', 'rank', 'decode', 'free', 'known', 'union', 'tight', 'both')


def top(values):
    return sorted(IDS, key=values.__getitem__, reverse=True)


def ceil_ratio(a, d):
    """Ceiling of a/sqrt(d), including for negative numerators."""
    floor = isqrt(a*a//d)
    return -floor if a <= 0 else floor + int(floor*floor*d < a*a)


def maximum(a, d, vv, mode, rr):
    if mode == 'free' or mode == 'cap' and a > 0 and a*a >= vv*d:
        return roof((vv*d+max(a, 0)**2+d-1)//d)
    assert mode in ('cap', 'fixed')
    return ceil_ratio(a+roof(vv*rr), d+rr)


def rankkey(k, i):
    return 64*k+63-i


def orders(lo, hi, S):
    si = sorted((lo[i] for i in S), reverse=True)
    so = sorted((hi[i] for i in IDS if i not in S), reverse=True)
    return si[11] > so[4], si[15] > so[0]


def decoded(lo, hi):
    a = top(lo)
    return frozenset(a[:K]) if lo[a[K-1]] > max(hi[j] for j in a[K:]) else None


def family(lo, hi):
    """Disjoint descriptions by the unique smallest selected upper key."""
    above = []
    blocks = []
    count = 0
    for i in top(hi):
        if len(above) >= K-1:
            req = [j for j in above if lo[j] > hi[i]]
            if len(req) >= K:
                break
            opt = [j for j in above if lo[j] < hi[i]]
            k = K-1-len(req)
            count += comb(len(opt), k)
            if count > LIMIT:
                return None
            blocks.append((frozenset(req+[i]), opt, k))
        above.append(i)
    assert count
    return (req.union(c) for req, opt, k in blocks for c in combinations(opt, k))


class Pilot:
    def __init__(self, gram, visible, vv, mode, radii=None):
        assert mode in ('free', 'fixed', 'cap') and vv >= 0
        assert (radii is not None) == (mode == 'fixed')
        self.mode, self.gram = mode, gram
        self.lo, self.hi = [], []
        self.rr = []
        keys = []
        for i, (a, d) in enumerate(visible):
            assert gram[i][i] == d > 0
            r = d if mode == 'cap' else None if mode == 'free' else radii[i]
            self.rr.append(r)
            self.hi.append(rankkey(maximum(a, d, vv, mode, r), i))
            self.lo.append(rankkey(-maximum(-a, d, vv, mode, r), i))
            keys.append((Fraction(a*abs(a), d), -i))
        self.order = top(keys)
        self.S = frozenset(self.order[:K])
        self.path = sorted(top(self.hi), key=lambda i: i not in self.S)
        self.direct = top(self.hi)
        self.done = []
        self.h = [[None]*64 for _ in IDS]
        self.gx = [4*sum(row[j] for j in self.S)-sum(row) for row in gram]
        self.xx = 4*sum(self.gx[j] for j in self.S)-sum(self.gx)

    def buy(self, i, reply):
        a, r, cross = reply(i, tuple(self.done))
        d = self.gram[i][i]+r
        assert i not in self.done and r >= 0 and len(cross) == len(self.done)
        assert (self.mode == 'free' or (self.mode == 'cap' and r <= self.rr[i])
                or r == self.rr[i])
        self.h[i][i] = r
        for j, z in zip(self.done, cross):
            self.h[i][j] = self.h[j][i] = z
        l, u = rankkey(-ceil_ratio(-a, d), i), rankkey(ceil_ratio(a, d), i)
        assert self.lo[i] <= l <= u <= self.hi[i]
        self.lo[i], self.hi[i] = l, u
        self.done.append(i)

    def dots(self, F):
        # Delta = 4(sum over F minus sum over S). Only switched IDs.
        delta = [(i, 4 if i in F else -4) for i in sorted(F ^ self.S)]
        def norms(mat, entries):
            return sum(a*b*mat[i][j] for i, a in entries for j, b in entries)
        xd = sum(c*self.gx[i] for i, c in delta)
        dd = norms(self.gram, delta)
        xd_p = [(i, c) for i, c in delta if self.h[i][i] is not None]
        hd = norms(self.h, xd_p)
        return (self.xx, self.xx+2*xd+dd, self.xx+xd), xd_p, hd

    def angle(self, F):
        """2 for free common sum, 1 for bounded refinement, 0 unresolved."""
        if self.xx <= 0:
            return 0
        if F == self.S:
            return 2
        vis, paid_changes, hd = self.dots(F)
        if vis[1] <= 0:
            return 0
        missing = [i for i in IDS if self.h[i][i] is None]
        changes = F ^ self.S
        if self.mode == 'free' and any(i in changes for i in missing):
            return 0
        W = sum(roof(self.rr[i]) for i in missing if i in changes)
        if free_test(*vis, hd, W):
            return 2
        if self.mode == 'free' or not self.done:
            return 0
        assert all(i not in self.S for i in missing)
        common = [self.rr[i] for i in missing if i not in F]
        R = sum(map(roof, common))
        L = 0
        if self.mode == 'fixed' and common:
            r = max(common)
            L = max(0, isqrt(r)+roof(r)-R)
        cx = [(i, 3 if i in self.S else -1) for i in self.done]
        gx = {i:sum(c*self.h[i][j] for j, c in cx) for i in self.done}
        hx = sum(c*gx[i] for i,c in cx)
        hxd = sum(c*gx[i] for i,c in paid_changes)
        hid = hx, hx+2*hxd+hd, hx+hxd
        return int(refine(vis, hid, L, R, W))

    def baseline(self, reply):
        """Global upper order, using all intervals or just a paid threshold."""
        first = hard = None
        for j in range(64):
            F = decoded(self.lo, self.hi)
            if F:
                if first is None:
                    first = j, sorted(F)
                if F.issubset(self.done):
                    hard = j, sorted(F)
                    break
            self.buy(self.direct[j], reply)
        return first, hard

    def run(self, reply):
        first = dict.fromkeys(TARGETS)
        work = dict(overflows=0, sets=0, evaluations=0, refined=0)
        reference = None
        witness = None
        for j in range(64):
            if j == 0 or j >= K:
                assert len(self.done) == j
                def accept(target):
                    if first[target] is None:
                        first[target] = j
                hits, exact = orders(self.lo, self.hi, self.S)
                if hits:
                    accept('hits')
                if exact:
                    accept('exact')
                if first['rank'] is None:
                    r = self.order
                    if sum(self.lo[i] < self.hi[b] for k, i in enumerate(r)
                           for b in r[k+1:]) <= 504:
                        accept('rank')
                F = decoded(self.lo, self.hi)
                if F:
                    if reference is not None:
                        assert reference == sorted(F)
                    reference = sorted(F)
                    accept('decode')
                    if first['free'] is None:
                        outcome = self.angle(F)
                        if outcome == 2:
                            accept('free')
                            accept('union')
                        if outcome:
                            if first['tight'] is None:
                                witness = [1, outcome]
                            accept('known')
                            accept('tight')
                elif first['union'] is None:
                    candidates = family(self.lo, self.hi)
                    if candidates is None:
                        work['overflows'] += 1
                    else:
                        sets = list(candidates)
                        work['sets'] += len(sets)
                        result = 2
                        for f in sets:
                            val = self.angle(f)
                            work['evaluations'] += 1
                            work['refined'] += (val == 1)
                            result = min(result, val)
                            if not result:
                                break
                        if result == 2:
                            accept('union')
                        if result:
                            if first['tight'] is None:
                                witness = [len(sets), result]
                            accept('tight')
                if first['tight'] is not None and first['rank'] is not None:
                    accept('both')
            self.buy(self.path[j], reply)
        return dict(when=first, decoded=reference, witness=witness, work=work,
                    path=self.path, direct_path=self.direct)

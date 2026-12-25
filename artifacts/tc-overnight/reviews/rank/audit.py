"""Independent rank checks. Run from the project root with Python 3.11 -B."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import json

assert __debug__
base = Path('artifacts/tc-overnight')
raw = (base/'plans/draws.json').read_bytes()
plan = (base/'plans/training.md').read_bytes()
assert sha256(raw).hexdigest() == 'b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec'
data = json.loads(raw)
assert data['training_plan_sha256'] == sha256(plan).hexdigest() == '66760f7dbe583ff5d617dafe7b4fbc84babead10a38f1576502e76cb9a973d6c'
groups = ('development', 'audit', 'final')
assert [len(data[g]) for g in groups] == [5, 26, 26]
subjects = sum((data[g] for g in groups), [])
assert set(subjects) == set(data['pilots']) and len(set(subjects)) == 57
assert set(data['development']) == set('abstract_algebra anatomy business_ethics machine_learning world_religions'.split())


def positions(order):
    return {v:i for i,v in enumerate(order)}


def inversions(order):
    return sum(a > b for a,b in combinations(order, 2))


for group in groups:
    touched = []
    repeats = 0
    for subject in data[group]:
        draw = data['pilots'][subject]
        order = draw['order']
        pairs = [tuple(p) for p in draw['pairs']]
        assert sorted(order) == list(range(64))
        assert len(pairs) == 16 and all(0 <= a < b < 64 for a,b in pairs)
        seen = sorted(set(sum(pairs, ())))
        repeats += len(pairs) - len(set(pairs))
        touched.append(len(seen))

        # If one can choose the full order after inspecting the draw, both
        # rank procedures can issue wrong assurances with certainty.
        a = [i for i in order if i<16][:10]
        b = [i for i in order if i>=16][:22]
        lost = [i for i in range(16) if i not in a][:5]
        gained = [i for i in range(16,64) if i not in b][:5]
        bad = [i for i in range(16) if i not in lost] + gained + lost + [i for i in range(16,64) if i not in gained]
        assert sum(i<16 for i in bad[:16]) == 11
        key = positions(bad)
        assert all(key[i]<key[j] for i in a for j in b)
        other = [i for i in range(63,-1,-1) if i not in seen]
        bad = max((seen+other, other+seen), key=inversions)
        key = positions(bad)
        assert inversions(bad) >= 1008 and all(key[i]<key[j] for i,j in pairs)
    print(group, len(touched), 'panels, pair probes total/min/max', sum(touched), min(touched), max(touched), 'repeated pairs', repeats)


# One independent uniform permutation induces independent uniform relative
# orders in disjoint fixed strata. Use nonconsecutive stratum labels.
counts = Counter()
for order in permutations(range(7)):
    row = tuple(i for i in order if i%2)
    col = tuple(i for i in order if not i%2)
    counts[row, col] += 1
assert len(counts) == 6*24 and set(counts.values()) == {comb(7,3)}

# h=5 low tail computed by directly counting the cases X=0, Y=0 and X=Y=1.
inside = comb(16,10)
outside = comb(48,22)
a0, a1, a2 = comb(11,10), 5*comb(11,9), 10*comb(11,8)
b0, b1, b2 = comb(43,22), 5*comb(43,21), 10*comb(43,20)
pass_count = a0*outside + (inside-a0)*b0 + a1*b1
p = Q(pass_count, inside*outside)
p2 = p + Q(a1*b2 + a2*b1, inside*outside)
assert p == Q(1189,25662) < Q(1,20) < p2 == Q(231263,2360904)
assert 1-(1-p)**2 > Q(9,100)
print('rank 1-pass risk', p, '2-inversion threshold', p2, 'two independent tries', float(1-(1-p)**2))
# Include smallest stratum sizes and counts 0 and equal to stratum size.
def pilot_area(subset, is_in):
    outsiders = [v for v in subset if v not in is_in]
    insiders = [v for v in subset if v in is_in]
    return max([0] + [sum(u<=v for u in outsiders)*sum(u>v for u in insiders) for v in outsiders])


def enumerate_areas(n):
    many = 0
    for k in range(1,n):
        hist = {}
        for a in combinations(range(n), k):
            h = sum(v>=k for v in a)
            b = [v for v in range(n) if v not in a]
            for size in range(n+1):
                for sub in combinations(range(n),size):
                    s = sum(i in a for i in sub)
                    t = size-s
                    area = pilot_area(sub, a)
                    lower = sum(i in a and i>=k for i in sub)*sum(i in b and i<k for i in sub)
                    assert area >= lower
                    if a == (*range(k-h),*range(k,k+h)):
                        assert area == lower
                    direct = sum(i in b and j in a for i,j in combinations(sub, 2))
                    assert (area<=1) == (direct<=1)
                    many += 1
    return many


print('all small strata and sample sizes, n=7', enumerate_areas(7))
# Bank null calculated by positioning six failed tasks, independent of how
# many other endpoints are wrong on those tasks.
bank = Q(comb(26,6),comb(52,6))
assert bank == Q(253,22372) and 4*bank < Q(1,20)
assert Q(comb(26,5),comb(52,5)) > Q(1,80)
kendall = Q(2016-505,2016)**16
assert kendall < Q(3,4)**16
print('four-endpoint union bound', 4*bank, float(4*bank), '16-pair risk', float(kendall))
print('exact-order worst agreement-only risk', 1-Q(comb(22,2),comb(48,2)))

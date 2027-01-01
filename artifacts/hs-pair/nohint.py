"""Finite mechanism checks for the two no-hint notes. Not an asymptotic replay."""
from collections import defaultdict
from itertools import combinations, product
from random import Random

def w(i, j):
    return (-1)**((i & j).bit_count() % 2)

def normalized(s):
    return tuple(x*s[0] for x in s)

def orthogonal(rows):
    assert all(sum(x*y for x, y in zip(a, b)) == 0
               for a, b in combinations(rows, 2))

D = [[w(i, j)*(-1)**(i < 4 and j % 4 == 0) for j in range(16)]
     for i in range(16)]
orthogonal(D)
assert {a*b*c for a,b,c in zip(D[4],D[8],D[12])} == {1}
assert all(len(set(row)) == 2 for row in D)

# Two true restrictions must use separate orientations.
for t in (4, 16):
    rows = [(0,i) for i in range(t-1)] + [(1,0)]
    cols = list(product(range(t), repeat=2))
    def entry(i,c):
        y,a = rows[i]
        b,j = c
        return (D[a][b] if t == 16 else w(a,b))*w(y,j)
    def parts(panels):
        cells = defaultdict(list)
        for c in cols:
            key = tuple(normalized([entry(i,c) for i in p]) for p in panels)
            cells[key].append(c)
        return list(cells.values())
    joint = parts([range(t)])
    separate = parts([range(t-1),[t-1]])
    assert len(joint) == 2*t and all(len(c)==t//2 for c in joint)
    assert len(separate)==t and all(len({b for b,_ in c})==1 for c in separate)
    print('order',t,'single/separate signature counts',len(joint),len(separate))

# Exhaust the quadratic labels at m=3 with one padding bit.
m = 3
A = range(1<<m)
pairs = list(combinations(range(m),2))
def graph(x):
    return sum((((x>>i)&(x>>j)&1)<<z) for z,(i,j) in enumerate(pairs))
S = [x | (graph(x)<<m) for x in A]
for r in (2,4,6):
    for subset in combinations(S,r):
        h=0
        for u in subset:
            h ^= u
        assert h
p = 1
for x,z,pad in product(A,A,range(2)):
    syndrome = z ^ graph(x)
    def detected(a,b):
        return sum(((a>>i & b>>j) ^ (a>>j & b>>i)) & (syndrome>>l) & 1
                   for l,(i,j) in enumerate(pairs)) % 2
    probability = pad/4 + sum(detected(a,b) for a,b in product(A,repeat=2))/(8*len(A)**2)
    if syndrome or pad:
        p = min(p,probability)
    else:
        assert probability == 0
assert p >= 1/32
print('smallest quadratic coverage',p)

# A changed row flat, all signs forced constant on its annihilator cosets.
rng = Random(203481)
T, q = 8, 2
n, B = T*q, T//q
labels = list(product(range(B),range(n)))
for _ in range(12):
    # flat = 4 + span{1,2}, Z = span{1}
    signs = [rng.choice([-1,1]) for j in range(4)]
    def core(i,k):
        a,u=i
        b,j=k
        return w(a,b)*w(u,j)*(signs[j%4] if b==0 and 4<=u<8 else 1)
    orthogonal([[core(i,j) for j in labels] for i in labels])
    for y,c in product(range(T),repeat=2):
        R = [(a,u) for a,u in labels if u//2==y]
        C = [(b,j) for b,j in labels if b*2+j%2==c]
        assert len(R)==len(C)==T
        assert len({normalized([core(i,j) for j in C]) for i in R})==1
print('square-grid completions',12)

# All affine baseline pilots at t=8. An unchanged column group forces
# the entire row partition. Every proposed grid must be rank one on
# all resulting blocks.
t = 8
X = range(t*t)
spaces = {frozenset((0, a, b, c, a^b, b^c, a^c, a^b^c))
          for a,b,c in combinations(range(1,t*t),3) if a^b!=c}
assert len(spaces)==1395
target = frozenset(range(t))
changed = [[w(i,j)*(-1)**(i<t and j%t==0) for j in X] for i in X]
orthogonal(changed)
def partition(table, group):
    cells = defaultdict(list)
    for i,row in enumerate(table):
        cells[normalized([row[j] for j in group])].append(i)
    return frozenset(frozenset(cell) for cell in cells.values())
transpose = list(zip(*changed))
def compatible(group):
    cols = partition(transpose, group)
    if len(cols)!=t or any(len(cell)!=t for cell in cols):
        return False
    part = partition(changed, next(iter(cols)))
    return (len(part)==t and all(len(cell)==t for cell in part)
            and group in part and all(partition(changed,c)==part for c in cols))
accepted = 0
for A in spaces:
    left = set(X)
    while left:
        i = min(left)
        group = frozenset(i^a for a in A)
        left -= group
        valid = compatible(group)
        assert valid == (A==target)
        accepted += valid
print('common pilots after one switch',accepted,'of',len(spaces)*t)

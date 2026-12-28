"""Exact support checks for both observation rules. Uses only the standard library."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, lcm, prod


grid = (-1, 0, 1)
options = [words for n in (1, 2) for words in combinations(grid, n)]
books = [b for b in product(options, repeat=3) if prod(map(len, b)) <= 2]
canonical = ((-1, 1), (1,), (1,))
assert len(books) == 108


def check_support(label, law, independent):
    # Each row is mass, magnitude, sign, second target magnitude.
    assert sum(p for p, z, s, t in law) == 1
    assert all(t >= z >= F(3, 4) for p, z, s, t in law)
    mu = sum(p*z for p, z, s, t in law)
    nu = sum(p*t for p, z, s, t in law)
    rev = [(4*p*z, 4*p*t) for p, z, s, t in law if s < 0]
    c, q = map(sum, zip(*rev))
    assert 0 < c <= 2*mu-1 and 0 < q <= 2*nu-1 and c+q <= 4*mu
    d = sum(p*(z-1)**2 for p, z, s, t in law)
    e = sum(p*(t-1)**2 for p, z, s, t in law)
    slopes = sorted({F(0), F(2)} | {x/y for x, y in rev})

    # Cache scaled integer point losses by decoded pair.
    rows = [(p/2, (r*z, s, t/z), r*z*s, r*t)
            for p, z, s, t in law for r in (-1, 1)]
    scale = lcm(*(p.denominator*f.denominator**2
                  for p, _, a, b in rows for f in (a, b)))
    cache = [(obs, {(i, j): (int(scale*p*(a-i)**2), int(scale*p*(b-j)**2))
                    for i, j in product(grid, repeat=2)})
             for p, obs, a, b in rows]
    for joint in (True, False):
        for book in books:
            field = max(range(3), key=lambda k: len(book[k]))
            predictions = [(u*v, u*w) for u, v, w in product(*book)]
            groups = {}
            for obs, losses in cache:
                key = obs if joint else obs[field]
                group = groups.setdefault(key, [[0, 0] for _ in predictions])
                for totals, pred in zip(group, predictions):
                    a, b = losses[pred]
                    totals[0] += a
                    totals[1] += b
            for slope in slopes:
                h, k = slope.as_integer_ratio()
                actual = sum(min(k*a+h*b for a, b in g) for g in groups.values())
                extra = k*c if independent and not joint else sum(
                    min(k*x, h*y) for x, y in rev)
                lower = scale*(k*d+h*e+extra)
                assert actual >= lower and (book != canonical or actual == lower)
    print(label, len(slopes), "support slopes, both contracts pass")
    return d, e, c, q


def pair(name, weights, magnitudes, power):
    n = len(weights)-1
    base = [F(w, sum(weights)) for w in weights]
    # Check the alternating moment up through the first nonzero one.
    for j in range(n+1):
        signed = sum((-1)**i*p*z**j for i, (p, z) in enumerate(zip(base, magnitudes)))
        assert (signed == 0) == (j < n)
    a, b = [], []
    for i, (p, z) in enumerate(zip(base, magnitudes)):
        mass = p*(1 if i % 2 else 7)/4
        b.append((mass, z, (-1)**i, z**power))
        for s in (-1, 1):
            a.append((mass*(1 if s < 0 else 7)/8, z, s, z**power))
    da = check_support(name+" A", a, True)
    assert da == check_support(name+" B", b, False)
    if power == 1:
        assert da == (F(n+1, 64*n),)*2 + (F(7, 16),)*2
        assert da[1]+da[3] <= F(1, 2)
    else:
        for law in (a, b):
            p, z, s, t = next(row for row in law if row[2] < 0)
            assert 4*p*t > F(1, 8)


for n in (3, 9):
    pair(f"binomial {n}", [comb(n, i) for i in range(n+1)],
         [F(3*n+i, 4*n) for i in range(n+1)], 1)

n = 10
coeff = [1]
for j in range(n):
    coeff = [2**j*x+y for x, y in zip(coeff+[0], [0]+coeff)]
for k in range(n+1):
    m = F(sum(w*2**(i*k) for i, w in enumerate(coeff)), sum(coeff))
    assert m*prod(1+F(1, 2**j) for j in range(n-k, n)) == prod(
        1+2**i for i in range(1, k+1))
for a in (F(1, 16), F(1)):
    pair(f"ten factors a={a}", coeff, [1+a*(2**i-1) for i in range(n+1)], 2)

# Use the infinite moment identity separately from the ten-factor probabilities.
raw = [prod(1+2**i for i in range(1, k+1)) for k in range(5)]
shift = [sum(comb(k, i)*(-1)**(k-i)*raw[i] for i in range(k+1)) for k in range(5)]
assert shift == [1, 2, 10, 98, 1834]
a = F(1, 16)
d = a*a*shift[2]
e = 4*d+4*a**3*shift[3]+a**4*shift[4]
c = (1+a*shift[1])/2
prices = (e+F(1, 8), d+c-F(1, 8), d+c, d+c-F(1, 8)/(1+a))
assert prices == (F(13269, 32768), F(61, 128), F(77, 128), F(1053, 2176))
print("infinite budget, joint A, separate A, both B", *prices)

check_support("C+Q=4mu", [(F(1, 8), F(1), -1, F(7)), (F(7, 8), F(1), 1, F(7))], True)

# A deterministic joint sender cannot always split a reversal atom.
atoms = [(1 if s < 0 else 7, r*s, r) for r, s in product((-1, 1), repeat=2)]
first = []
for book in books:
    pairs = [(u*v, u*w) for u, v, w in product(*book)]
    for policy in product(pairs, repeat=len(atoms)):
        if sum(p*(g-y)**2 for (p, f, g), (x, y) in zip(atoms, policy)) <= 2:
            first.append(sum(p*(f-x)**2 for (p, f, g), (x, y) in zip(atoms, policy)))
assert min(first) == 8
print("unit magnitudes, budget 1/8, deterministic joint minimum", F(min(first), 16))

# Removing the third condition entirely can make the opposite orientation win.
data = [(F(495, 512), 1, 1), (F(16, 512), 8, -1), (F(1, 512), 32, 1)]
x = sum(p*((s*z+(1 if z > 1 else -1))**2-(z-1)**2) for p, z, s in data)
y = sum(p*((z*z-(1 if z > 1 else -1))**2-(z*z-1)**2) for p, z, s in data)
assert (x, y, 1-y/8) == (F(1, 4), F(495, 128), F(529, 1024))
print("outside third condition, opposite excesses, matching first", x, y, 1-y/8)

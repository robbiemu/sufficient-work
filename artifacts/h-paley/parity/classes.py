"""Compare signed levels with all reduced forms of discriminant (t/2)^2-p."""
from collections import Counter
from functools import cache
from math import gcd, isqrt
from pathlib import Path
import sys


def require(ok, where):
    if not ok:
        raise ValueError(where)


@cache
def forms(discriminant):
    # Positive definite [a,b,c], |b| <= a <= c, b >= 0 on either boundary.
    # For an odd discriminant b is odd. Count both signs in the interior.
    n = -discriminant
    require(n > 0 and n % 8 == 7, discriminant)
    primitive = other = 0
    for a in range(1, isqrt(n//3)+1):
        for b in range(1, a+1, 2):
            c, rem = divmod(n+b*b, 4*a)
            if rem or a > c:
                continue
            weight = 1 if b == a or c == a else 2
            if gcd(a, b, c) == 1:
                primitive += weight
            else:
                other += weight
    return primitive, other


def expected(p):
    result = {}
    for t in range(-(isqrt(4*p)), isqrt(4*p)+1):
        if (p+1+t) % 8 == 0:
            result[t] = sum(forms((t//2)**2-p))
    require(sum(result.values()) == (p-3)//4, ("total", p))
    return result


def physical(p):
    squares = {x*x % p for x in range(1, p)}
    positive = {x for x in squares if x-1 in squares}
    return Counter(8*(1+sum((j-x) % p in squares for j in positive))-p-1
                   for x in positive)


def read(path):
    groups = {}
    for row in Path(path).read_text().splitlines():
        if row.startswith("level "):
            p, t, n = map(int, row.split()[1:4])
            f = groups.setdefault(p, {})
            require(t not in f, "duplicate level")
            f[t] = n
    require(sorted(groups) == [31, 127, 191, 4091, 8191, 131071, 524287], "fields")
    for p, g in groups.items():
        require(expected(p) == g, ("census", p))
        print(p, len(g), g.get(0, 0), max(g.values()))


if __name__ == "__main__":
    count = 0
    for p in range(7, 1032, 4):
        if all(p % d for d in range(2, isqrt(p)+1)):
            require(expected(p) == physical(p), p)
            count += 1
    require(count == 88, count)
    require(forms(-524287+116**2) == (768, 384), "largest level")
    q = 524287
    squares = {x*x % q for x in range(1, q)}
    require(9 in squares and 8 in squares and
            sum(j-1 in squares and (j-9) % q in squares for j in squares) == 65564,
            "example at 232")
    print("direct fields", count, "forms at 524287, t=232", forms(-524287+116**2))
    for arg in sys.argv[1:]:
        read(arg)

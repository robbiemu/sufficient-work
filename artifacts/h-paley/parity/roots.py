"""Independent sieve, quadratic-root tests and direct moment checks."""
from collections import Counter
from math import isqrt
import sys

from certificate import require


def fields(hi):
    prime = bytearray([1])*hi
    for i in range(2, isqrt(hi-1)+1):
        if prime[i]:
            prime[i*i::i] = bytes(len(range(i*i, hi, i)))
    for p in range(23, hi, 16):
        if not prime[p] or pow(-7, (p-1)//2, p) != 1:
            continue
        root = pow(-7, (p+1)//4, p)
        u, v = sorted((s*root-1)*pow(2, -1, p) % p for s in (1, -1))
        require(u != v and u+v == p-1 and u*v % p == 2, p)
        if pow(v, (p-1)//2, p) != 1:
            require(pow(u, (p-1)//2, p) == p-1, p)
            yield p, u, v


def direct(p, t, u):
    # One byte per field element, residues by squaring, no word-window code.
    mask = bytearray(p)
    for j in range(1, (p+1)//2):
        mask[j*j % p] = 1
    base = int.from_bytes(mask, "little")
    double = base | (base << (8*p))
    common = base & (double >> (8*(p-1)))
    return [8*(common & (double >> (8*((-x) % p)))).bit_count()+7-p
            for x in (t, u, -t, -u, t*t, u*u)]


def census(hi):
    groups = Counter()
    survivors = []
    allrows = (list(map(int, line.split())) for line in sys.stdin)
    for i, (line, expected) in enumerate(zip(allrows, fields(hi), strict=True)):
        p, t, u, a, b, d, e, f, g = line
        require((p, t, u) == expected and d == -e and f == -g, line)
        target = 8 if p % 32 == 23 else 0
        groups[a == b == target, d == 0, f == 0] += 1
        errors = (a-target, b-target, d, e, f, g)
        if all(x % 256 == 0 for x in errors):
            survivors.append(p)
        if p <= 3000 or a == b == target or p == 6124231 or i % 5000 == 0:
            require(direct(p, t, u) == line[3:], line)
    small = hi == 250000
    require(hi in (250000, 10000000), hi)
    require(groups == {(False, False, False): 657 if small else 20611,
                       (True, False, False): 2,
                       (False, True, False): 6 if small else 44,
                       (False, False, True): 26 if small else 119}, groups)
    require(survivors == ([] if small else [6124231]), survivors)
    print(hi, sum(groups.values()), groups, survivors)


if __name__ == "__main__":
    census(int(sys.argv[1]))

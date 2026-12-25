"""One-row swap certificate for seven universal rows and ordinary degree at most three."""
from fractions import Fraction
from math import comb

SCALE = 10**6


def lower(v, b, n):
    """Lower bound on mean v[x] for n integer x in range(len(v)) summing to b."""
    b = min(max(0, b), n * (len(v)-1))
    candidates = []
    for i in range(len(v)):
        if i*n == b:
            candidates.append(v[i])
        for j in range(i+1, len(v)):
            if i*n <= b <= j*n:
                candidates.append(((n*j-b)*v[i] + (b-n*i)*v[j]) // (n*(j-i)))
    return min(candidates)


def step(f):
    result = [[], []]
    for s in range(47):
        keep, drop, outside = [], [], []
        for x in range(4):
            # Score after deleting a row with x inside neighbors and adding
            # a row with y neighbors among the thirty retained IDs.
            v = [[row[min(46, max(0, s-x+y))] for y in range(4)] for row in f]
            keep.append(lower(v[1], 92-2*s-3+x, 26))
            drop.append(lower(v[0], 92-2*s-2+x, 26))
            outside.append(min((v[1][y] + 25*lower(v[0], 93-2*s-3+x-y, 25)) // 26
                               for y in range(3)))
        cost = SCALE if s >= 27 else 0
        result[1].append(cost + min((drop[x] + 30*lower(keep, 2*s-x, 30)) // 31
                                    for x in range(3)))
        result[0].append(cost + lower(outside, 2*s, 31))
    return result


def main():
    f = [[0]*47 for _ in range(2)]
    for _ in range(80):
        f = step(f)
    check = step(f)
    gap = min(check[i][s]-f[i][s] for i in range(2) for s in range(47))
    bound = Fraction(SCALE*comb(57,32) + (SCALE-gap)*7*comb(57,31),
                     SCALE*comb(64,32))
    print("states", 94, "iterations", 80, "gap", gap, "scale", SCALE)
    print("pass bound", bound)
    assert 20*bound < 1

    # Thirteen K4 components and the complement of a three-vertex path
    # together with a disjoint edge on the last five ordinary rows.
    ordinary = []
    for start in range(0, 52, 4):
        ordinary.extend(range(start+3, start-1, -1))
    ordinary.extend([55, 56, 53, 52, 54])
    order = list(range(63,56,-1)) + ordinary
    degree = [0]*64
    for x, v in enumerate(order):
        for w in order[x+1:]:
            if v > w:
                degree[v] += 1
                degree[w] += 1
    assert sorted(order) == list(range(64))
    assert sorted(degree) == [9] + [10]*56 + [63]*7
    print("example disagreements", sum(degree)//2)


if __name__ == "__main__":
    main()

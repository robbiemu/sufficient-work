"""Direct physical row and all 60 label-normalization checks for small examples."""
from itertools import permutations, product
from collections import Counter


def check(condition, context):
    if not condition:
        raise ValueError(context)


def key(q, c, z):
    squares = {i*i % q for i in range(1, q)}
    rows = [sum(1 << ((r + x) % q) for x in squares) for r in (0, 1, c, z)]
    a, b, d, e = rows
    return ((a & b & d).bit_count(), (a & b & e).bit_count(),
            (a & d & e).bit_count(), (b & d & e).bit_count(),
            q - 2*(a ^ b ^ d ^ e).bit_count())


def canonical(q, c, z):
    marks = {q, 0, 1, c, z}  # q denotes infinity
    check(len(marks) == 5, "repeated label")

    def det(a, b):
        return 1 if a == q else -1 if b == q else a-b

    def image(x, y, t):
        return tuple(sorted(det(u, y)*det(t, x)*pow(det(u, x)*det(t, y), -1, q) % q
                            for u in marks - {x, y, t}))

    return min(image(*triple) for triple in permutations(marks, 3))


def run():
    for q, c, zs, k in [
            (67, 13, [23, 39, 43], (7, 8, 7, 8, -5)),
            (23, 7, [3, 8, 10, 21], (3, 2, 2, 2, -1)),
            (151, 33, [15, 28, 142], (18, 17, 17, 17, 15))]:
        check(all(key(q, c, z) == k for z in zs), "four-row intersection")
        reps = {canonical(q, c, z) for z in zs}
        check(len(reps) == 1, "orbit")
        if q == 151:
            check(all(pow(z-r, q//2, q) == q-1 for z in zs for r in (0, 1, c)),
                  "root signs")
        print("list", q, c, zs, k, sorted(reps))
    q = 1307
    a = (5, 785, 980)
    b = (328, 523, 1303)
    k = (163, 163, 166, 159, 27)
    edges = list(product(a, b)) + list(product(b, a))
    check(all(key(q, c, z) == k for c, z in edges), "degree-three witness")
    check(all(256 * pow(t*t-t+1, 3, q)*pow(t*(t-1), -2, q) % q == 1065
              for t in a+b), "common invariant")
    counts = Counter(canonical(q, c, z) for c, z in edges)
    check(set(counts) == {(4, 5), (5, 6), (5, 148)}, "three orbits")
    print("degree three", q, sorted(counts.items()))
    # Without fixing signs, degree two is possible in a single orbit.
    # For a balanced history even degree three is possible.
    for q, labels, k, size, degree in [
            (11, [2, 4, 7], (1, 1, 1, 1, 3), 6, 2),
            (191, [2, 3, 96, 97, 190], (23, 23, 23, 23, -1), 16, 3)]:
        sub = [(x, y) for x, y in permutations(labels, 2) if key(q, x, y) == k]
        check(len(sub) == size, "edge count")
        check({canonical(q, x, y) for x, y in sub} == {(2, 3)}, "one orbit")
        for i in range(2):
            degrees = Counter(e[i] for e in sub)
            check(min(degrees[x] for x in labels) == degree, "minimum degree")
        print("boundary", q, size, degree)


if __name__ == "__main__":
    run()

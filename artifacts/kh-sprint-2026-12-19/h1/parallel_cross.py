from parallel_check import canonical, hit, span

k, L = 14, 4
d = 1 << k


def W(i, j):
    return (i & j).bit_count() & 1


def B(i, j):
    return W(i, j) ^ int(i % 4 == 3 and j >> 2 == 10)


for transpose in (False, True):

    def read(i, j):
        return B(j, i) if transpose else B(i, j)

    assert [next(j for j in range(d) if read(1 << p, j)) for p in range(k)] == [
        1 << p for p in range(k)
    ]
    assert all(read(i, 1 << p) == ((i >> p) & 1) for i in range(d) for p in range(k))
_, _, gen = canonical(list(range(d)), k)
group = span(gen)
assert group == list(range(d))
R = hit(k, k, L)
covered = {r ^ g for r in R for g in [0] + gen}
hidden = [y for y in range(d) if y >> 2 == 10]
assert covered.isdisjoint(hidden)
assert 0 in R and all(g in covered for g in gen)
print(
    "d",
    d,
    "R",
    len(R),
    "all probe columns of second-axis generator tests",
    len(covered),
    "hidden switched columns",
    hidden,
)
assert B(3, 40) != W(3, 40)
assert all(W(i, j) == B(i, j) for j in [0] + gen for i in range(d))
assert all(W(i, j) == B(i, j) for i in [0] + gen for j in range(d))
print(
    "both sets of basis slices match Walsh, true row orbit origin",
    3,
    "rejects the column candidate at y=40",
)

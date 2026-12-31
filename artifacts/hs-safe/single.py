"""Both positive-part costs on actual sign tables. No oracle is simulated."""

from itertools import product


def walsh(i, j):
    return 1 - 2*((i & j).bit_count() & 1)


def checked(table):
    n = len(table)
    for i, row in enumerate(table):
        assert len(row) == n and set(row) <= {-1, 1}
        for j in range(i+1):
            assert sum(a*b for a, b in zip(row, table[j])) == n*(i == j)
    return table


def full(table, other, u):
    n = len(table)
    d = 8*n
    C = 2*sum(u)
    B = d.bit_length()*C
    r = sum(abs(sum((x-y)*s for x, y, s in zip(a, b, u)))
            for a, b in zip(table, other))
    W = [[walsh(i, j) for j in range(n)] for i in range(n)]
    for swapped in ((), (0, 1), (0, 3)):
        blocks = [W]*4 + [other if j in swapped else table for j in range(4)]
        outer = checked([[walsh(i, j)*x for j, block in enumerate(blocks)
                          for x in block[y]] for i in range(8) for y in range(n)])
        assert all(row[0] == 1 for row in outer)
        D = []
        for z in (1, -1):
            vector = [a if j == 0 else 0 for a in (-B-C, z*C, B, 0)
                      for j in range(n)]
            vector.extend((-1)**(b//2)*s for b in range(4) for s in u)
            D.append(sum(max(0, sum(a*b for a, b in zip(row, vector))) for row in outer))
        assert D == {(0, 1): [2*r, 0], (0, 3): [0, 2*r], (): [0, 0]}[swapped]
    return r

def checks():
    t = 4
    a = [[walsh(y, j) for j in range(t)] for y in range(t)]
    count = 0
    for signs in product((-1, 1), repeat=t):
        b = [[x*s for x, s in zip(row, signs)] for row in a]
        for mask in range(1, 16):
            r = full(a, b, [(mask >> j) & 1 for j in range(t)])
            assert r <= 16
            count += 1
    print("order-32 triples of layouts", count)

    def packet(first, second):
        return [[walsh(w, v)*x for x in row for v in range(2)]
                for w, block in enumerate([first, second]) for row in block]

    b = [[-row[0], *row[1:]] for row in a]
    for mask in range(4):
        r = full(packet(a, a), packet(b if mask & 1 else a, b if mask & 2 else a),
                 [1, 0]*4)
        assert r == 8*mask.bit_count()

    # Conservative upper bound on L from the binary length.
    W = 2**20
    d = 8*W*t
    L = (128*d*d).bit_length()
    N, q = d**4, d**4//W
    C = 2*q*t
    assert d >= L**4 and (L+1)*C <= d**8
    r = W*25//32
    assert r % 8 == 0 and r//8 <= W and 3*N < 4*q*r <= 4*N
    print("order-64 packet layouts", 4, "mixed expectation / budget = 25/32")


if __name__ == "__main__":
    checks()

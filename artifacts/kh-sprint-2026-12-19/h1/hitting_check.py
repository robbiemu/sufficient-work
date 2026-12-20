"""Small finite checks for the two evaluation maps and dual rank reduction."""

from itertools import combinations


def gf4(a, b):
    ans = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return ans ^ (7 if ans & 4 else 0)


def gf64(a, b):
    # F4[w] / (w^3+w+1), packed in 2-bit digits
    c = 0
    for j in range(3):
        for k in range(3):
            c ^= gf4((a >> (2 * j)) & 3, (b >> (2 * k)) & 3) << (2 * (j + k))
    if c & 768:
        c ^= (c & 768) >> 6 ^ (c & 768) >> 4 ^ (c & 768)
    if c & 192:
        c ^= (c & 192) >> 6 ^ (c & 192) >> 4 ^ (c & 192)
    return c


def rank(vectors, field=False):
    echelon = {}
    for x in vectors:
        if field:
            x = list(x)
        while any(x) if field else x:
            p = next(i for i, c in enumerate(x) if c) if field else x.bit_length() - 1
            if p not in echelon:
                echelon[p] = x
                break
            y = echelon[p]
            x = [mul[a][y[p]] ^ mul[b][x[p]] for a, b in zip(x, y)] if field else x ^ y
    return len(echelon)


def span(rows):
    out = [0]
    for x in rows:
        out += [v ^ x for v in out]
    return tuple(sorted(out))


def bases(n, r):
    found = set()
    for rows in combinations(range(1, 1 << n), r):
        if rank(rows) == r:
            key = span(rows)
            if key not in found:
                found.add(key)
                yield rows


def powers(a, times):
    out = [1]
    for _ in range(times - 1):
        out.append(mul[out[-1]][a])
    return out


mul = [[gf64(x, y) for y in range(64)] for x in range(64)]
assert all(sorted(row) == list(range(64)) for row in mul[1:])


# g=Z^5+Z^2+1 over F_2, irreducible over F_64 by coprimality.
def times_z(a):
    return (a << 1) ^ (37 if a & 16 else 0)


def eval_f(s, x):
    v = 0
    for i in range(4, -1, -1):
        v = mul[s][v] ^ ((x >> i) & 1)
    return v


def fourth(a):
    v = 0
    z = 1
    for i in range(5):
        if (a >> i) & 1:
            v ^= z
        for _ in range(4):
            z = times_z(z)
    return v


z = 1
for _ in range(31):
    z = times_z(z)
    assert z != 1 or _ == 30
assert z == 1
raw = [[(eval_f(s, x), eval_f(s, fourth(x))) for x in range(32)] for s in range(64)]


def project(t, z):
    return gf4(t & 3, z & 3) ^ gf4((t >> 2) & 3, (z >> 2) & 3) ^ gf4(t >> 4, z >> 4)


projs = [[project(t, z) for z in range(64)] for t in range(64)]


def contract(row, t):
    a, b = row
    return projs[t][a] ^ (projs[t][b] << 2)


def conjugates(row):
    a, b = row
    return a, mul[a][a], b, mul[b][b]


def check(r):
    b = 2
    count = good = defective = no_full = trial = trims = miss_raw = 0
    worst = 0
    for U in bases(5, r):
        count += 1
        n_good = 0
        lifted = False
        for s in range(64):
            raw_rows = [raw[s][x] for x in U]
            if rank([conjugates(v)[:r] for v in raw_rows], True) < r:
                miss_raw += 1
                continue
            assert rank([a | (b << 6) for a, b in raw_rows]) == r
            good += 1
            n_good += 1
            deficits = []
            for t in range(64):
                vals = [contract(v, t) for v in raw_rows]
                loss = r - rank(vals)
                deficits.append(loss)
                if loss:
                    defective += 1
                if loss == 1:
                    # A 1-dimensional kernel can be repaired by any raw
                    # first symbol that doesn't kill its generator.
                    assert any(
                        rank([v | (raw[s2][x][0] << 4) for x, v in zip(U, vals)]) == r
                        for s2 in range(64)
                    )
                if r == 3 and not loss and not lifted:
                    # Dual rank h=1. F runs over coordinate rows.
                    # ker F has basis obtained by deleting one coordinate.
                    E = [
                        sum(((contract(raw[s][1 << i], t) >> j) & 1) << i for i in range(5))
                        for j in range(4)
                    ]
                    for j in range(4):
                        R = E[:j] + E[j + 1 :]
                        syndromes = {tuple(bin(x & v).count("1") % 2 for v in U) for x in span(R)}
                        if len(syndromes) == 8:
                            trims += 1
                            lifted = True
                            break
                    assert lifted
            trial += len(deficits)
            assert sum(deficits) <= 16 * (3 + (1 if r == 3 else 3))
            worst = max(worst, sum(deficits))
            assert min(deficits) < b
            no_full += min(deficits) > 0
        assert n_good >= 64 - 4 * (3 + (1 if r == 3 else 3))
        assert r != 3 or lifted
    print(
        f"r={r} spaces={count} good_s={good} bad_s={miss_raw} pairs={trial} defective={defective} no_full={no_full} worst_deficit_sum={worst}/64 dual_trims={trims}"
    )


for rank_target in (3, 4):
    check(rank_target)

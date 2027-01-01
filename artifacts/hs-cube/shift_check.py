"""Run python3 -B artifacts/hs-cube/shift_check.py (Python 3.10+).

Finite arithmetic checks for shifts.md. Products and transforms here use
direct sums. This does not run the signing walk or test its cost.
"""

from cmath import exp
from itertools import product
from math import prod, sqrt, tau


def crt(n):
    moduli = [p**80 for p in (3, 5, 7, 11, 13, 17, 19, 23)[:n]]
    total = prod(moduli)
    units = [total//p * pow(total//p, -1, p) for p in moduli]
    return units, moduli


def centered(x, p):
    return (x + p//2) % p - p//2


def mul(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def add(table, key, pair, scale=1):
    a, b = table.get(key, (0, 0))
    table[key] = a + scale*pair[0], b + scale*pair[1]


def multiply(left, right):
    # Keys (v,w) denote exponent v*u0 + w relative to this block.
    out = {}
    for (v, w), x in left.items():
        for (r, s), y in right.items():
            add(out, (v+r, w+s), mul(x, y))
    return out


def packed(k, columns, blocks, signs, degree, nonlinear):
    result = {}
    for block in blocks:
        u0 = columns[block.start][0]
        terms = {}
        for j in block:
            u, a, b = columns[j]
            col = {(1, u-u0): (a, b)}
            if 0 < 2*u < k:
                col[-1, u0-u] = a, -b
            for key, x in col.items():
                add(terms, key, x, signs[j])
            if nonlinear:
                for key, x in multiply(col, col).items():
                    add(terms, key, x, signs[j]*(j % 3 - 1))
        power = {(0, 0): (1, 0)}
        for _ in range(degree):
            power = multiply(power, terms)
        bound = degree*(2 if nonlinear else 1)
        for (v, w), x in power.items():
            assert abs(v) <= bound and abs(w) <= bound*(len(block)-1)
            add(result, (v*u0+w) % k, x)
    return [result.get(j, (0, 0)) for j in range(k)]


def expanded(k, columns, blocks, signs, degree, nonlinear):
    """One row, ordinary Laurent exponents, explicit ordered products."""
    out = {}
    for block in blocks:
        terms = []
        for j in block:
            u, a, b = columns[j]
            raw = [(u, (a, b))]
            if u % k != -u % k:
                raw.append((-u, (a, -b)))
            if nonlinear:
                raw += [(r+s, mul(mul(x, y), (j % 3 - 1, 0)))
                        for (r, x), (s, y) in product(raw, repeat=2)]
            terms.extend((e, (a*signs[j], b*signs[j])) for e, (a, b) in raw)
        for factors in product(terms, repeat=degree):
            e, value = 0, (1, 0)
            for f, x in factors:
                e += f
                value = mul(value, x)
            add(out, e, value)
    folded = {}
    for e, x in out.items():
        add(folded, e % k, x)
    return [folded.get(j, (0, 0)) for j in range(k)]


def moments(k):
    # Gaussian integers, real at DC and Nyquist. The second sign in
    # each conjugate pair multiplies the first coefficient by i.
    units, moduli = crt(3)
    rows = []
    for p in range(3):
        columns = []
        for u in range(k//2+1):
            a = (2*p+3*u) % 7 - 3
            if 0 < 2*u < k:
                b = (p+u*u) % 5 - 2
                columns.extend([(u, a, b), (u, -b, a)])
            else:
                columns.append((u, a, 0))
        rows.append(columns)
    codes = [(col[0][0], sum(e*a for e, (_, a, _) in zip(units, col)),
              sum(e*b for e, (_, _, b) in zip(units, col))) for col in zip(*rows)]
    signs = [(-1)**j.bit_count() for j in range(k)]
    count = 0
    for width in (1, 2, 3, 5):
        blocks = [range(j, min(j+width, k)) for j in range(0, k, width)]
        if width == 2:
            blocks = blocks[::2]  # a proper common subset
        for degree, nonlinear in ((2, False), (4, False), (2, True)):
            output = packed(k, codes, blocks, signs, degree, nonlinear)
            for columns, p in zip(rows, moduli):
                got = [(centered(a, p), centered(b, p)) for a, b in output]
                assert got == expanded(k, columns, blocks, signs, degree, nonlinear)
                total = 0
                for shift in range(k):
                    root = exp(1j*tau*shift/k)
                    values = []
                    for j, (u, a, b) in enumerate(columns):
                        x = (complex(a, b)*root**u).real
                        if 0 < 2*u < k:
                            x *= 2
                        values.append(signs[j]*(x + nonlinear*(j % 3 - 1)*x*x))
                    direct = sum(sum(values[j] for j in block)**degree for block in blocks)
                    via_code = sum(complex(*x)*root**j for j, x in enumerate(got))
                    assert abs(via_code-direct) < 1e-7
                    total += direct
                summed = centered(k*output[0][0], p)
                assert got[0][1] == 0 and summed == k*got[0][0]
                assert abs(summed-total) < 1e-7
                count += 1
    return count


def scores(k):
    # Walsh, with H = A/sqrt(k). Compute k times the normalized score.
    idx = range(k)
    A = [[(-1)**(p & j).bit_count() for j in idx] for p in idx]
    weights = (3, -7, 2, 5, -2, 0, 1, -3)[:k]
    units, moduli = crt(k)
    grid = 2**32
    root = [exp(1j*tau*j/k) for j in idx]

    def rounded(x):
        return round(grid*x.real), round(grid*x.imag)

    for signs in product((-1, 1), repeat=k):
        phase = list(signs)
        for u in range(1, k//2):
            phase[u] = complex(signs[2*u-1], signs[2*u])/sqrt(2)
            phase[-u] = phase[u].conjugate()
        phase[k//2] = signs[-1]
        q = [sum(phase[u]*root[u*j % k] for u in idx).real/k for j in idx]
        assert all(abs(sum(q[j]*q[j-s] for j in idx)-(s == 0)) < 1e-12 for s in idx)
        direct = [[sum(row[j]*q[(j-s) % k] for j in idx)**2 for s in idx] for row in A]

        # Packed Fourier coefficients of each shifted projection, then square.
        codes = {}
        for row, unit in zip(A, units):
            for u in idx:
                c = phase[u]*sum(row[j]*root[u*j % k] for j in idx)/k
                add(codes, (0, -u), rounded(c), unit)
        square = multiply(codes, codes)
        folded = {}
        for (_, u), x in square.items():
            add(folded, u % k, x)

        def score(subset):
            # One dot product before decoding. All comparisons use integers.
            value = 0
            for u, coeff in folded.items():
                moment = rounded(sum(root[u*s % k] for s in subset))
                value += mul(coeff, moment)[0]
            totals = [centered(value, p) for p in moduli]
            for row, t in zip(direct, totals):
                assert abs(t/grid**3 - sum(row[s] for s in subset)) < 1e-7
            return sum(w*t for w, t in zip(weights, totals))

        dense = [sum(w*row[s] for w, row in zip(weights, direct)) for s in idx]
        current = idx
        while len(current) > 1:
            mid = len(current)//2
            halves = current[:mid], current[mid:]
            current = min(halves, key=score)
            best = min(sum(dense[s] for s in half) for half in halves)
            assert sum(dense[s] for s in current) <= best + 1e-7
        assert abs(sum(dense)/k - sum(weights)) < 1e-12
        assert dense[current[0]] <= sum(dense)/k + 1e-7
    print(f"order {k}: {2**k} phase choices passed orthogonality and score bisection")


def pairs():
    # Equation (6) with unequal child sizes and repeated shifts.
    # B/C can be any rational array for this arithmetic test.
    n, k, C, h = 5, 7, 4, 16
    B = [[(3*i + 5*j + i*j) % 7 - 3 for j in range(k)] for i in range(n)]
    units, moduli = crt(n)
    packed_w = [[1]*n for _ in range(2)]
    full = [[[1]*n for _ in range(n)] for _ in range(2)]
    dot = lambda x, y: sum(a*b for a, b in zip(x, y))
    cols = list(zip(*B))
    g = [dot(t, units) for t in cols]
    b = [dot(row, g) for row in B]
    S = [[dot(x, y) for y in B] for x in B]
    choices = []
    for _ in range(8):
        diff = [a-b0 for a, b0 in zip(*packed_w)]
        c = [dot(t, diff) for t in cols]
        W = [[a-b0 for a, b0 in zip(*pair)] for pair in zip(*full)]

        def total(I):
            y = sum(g[l]*c[l] for l in I)
            rows = [centered(y, p) for p in moduli]
            assert rows == [sum(B[i][l]*dot(W[i], cols[l]) for l in I)
                            for i in range(n)]
            return sum(rows)

        current = range(k)
        while len(current) > 1:
            m = len(current)//2
            left, right = current[:m], current[m:]
            current = left if total(left)*len(right) <= total(right)*len(left) else right
        assert k*total(current) <= total(range(k))
        l = current[0]
        choices.append(l)
        u = cols[l]
        for r, sign in enumerate((1, -1)):
            for j in range(n):
                packed_w[r][j] *= h*k*C*C + sign*(k*u[j]*g[l] - b[j])
                for i, p in enumerate(moduli):
                    full[r][i][j] *= h*k*C*C + sign*(k*u[j]*u[i] - S[i][j])
                    assert 0 < full[r][i][j] == packed_w[r][j] % p
    print("rectangular pair comparisons passed", choices)


if __name__ == "__main__":
    # X^2 is the Nyquist column at k=4. Its square has no ordinary
    # constant term, yet sums to four over the shifts.
    wrap = packed(4, [(2, 1, 0)], [range(1)], [1], 2, False)
    assert wrap == [(1, 0), (0, 0), (0, 0), (0, 0)]
    print(sum(map(moments, (4, 5, 6, 8, 11))), "row queries and Nyquist wrap passed")
    for order in (4, 8):
        scores(order)
    pairs()

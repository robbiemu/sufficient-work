"""Run python3 artifacts/h-circulant/joint_check.py for an exact local replay.

Exercise (3), (4), (6) and the packed direction queries in joint.md on
synthetic dyadic data. The two maps use a small Gram power and a boundary
step of 1/4. This omits Fourier construction, exponentials, caps, auxiliary
potentials and the walk. The checks make no timing or asymptotic claim.
"""

from fractions import Fraction as F
from math import prod


d, L = 5, 6
alpha, beta, delta = 32, 10**5, F(1, 16)
idx = range(d)
identity = [[int(j == k) for k in idx] for j in idx]
R = [[F(x, 8) for x in (a, b, 0, 0, 0)]
     for a, b in [(2, 1), (1, -2), (-1, 2), (1, 1), (2, -1)]]
B = [[delta*x for x in row] for row in R]
c = [F(x, 8) for x in (7, -7, -8, 6, -6)]
z = [F(x, 8) for x in (4, -6, 7, -7, -8)]
bank = [(8, 2, 0, 1, 5), (1, 7, 3, 8, 8), (0, 0, 0, 0, 0)]  # in eighths
rows = [[F(w[(p-l) % d], 8) for l in idx] for w in bank for p in idx]


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def apply(matrix, x):
    return [dot(row, x) for row in matrix]


# Keep packed rationals unreduced modulo Q. Clear a fixed common denominator
# before centered decoding, even at primes dividing the denominator.
grid = 2**128 * 3**4 * 5**2
moduli = [p**200 for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)]
Q = prod(moduli)
E = [Q//q * pow(Q//q, -1, q) for q in moduli]


def decode(code):
    n = code * grid
    check(n.denominator == 1, "common denominator")
    return [F((n.numerator + q//2) % q - q//2, grid) for q in moduli]


def packed():
    # Cyclic convolution of reversed weights with each block of idempotents.
    u = [sum(E[i*d + (l+j) % d] * F(w[j], 8)
             for i, w in enumerate(bank) for j in idx) for l in idx]
    check([decode(x) for x in u] == [list(col) for col in zip(*rows)], "shifts")
    h = [dot([x*x for x in col], u)/2 for col in zip(*B)]
    sigma = dot(u, u)
    nu = delta**4 * sigma/d
    D = [1-x*x for x in z]
    y = [c[l] + dot(B[l], z) for l in idx]

    def transpose_U(x):
        return apply(zip(*B), [u[l]*x[l] for l in idx])

    g = [x - 2*h[j]*z[j] for j, x in enumerate(transpose_U(y))]
    w = [D[j]*g[j] for j in idx]
    Jw = [x - 2*h[j]*w[j] for j, x in enumerate(transpose_U(apply(B, w)))]
    G = [g[j] + 2*alpha*(Jw[j] - z[j]*g[j]**2) - 2*beta*nu*z[j] for j in idx]
    f = dot(u, [x*x-1 for x in y])/2 - sigma/768 + dot(h, D)
    P = f + alpha*dot(w, g) + beta*nu*sum(D)
    # Coefficients in (6) of v_j^2 and (Rv)_l^2, respectively.
    A = [-h[j] - alpha*g[j]**2/2 + (18*alpha-beta)*nu for j in idx]
    C = [delta**2*x/2 + 18*alpha*delta**4*x*x for x in u]
    return P, G, A, C


def reference(u):
    """Build H explicitly and recover derivatives from the quartic P(z+tv)."""
    H = [[sum(u[l]*B[l][j]*B[l][k] for l in idx)/2 for k in idx] for j in idx]
    h = [H[j][j] for j in idx]
    a = [sum(u[l]*c[l]*B[l][j] for l in idx) for j in idx]
    sigma = dot(u, u)
    nu = delta**4 * sigma/d

    def potential(x):
        g = [a[j] + 2*sum(H[j][k]*x[k] for k in idx if k != j) for j in idx]
        f = sum(u[l]*((c[l]+dot(B[l], x))**2-1) for l in idx)/2 - sigma/768
        return f + sum((1-x[j]**2)*(h[j]+alpha*g[j]**2+beta*nu) for j in idx), g

    P, g = potential(z)

    def evaluate(v):
        # Interpolate the polynomial extension. These are not proposed steps.
        a2, a1, b1, b2 = [potential([z[j]+t*v[j] for j in idx])[0]
                          for t in (-2, -1, 1, 2)]
        slope = (a2 - 8*a1 + 8*b1 - b2)/12
        second = (-a2 + 16*a1 - 30*P + 16*b1 - b2)/24
        Rv = 2*delta**2*sum((u[l]*dot(B[l], v))**2 for l in idx) + 2*nu*dot(v, v)
        Hv = apply(H, v)
        check(4*sum((Hv[j]-h[j]*v[j])**2 for j in idx) <= Rv, "(4)")
        target = (dot(v, Hv) - sum(h[j]*v[j]**2 for j in idx) + 9*alpha*Rv
                  - alpha*sum((g[j]*v[j])**2 for j in idx)/2 - beta*nu*dot(v, v)
                  + slope**2)
        check(second + slope**2/2 <= target, "quadratic coefficient in (6)")
        return slope, target

    return P, evaluate


def replay(name, M, G, A, C, refs):
    RM = [apply(zip(*M), row) for row in R]
    codes = [x/L**2 for x in apply(zip(*M), G)]

    def query(blocks):
        def energy(row):
            return sum(dot(row, s)**2 for s in blocks)

        shared = decode(dot(A, map(energy, M)) + dot(C, map(energy, RM)))
        gradients = decode(energy(codes))
        totals = [x + L**4*y for x, y in zip(shared, gradients, strict=True)]
        direct = [0]*len(rows)
        squares = [0]*len(rows)
        for s in blocks:
            v = apply(M, s)
            slopes, targets = zip(*(evaluate(v) for evaluate in refs))
            check(decode(dot(codes, s)) == [x/L**2 for x in slopes], "gradient codes")
            direct = [a+b for a, b in zip(direct, targets, strict=True)]
            squares = [a+b*b for a, b in zip(squares, slopes, strict=True)]
        check([L**4*x for x in gradients] == squares, "gradient block squares")
        check(totals == direct, "block squares")
        return totals

    before = query(identity)
    plus = query([(1, -1, 0, 0, 0), (0, 0, 1, 1, 0), identity[4]])
    minus = query([(1, 1, 0, 0, 0), (0, 0, 1, -1, 0), identity[4]])
    # Padded columns 2 and 3 retain the beta correction with opposite signs.
    check(codes[2] == -codes[3] and any(decode(codes[2])), "cancellation")
    check(all(x+y == 2*t for x, y, t in zip(plus, minus, before)), "merge average")
    # Arbitrary signed rational weights enter only after decoding.
    weights = [F((-1)**i, i+1) for i in range(len(rows))]
    p, m = dot(weights, plus), dot(weights, minus)
    check(min(p, m) < dot(weights, before) < max(p, m), "strict weighted choice")
    choice = "+" if p < m else "-"
    check(choice == {"Gram": "+", "boundary": "-"}[name], "weighted reversal")
    gaps = {"Gram": F(-831297249575125093427672717, 1904058165893040950162227200),
            "boundary": F(22500650362399707347, 207525870829232455680)}
    check(p - m == gaps[name], "signed weighted gap")
    print(name, "weighted choice", choice, "gap", abs(p-m))


def main():
    P, G, A, C = packed()
    values, refs = zip(*(reference(u) for u in rows))
    check(decode(P) == list(values), "(3)")
    for j in idx:
        check(decode(G[j]) == [evaluate(identity[j])[0] for evaluate in refs], "G")
    print(len(rows), "potentials and", d*len(rows), "gradient entries agree")
    T = [[identity[j][k] - R[0][j]*R[0][k] if j < 4 and k < 4 else 0
          for k in idx] for j in idx]
    replay("Gram", [apply(T, col) for col in zip(*T)], G, A, C, refs)
    b = [min(1, 4*(1-abs(x))) for x in z]
    replay("boundary", [[x*b[j] for x in identity[j]] for j in idx], G, A, C, refs)


if __name__ == "__main__":
    main()

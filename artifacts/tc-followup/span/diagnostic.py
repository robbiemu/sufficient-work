"""Conditional centered-direction certificates using archived full-gradient observations."""

from fractions import Fraction
from math import isqrt, lcm
from numbers import Integral
from operator import index


DEFAULT_TOLERANCE = Fraction(1, 1024)


def _fraction(value):
    if isinstance(value, Integral):
        return Fraction(int(value))
    ratio = getattr(value, "as_integer_ratio", None)
    if ratio is None:
        return Fraction(value)
    a, b = ratio()
    return Fraction(int(a), int(b))


def root_bound(x, *, upper):
    """Bound sqrt(x) on a dyadic grid using integer arithmetic."""
    bits = max(0, (x.denominator.bit_length()-x.numerator.bit_length()+1)//2)
    scale = 1 << (40+bits)
    numerator = x.numerator * scale**2
    denominator = x.denominator
    floor = isqrt(numerator // denominator)
    rounded = floor + int(upper and floor**2 * denominator != numerator)
    return Fraction(rounded, scale)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def matvec(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def quadratic(vector, matrix):
    return dot(vector, matvec(matrix, vector))


def psd_solver(matrix):
    """Return a solver on a principal basis of a PSD matrix, or None if indefinite."""
    dim = len(matrix)
    schur = [list(row) for row in matrix]
    basis = []
    for j in range(dim):
        pivot = schur[j][j]
        if pivot < 0 or (pivot == 0 and any(schur[j][j+1:])):
            return None
        if pivot == 0:
            continue
        basis.append(j)
        for k in range(j+1, dim):
            for m in range(j+1, dim):
                schur[k][m] -= schur[k][j] * schur[j][m] / pivot
    n = len(basis)
    inverse = [[matrix[i][j] for j in basis] + [int(i == j) for j in basis]
               for i in basis]
    for j in range(n):
        pivot = inverse[j][j]
        inverse[j] = [v / pivot for v in inverse[j]]
        for k in range(n):
            if j != k:
                scale = inverse[k][j]
                inverse[k] = [x - scale*y for x, y in zip(inverse[k], inverse[j])]

    def solve(dots):
        result = [Fraction()] * dim
        for j, row in zip(basis, inverse):
            result[j] = sum(row[n+t] * dots[k] for t, k in enumerate(basis))
        return tuple(result)

    return solve


def winners(values, n):
    entries = [index(i) for i in values]
    ids = set(entries)
    if len(entries) != len(ids) or not 0 < len(ids) < n or not ids <= set(range(n)):
        raise ValueError("expected unique zero-based winner IDs and 0 < k < 64")
    return ids


class _Panel:
    def check(self, head_winners, full_winners, *, with_bounds=False):
        """Test the two centered means of full gradients for supplied winner IDs."""
        n = 64
        head, full = winners(head_winners, n), winners(full_winners, n)
        k = len(head)
        if len(full) != k:
            raise ValueError("both selections must have equal cardinality")
        if not self.feasible:
            result = dict(single_raw=False, span_raw=False, span_residual=False)
            if with_bounds:
                result["squared_bounds"] = None
            return result

        # Both the sum and difference are scaled by n*k.
        coefficients = [n*(int(i in head) + int(i in full)) - 2*k for i in range(n)]
        delta = [(i, n if i in head else -n) for i in head ^ full]
        magnitude = [abs(x) for x in coefficients]
        sum_dots = matvec(self.dots_by_query, coefficients)
        sum_error = matvec(self.errors_by_query, magnitude)
        direction = matvec(self.fits_by_query, coefficients)

        # The squared projection bounds and the difference bounds all use the
        # same moment scale. Any positive multiple of a proposal works.
        single = max((Fraction(max(0, abs(d) - e)**2, den)
                      for d, e, den in zip(sum_dots, sum_error, self.axis_denominator)
                      if den > 0), default=Fraction())
        absolute = tuple(map(abs, direction))
        denom = quadratic(direction, self.gram) + quadratic(absolute, self.gram_error)
        span = single
        if denom > 0:
            lower = max(0, abs(dot(direction, sum_dots)) - dot(absolute, sum_error))
            span = max(single, Fraction(lower**2, denom))

        raw = sum(abs(z)*self.raw[i] for i, z in delta)**2 * self.length_to_moment
        residual = sum(abs(z)*self.residual[i] for i, z in delta)**2 * self.length_to_moment
        w = tuple(sum(z*row[i] for i, z in delta) for row in self.fits_by_query)
        d = tuple(sum(z*row[i] for i, z in delta) for row in self.dots_by_query)
        e = tuple(sum(abs(z)*row[i] for i, z in delta) for row in self.errors_by_query)
        aw = tuple(map(abs, w))
        correction = (2*self.fit_scale*(dot(w, d) + dot(aw, e)) - quadratic(w, self.gram)
                      + quadratic(aw, self.gram_error))
        residual += Fraction(correction, self.fit_scale**2)
        assert residual >= 0
        result = dict(single_raw=single > 9*raw, span_raw=span > 9*raw,
                      span_residual=span > 9*min(raw, residual))
        if with_bounds:
            unit = self.moment_scale*(n*k)**2
            result["squared_bounds"] = dict(sum_single_lower=single/unit, sum_span_lower=span/unit,
                                             difference_raw_upper=Fraction(raw, unit),
                                             difference_residual_upper=residual/unit)
        return result


def prepare(dots, squared_norms, gram, tolerance=DEFAULT_TOLERANCE):
    """Prepare a reusable 64-row, four-query panel. Inputs can be floats or rationals.

    Assumed radii around the observations are e*n[i], e*sqrt(n[i]*H[j,j])
    and e*sqrt(H[j,j]*H[k,k]). H is the symmetrized input. The feasible
    attribute records whether the diagonal-lift construction found a witness.
    When it cannot exhibit one, check() abstains on all requests.
    """
    d = [tuple(map(_fraction, row)) for row in dots]
    n = tuple(map(_fraction, squared_norms))
    g = [tuple(map(_fraction, row)) for row in gram]
    e = _fraction(tolerance)
    if len(d) != 64 or len(n) != 64 or len(g) != 4 or any(len(r) != 4 for r in d+g):
        raise ValueError("expected 64x4 dots, 64 squared row norms and a 4x4 Gram")
    if e < 0 or min(n) < 0 or any(g[j][j] < 0 for j in range(4)):
        raise ValueError("squared norms and tolerance must be nonnegative")
    h = [[(g[j][k] + g[k][j])/2 for k in range(4)] for j in range(4)]
    diagonal = [h[j][j] for j in range(4)]
    lifted = [[x + (e*diagonal[j] if j == k else 0) for k, x in enumerate(row)]
              for j, row in enumerate(h)]
    witness = psd_solver(lifted)
    panel = _Panel()
    panel.feasible = witness is not None
    if panel.feasible:
        for ni, di in zip(n, d):
            wi = witness(di)
            if matvec(lifted, wi) != di or dot(wi, di) > (1+e)*ni:
                panel.feasible = False
                break
    if not panel.feasible:
        return panel

    solve = psd_solver(h) or witness
    proposed = [solve(row) for row in d]
    small = max((w.denominator.bit_length()-abs(w.numerator).bit_length()
                 for row in proposed for w in row if w), default=0)
    panel.fit_scale = 1 << (32+max(0, small))
    fits = [tuple(round(w*panel.fit_scale) for w in row) for row in proposed]
    ge = [[e*root_bound(a*b, upper=True) for b in diagonal] for a in diagonal]
    de = [[e*root_bound(ni*b, upper=True) for b in diagonal] for ni in n]
    raw, residual = [], []
    for ni, di, err, integers in zip(n, d, de, fits):
        w = [Fraction(i, panel.fit_scale) for i in integers]
        aw = list(map(abs, w))
        upper = ((1+e)*ni - 2*dot(w, di) + quadratic(w, h)
                 + 2*dot(aw, err) + quadratic(aw, ge))
        assert upper >= 0
        raw.append(root_bound((1+e)*ni, upper=True))
        residual.append(root_bound(upper, upper=True))
    # Clear all moment denominators once. Per-request row sums then use integers.
    length_scale = lcm(*(x.denominator for x in raw + residual))
    panel.raw = [int(x*length_scale) for x in raw]
    panel.residual = [int(x*length_scale) for x in residual]
    scale = lcm(length_scale**2, *(x.denominator for table in (d, de, h, ge)
                                   for row in table for x in row))

    def scaled(table):
        return [tuple(x.numerator * (scale // x.denominator) for x in row) for row in table]

    panel.moment_scale = scale
    panel.length_to_moment = scale // length_scale**2
    panel.gram, panel.gram_error = scaled(h), scaled(ge)
    panel.axis_denominator = tuple(panel.gram[j][j] + panel.gram_error[j][j] for j in range(4))
    panel.dots_by_query = tuple(zip(*scaled(d)))
    panel.errors_by_query = tuple(zip(*scaled(de)))
    panel.fits_by_query = tuple(zip(*fits))
    return panel

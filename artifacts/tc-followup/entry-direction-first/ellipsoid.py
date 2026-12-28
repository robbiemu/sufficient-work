"""Upper bound on the longest possible hidden difference for a putative set.

All inputs use one integer Gram unit. Only paid candidate prefixes and the
entire query may be used. No guessed full score or length is supplied.
"""
from fractions import Fraction as F
from math import isqrt

Q = 1 << 28


def up(x):
    return -(-x.numerator//x.denominator)


def root(x):
    """Upper dyadic approximation to the square root."""
    assert x >= 0
    m = isqrt((x.numerator*Q**2)//x.denominator)
    return F(m+int(m*m*x.denominator != x.numerator*Q**2), Q)


def limit(square, dot, v, radii, t):
    """Gram units. Bound max squared norm for a sum of ellipsoids.

    Centers have already been added. Each deviation belongs to the same
    larger ellipsoid I - qq'/t with squared query length v.
    """
    assert t > v > 0 and radii and dot*dot <= square*v
    r = 4*sum(root(u) for u in radii)
    if not r:
        return up(square)
    major = t/(t-v)
    par = F(dot*dot, v)
    perp = square-par
    # Multiplier dual for the largest Euclidean norm. Any trial above the
    # pole gives an upper bound. Scale the bracket to the problem.
    rr = r*r
    if not par and rr*(major-1)**2 >= perp:
        return up(major*(rr+perp/(major-1)))
    if not perp:
        # Multiply before taking roots to preserve rational axial tangencies.
        return up((root(par)+4*sum(root(major*u) for u in radii))**2)
    lo = major
    hi = major+root((perp+major*par)/rr)
    for _ in range(24):
        mu = (lo+hi)/2
        if rr < perp/(mu-1)**2 + par*major/(mu-major)**2:
            lo = mu
        else:
            hi = mu
    assert hi > major
    return up(hi*(rr+perp/(hi-1)+par/(hi-major)))


def difference(s, f, h, depths, gram, dot, energy, t):
    """Squared norm bound for 4*sum(S minus F) beyond h.

    Inputs gram(i,j,k), dot(i,k) reject every unpurchased read.
    t is the signed-square threshold key of the first displaced full row.
    """
    coeff = {i: 4 for i in set(s)-set(f)}
    coeff.update({i: -4 for i in set(f)-set(s)})
    indices = list(coeff)
    final = len(energy)-1
    unknown = [i for i in indices if depths[i] < final]
    assert all(i in f and i not in s for i in unknown)
    center = sum(coeff[i]*coeff[j]*(gram(i, j, min(depths[i], depths[j]))-gram(i, j, h))
                 for i in indices for j in indices)
    assert center >= 0
    if not unknown:
        return center
    v = energy[-1]-energy[h]
    assert t > v > 0
    c = {}
    radii = []
    for i in unknown:
        b = depths[i]
        vi = energy[-1]-energy[b]
        a = dot(i, b)
        assert a > 0
        c[i] = F(-4*a, t-vi)
        rho = F(a*a, t-vi)-gram(i, i, b)
        assert rho >= 0
        radii.append(rho)
    def project(b):
        return sum(coeff[j]*(dot(j, depths[j])-dot(j, b)) for j in indices
                   if depths[j] > b)
    center += 2*sum(c[i]*project(depths[i]) for i in unknown)
    center += sum(c[i]*c[j]*(energy[-1]-energy[max(depths[i], depths[j])])
                  for i in unknown for j in unknown)
    axial = project(h) + sum(c[i]*(energy[-1]-energy[depths[i]]) for i in unknown)
    return limit(center, axial, v, radii, t)

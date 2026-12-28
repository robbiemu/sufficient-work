"""Rational witnesses for the centered cosine threshold 4/5.

Gram entries and squared bounds use one common integer scale. A trial
chosen by floating arithmetic can only release after an integer check.
No query scores or hidden data enter here.
"""
from math import isqrt, sqrt


def roof(r):
    a = isqrt(r)
    return a + int(a*a < r)


def free_test(xx, yy, xy, hh, w):
    """Minimize over every common displacement. w bounds switched lengths."""
    assert xx > 0 and yy > 0 and hh >= 0 and w >= 0
    d = hh if w == 0 else (roof(hh)+4*w)**2
    if 2*(10*xy-4*(xx+yy)) >= 9*d:
        return True
    if xy <= 0:
        return False
    # Concave scalar lower bound. Positive coefficient for .5 < p/q < 2.
    q = 1 << 25
    lo, hi = q//2, 2*q
    while lo+1 < hi:
        p = (lo+hi)//2
        a = 10*p*q-4*(p*p+q*q)
        if (10*xy*p*q-4*(xx*p*p+yy*q*q))*a >= 9*d*(p*q)**2:
            return True
        if (yy*q*q-xx*p*p)*a*a > 9*d*(p*q)**2*(p*p-q*q):
            lo = p
        else:
            hi = p
    return False


def form(h, a, b):
    return a*a*h[0]+b*b*h[1]+2*a*b*h[2]


def witness(vis, hid, lower, upper, w, p, q, t):
    """Exact Schur complement. s=p/q, multiplier=t/(pq)."""
    assert p > 0 and q > 0 and 0 <= lower <= upper and w >= 0
    a, b, c = -4*p*p, 5*p*q, -4*q*q
    ll, lr = a+b, b+c
    ml, mr = -a+3*b, -b+3*c
    A, B, D = ll+lr+t, -ml+3*mr, -ll+3*lr
    if A <= 0:
        return False
    x, y, z = (i+j for i, j in zip(vis, hid))
    r = upper if t >= 0 else lower
    h = (a*x+c*y+2*b*z-t*r*r+B*w*w)*A-form(hid, ll, lr)-D*D*w*w
    l2 = form(hid, A*ml-D*ll, A*mr-D*lr)
    assert B < 0 and l2 >= 0
    return h >= 0 and h*h >= 4*w*w*l2


def refine(vis, hid, L, R, W):
    """Try a bounded-common-sum witness after the unrestricted test.

    Concave inner search over the multiplier and outer search over scale.
    There is no conclusion if the proposed pair fails the integer check.
    """
    assert vis[0] > 0 and vis[1] > 0 and 0 <= L <= R and W >= 0
    x, y, z = (i+j for i, j in zip(vis, hid))
    if R == W == 0:
        return z >= 0 and 25*z*z >= 16*x*y
    # Normalize to avoid carrying the Gram scale into the search.
    size = max(x, y, R*R, W*W)
    X, Y, Z = x/size, y/size, z/size
    U, V, H = (i/size for i in hid)
    low, high = L*L/size, R*R/size
    w = sqrt(W*W/size)

    def trial(s):
        a, b, c = -4*s, 5., -4/s
        ll, lr = a+b, b+c
        ml, mr = -a+3*b, -b+3*c
        A, B, D = ll+lr, -ml+3*mr, -ll+3*lr
        C = a*X+c*Y+2*b*Z+B*w*w
        ell = ll*ll*U+lr*lr*V+2*ll*lr*H
        g = ell + D*D*w*w
        if W == 0:
            r2 = low if A > 0 and ell < A*A*low else high
            if A > 0 and A*A*low <= ell <= A*A*high:
                return C-ell/A, 0.
            t = sqrt(max(0., ell)/max(1e-32, r2))-A
            t = max(t, 1e-8-A)
            return C-t*r2-ell/(A+t), t
        def val(u):
            # u = A + t. Use the appropriate radius according to sign t.
            v, r = ml-D*ll/u, mr-D*lr/u
            return C-(u-A)*(high if u >= A else low)-g/u-2*w*sqrt(
                max(0., v*v*U+r*r*V+2*v*r*H))
        # Increase the upper bracket when the common radius is tiny.
        lo, hi = 1e-10, max(64., 4*sqrt(max(0., g)/max(high, 1e-32)))
        for _ in range(24):
            l, h = (lo*lo*hi)**(1/3), (lo*hi*hi)**(1/3)
            if val(l) < val(h):
                lo = l
            else:
                hi = h
        u = (lo+hi)/2
        return val(u), u-A

    def test(s, t):
        q = 1 << 24
        p = round(s*q)
        return witness(vis, hid, L, R, W, p, q, round(t*p*q))

    best = (-float('inf'), 1., 0.)
    def track(s):
        nonlocal best
        score, t = trial(s)
        if score > best[0]:
            best = score, s, t
        return score
    if track(1.) >= 0 and test(*best[1:]):
        return True
    lo, hi = 1/8, 8.
    for _ in range(26):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if track(a) < track(b):
            lo = a
        else:
            hi = b
    return test(*best[1:])

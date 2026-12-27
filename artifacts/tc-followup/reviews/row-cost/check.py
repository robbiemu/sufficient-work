"""Exact small examples for the independent row-cost audit."""

from fractions import Fraction as F


def interior():
    c, s, a = F(7, 25), F(24, 25), F(36, 25)
    x, z = F(24, 25), F(7, 25)
    y, w = c*x + s*z, s*x - c*z
    assert a*(1 + z) == 1 + w and 1 < a < 1 + s
    frame = ((c/(x*y), x, z), (w/(s*x), 0, 1), (z/(s*y), -s, c))
    assert all(0 < t < 1 and u*u + v*v == 1 for t, u, v in frame)
    assert sum(t*u*u for t, u, v in frame) == sum(t*v*v for t, u, v in frame) == 1
    assert sum(t*u*v for t, u, v in frame) == 0
    price = sum(t*(a*abs(u) + abs(c*u + s*v)) for t, u, v in frame)
    assert price == F(267, 100) < a + c + s == F(67, 25)
    assert a == F(6, 5)**2 and 1 + s == F(7, 5)**2
    assert a+c+s-price == (1 - s/(1+c))*(F(7, 5)-F(6, 5))**2
    print(f"Asymmetric relaxed price {price}, aligned price {a+c+s}")


def extra_row():
    c, s = F(15, 113), F(112, 113)
    x = y = F(2, 5)
    assert c*c + s*s == 1 and x*y > c and x+y < s
    t = (x*x + y*y - 2*c*x*y)/(s*s)
    assert t == F(113, 400)

    def slack(u):
        return (1+c+s)*(x+y-s*u) - x*x - y*y + s*s*u - 2*min(c, x*y)

    assert slack(1) == -F(2902, 319225) < 0 < slack(t) == F(90, 113)
    print(f"Extra row at mass {t} has raw slack {slack(1)}, corrected slack {slack(t)}")


def nested():
    c, s, t = F(12, 13), F(5, 13), F(1, 25)
    y2 = (1-t)*(1+c)/2
    x2 = y2 + t*s*s
    assert x2*y2 > c*c
    first = (x2 + y2 + s*(1+c) + 2*c)/(1+c+s)
    second = (t*s*s + s*(1+c)*t)/(1+c+s)
    weighted_x2 = y2 + 4*t*s*s
    assert (weighted_x2, y2) == (F(160, 169), F(156, 169))
    assert first + second == F(126, 65)
    assert 2*(weighted_x2 + y2) < (first + second)**2
    print(f"Nested row charge {first+second} exceeds the actual row cost")


def overlapping():
    a, b = F(24, 25), F(7, 25)
    c, s = a*a - b*b, 2*a*b
    assert a*a + b*b == 1 and c > s > 0
    assert (1+c*c)/2 > s*s/2
    assert ((1+c)/2, (1-c)/2) == (a*a, b*b)
    assert 2*(a+b-1) == F(12, 25) > c+s-1 == F(238, 625)
    print(f"Partial overlap has folded price {2*(a+b-1)}, move charge {c+s-1}")


if __name__ == "__main__":
    interior()
    extra_row()
    nested()
    overlapping()

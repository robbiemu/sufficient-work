"""Independent rational-power endpoint checks for the integer mantissa bank."""
from fractions import Fraction as F
from itertools import product
from math import ceil, floor

def le_exp(q, s):
    return q**s.denominator <= F(2)**s.numerator

def ge_exp(q, s):
    return q**s.denominator >= F(2)**s.numerator

def main():
    count, negative_floors, off_grid, ties, tight = 0, 0, 0, 0, 0
    for eps, R in product((F(1), F(2,3), F(1,4), F(2,17)), (2, 3)):
        t = ceil(8/eps)
        # Search the entire possible mantissa range, without a floating point log.
        b = []
        for j in range(t):
            target = t**t * 2**(j+1)
            mant = next(m for m in range(t,2*t+1) if m**t >= target)
            assert (mant-1)**t < target
            b.append(mant)
        r, Q = 2, 1
        m = ceil(2*Q*r*R*t)
        L = -r*Q*R
        A = [F(-Q)+F(2*Q*j,m) for j in range(m+1)]
        # Include exact grid centers and right endpoints, as well as half-mesh ties.
        queries = [(-F(7,13),F(3,7)), (F(1),F(-1)), (A[m//3],A[2*m//3]),
                   ((A[1]+A[2])/2, (A[-2]+A[-1])/2), (F(-1,11), F(3,8))]
        keys = [(F(R),F(R)), (-F(R),-F(R)), (F(3,7),-F(2,3)),
                (F(1,13),F(1,17)), (F(0),F(0)), (-F(11,7), F(7,6))]
        for x, k in product(queries, keys):
            a = tuple(min(A,key=lambda v: (abs(v-y),v)) for y in x)
            s = sum(h*v for h,v in zip(x,k))
            z = sum(h*v for h,v in zip(a,k))
            assert abs(z-s) <= F(1,2*t)
            l = floor(z)
            j = floor(t*(z-l))
            v = 2**(l-L) * b[j]
            assert isinstance(v,int) and v > 0
            u = (1+F(1,2*t)) * F(2)**L * v / t
            anchor_proxy = F(2)**L * v / t
            assert ge_exp(anchor_proxy,z)
            assert ge_exp(u,s) and le_exp(u/(1+eps),s)
            count += 1
            negative_floors += l < 0
            off_grid += tuple(x) != a
            ties += any(abs(h-v)==Q/F(m) for h,v in zip(x,a))
            tight += z.denominator == 1 and z == floor(z)
    assert negative_floors and off_grid and ties and tight
    print("rational-power proxy checks", count, "negative floors", negative_floors,
          "off-grid", off_grid, "boundary ties", ties, "integral anchor scores", tight)

if __name__ == "__main__":
    main()

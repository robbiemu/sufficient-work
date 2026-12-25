"""Optional bounded-height and repeated-rejection checks for review.py."""
from itertools import product
from math import prod
from review import F, audit, dot, heads, logits


def mul_linear(poly, root):
    result = [F(0)]*(len(poly)+1)
    for i, a in enumerate(poly):
        result[i+1] += a
        result[i] -= root*a
    return result


def eval_poly(poly, x):
    y = 0
    for a in reversed(poly):
        y = y*x+a
    return y


def repeat_case(n, labels):
    # Polynomial interpolation of one rejection witness throughout each interval.
    eta = F(1, 4096*n*n)
    weights = {}
    for i in labels:
        poly = [F(1)]
        for j in labels:
            if i != j:
                poly = mul_linear(poly, j+eta if j<i else j-eta)
        weights[i] = poly
    count = 0
    for w in (next(heads(n)), list(heads(n))[-1]):
        coeffs = [F(0)]*(len(labels)+1)
        for i, poly in weights.items():
            _, b, c = w[i-1]
            for k, value in enumerate(poly):
                coeffs[k] += value*b
                coeffs[k+1] += value*c
        for s, m in product(labels, range(-2, 3)):
            t = s + m*eta/2
            z = s*(t-s)
            vals = {i:eval_poly(poly,t) for i,poly in weights.items()}
            den = sum(vals.values())
            assert den != 0
            probs = {i:v/den for i,v in vals.items()}
            assert all(p>=0 for p in probs.values())
            assert all(probs[i]*abs(i-s) <= 8*eta for i in labels)
            val = (sum(vals[i]*w[i-1][0] for i in labels) +
                   s*eval_poly(coeffs,t))/den
            a = logits(w,s,z)
            assert val == sum(p*a[i] for i,p in probs.items())
            assert val > F(7,2)
            assert val >= a[s]-80*eta*n*n
            audit(w,s,z,False)
            count += 1
    return count


def bounded_case(n, a, bound):
    # A small fixed probe family with adaptive outcomes. All data are rational.
    w = next(heads(n))
    accepted = [1,3][:a]
    rejected = list(range(2,n+1,2))
    d = [len(rejected), n+len(rejected), 2*n][a]
    P = 1
    levels = 1 + bound*P*n*(n+2)
    k = 0
    while levels**(k+1) < (bound+1)**d:
        k += 1

    def basis(u):
        if a == 0:
            second = dict(zip(rejected, u, strict=True))
            return tuple(second.get(i,0) for i in range(1,n+1))+(0,)*n
        if a == 1:
            rem = dict(zip(rejected, u[n:], strict=True))
            third = tuple(rem.get(i,0) for i in range(1,n+1))
            return tuple(x-y for x,y in zip(u[:n],third,strict=True))+third
        return u

    def trace(rows):
        vals = []
        point = tuple(y for _,y,_ in rows)+tuple(z for _,_,z in rows)
        probes = []
        for j in range(k):
            shift = int(vals[-1])%3 if vals else 0
            row = tuple((i*i+j*i+shift)%3-1 for i in range(2*n))
            vals.append(dot(row,point))
            probes.append(row)
        return vals, probes

    _, matrix = trace(w)
    images = {}
    for u in product(range(bound+1), repeat=d):
        h = basis(u)
        key = tuple(dot(row,h) for row in matrix)
        if key in images:
            h = tuple(x-y for x,y in zip(h,images[key],strict=True))
            break
        images[key] = h
    else:
        raise AssertionError('no collision')
    assert any(h)

    def shift(s, i):
        return s*h[i-1]+s*s*h[n+i-1]

    for s, i in product(accepted, range(1,n+1)):
        if shift(s,i):
            coeff = (1 if shift(s,i)>0 else -1)*8*n*n
            break
    else:
        offset = n if a else 0
        s = max(rejected, key=lambda j:abs(h[offset+j-1]))
        assert shift(s,s)
        coeff = F(-3,shift(s,s))
    alt = [(x,y+coeff*h[i],z+coeff*h[n+i])
           for i,(x,y,z) in enumerate(w)]
    assert trace(alt) == trace(w)
    assert all(max(abs(v.numerator),v.denominator)<=32*n**4*bound
               for row in alt for v in row)
    audit(w,s,0,s%2)
    audit(alt,s,0,1-s%2)
    return k


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    count = sum(repeat_case(n, labels)
                for n in (2, 4, 8, 12, 16, 24, 32)
                for labels in (list(range(2,n+1,2)), list(range(2,n+1,4))))
    print('repeated_reject_queries', count)
    results = [bounded_case(n,a,m)
               for n in (3,4,5,6,7,8) for a in (0,1,2) for m in (1,2)]
    print('finite_height_collisions', len(results), 'max_probes', max(results))

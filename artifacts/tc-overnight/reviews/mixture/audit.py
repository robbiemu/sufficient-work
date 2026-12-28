"""Run with python3.11 -B /path/to/audit.py from artifacts/tc-overnight."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
sys.dont_write_bytecode = True
inputs = {
    "t/theory/mixture.md": "d31d5f369e6a0f393ab9914e362ba89cfcb70ee1ffb8ec4a2259f5df08e1ff42",
    "t/theory/mixture-cone.md": "fa5d0b721167b3b2415f69116fd9e3c43ba4536bd63faa377b16248066640fd2",
    "t/mixture.py": "4d897e2684b177b158ae83a3405e6a224377eb076fc2377a5b80c43b5a4fad75",
    "t/test_mixture.py": "abd4a941da409dbeebaa661279a887d9a1eff38de1b58cfb515f478665539bf0",
    "t/test_mixture.txt": "18a146953fc2d9022e97758d313ae9b64f932037c9fb23140cd93ea51246dc96",
    "plans/selection-supplement.md": "4eb3f140e59009a38cfe598f047efc6e5d7eac1cc0a13ee2ac9a44ce5fbeb1af",
}
for filename, digest in inputs.items():
    assert sha256(Path(filename).read_bytes()).hexdigest() == digest, filename
print("Pinned inputs verified", len(inputs))
sys.path.insert(0, str(Path("t").resolve()))
from mixture import Score, precheck, outcomes


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def mix(columns, weights):
    return tuple(dot(row, weights) for row in zip(*columns, strict=True))


def gram(*columns):
    return [[dot(x, y) for y in columns] for x in columns]


def key(q, v):
    num = dot(q, v)
    return F(num*abs(num), dot(v, v))


def sign(x):
    return (x > 0) - (x < 0)


def geometric(q, a, b):
    # Homogeneous coordinates of the query's orthogonal projection onto span(a,b).
    u = dot(q, a)*dot(b, b) - dot(q, b)*dot(a, b)
    v = dot(q, b)*dot(a, a) - dot(q, a)*dot(a, b)
    if not (u or v):
        return ("constant",)
    if u*v <= 0:
        return ("increasing" if v > u else "decreasing",)
    r = F(v, u+v)
    g = mix((a,b), (1-r, r))
    eta = F(dot(q, b)-dot(q, a), dot(q, g))
    return ("peak" if u > 0 else "valley", r, eta)


class Meter(Score):
    calls = []

    def compare(self, t, u):
        self.calls.append((t, u))
        return super().compare(t, u)


def check_side(s, n, k, expected):
    s.calls.clear()
    assert s.side(n, k) == expected, (s, n, k)
    assert len(s.calls) <= 2
    assert all(0 <= x <= 1 and (x*(n-1)).denominator == 1
               for pair in s.calls for x in pair)
    return len(s.calls)


def grid_checks():
    m = 10**18
    geometries = [((1,0,0), (0,1,0)), ((1,-3,0), (3,3,0)),
                  ((-1,-5,0), (4,5,0)), ((-3,1,2), (2,0,-5)),
                  ((m,1,0), (-m,1,0)), ((m,1,0), (m,-1,0))]
    calls, shapes, pairs, ties, zero, seen = Counter(), Counter(), 0, 0, 0, {}
    for a, b in geometries:
        d = mix((a,b), (-1,1))
        for q in (a, b, d, mix((a,b), (1,1)), mix((a,b), (-1,-1)),
                  (0,0,1), (1,0,1), (-1,0,1), (1,-3,1), (-4,2,1),
                  (m,1,1), (m,-1,1)):
            s = Meter.from_gram(gram(q,a,b))
            pred = geometric(q,a,b)
            assert pred == s.signature()
            shapes[pred[0]] += 1
            for n in (2,3,4,5,6,7,8,9,14,17,65):
                vs = [mix((a,b), (n-1-i, i)) for i in range(n)]
                scores = [key(q, v) for v in vs]
                order = sorted(range(n), key=lambda i: (-scores[i], i))
                assert order == s.order(n)
                if n <= 9:
                    relation = []
                    for i,j in combinations(range(n), 2):
                        cmp = sign(scores[i]-scores[j])
                        assert cmp == s.compare(F(i,n-1), F(j,n-1))
                        relation.append(cmp)
                        pairs += 1
                        ties += cmp == 0
                    assert seen.setdefault((pred,n),relation) == relation
                # Center directly in feature space, then project onto b-a.
                pop = mix(vs, [1]*n)
                selected = (0,0,0)
                for k,i in enumerate(order[:-1], 1):
                    selected = mix((selected,vs[i]), (1,1))
                    centered = mix((selected,pop), (n,-k))
                    expected = sign(dot(centered, d))
                    assert (expected == 0) == (not any(centered))
                    zero += expected == 0
                    calls[check_side(s,n,k,expected)] += 1
    print("Projection checks", sorted(shapes.items()))
    print("Direct pair checks", pairs, "ties", ties)
    print("Direct centered vectors", sum(calls.values()), "zero", zero,
          "calls per sign", sorted(calls.items()))
    for n in (10**30,10**30+1):
        for k in (1,2,n//2,n-1):
            for q, expected in (((1,1), -((n-k)%2)), ((-1,-1), -(k%2))):
                s = Meter.from_gram(gram(q,(1,0),(0,1)))
                check_side(s,n,k,expected)
    print("Symmetric large-grid parity checks", 16)
    # A zero crossing, a genuine cross-branch tie, and a perturbed tie.
    for sign_q in (-1,1):
        q = (sign_q,0)
        signatures = []
        for w in (1,3):
            s = Score.from_gram(gram(q,(-1,-w),(4,w)))
            signatures.append(s.signature())
            assert s.compare(F(2,5),F(4,5)) == 0
            assert s.compare(0,F(1,5)) == -sign_q
            z = Score.from_gram(gram(q,(-2,-w),(5,w)))
            assert s.signature()[:2] == z.signature()[:2] and s.signature() != z.signature()
            assert z.compare(F(2,5),F(4,5)) == -sign_q
        assert signatures[0] == signatures[1]
        assert signatures[0][1:] == (F(1,2),F(10,3))
    print("Cross-branch ties, sign changes and same-turn perturbations verified")


def weak(q, cols, samples):
    scores = [key(q, mix(cols, x)) for x in samples]
    ranks = {s:i for i,s in enumerate(sorted(set(scores)))}
    return [ranks[s] for s in scores]


def bank_checks():
    e1, e2, e3 = (1,0,0), (0,1,0), (0,0,1)
    plane = (e1,e2,(1,1,0),(1,2,0))
    basis = (e1,e2,e3,(1,1,1))
    samples = [x for x in product(range(5), repeat=4) if 0 < sum(x) <= 4]

    def test(label, q, cols, r, other, expected):
        a, b = weak(q,cols,samples), weak(r,other,samples)
        assert (a == b) == expected, label
        print(label, "agree" if expected else "differ", "classes", len(set(a)), len(set(b)))

    test("Constants with unequal kernels", e3, plane, e1,
         (e1,(2,0,0),(3,0,0),(4,0,0)), True)
    test("Constant vs nonconstant", e3, plane, e1, plane, False)
    test("Rank 2 nonproportional covectors", e1, plane, (2,1,0),
         ((2,1,0),(-1,3,0),(1,4,0),(0,7,0)), True)
    test("Rank 2 changed kernel", e1, plane, e1, plane[:2]+plane[2:][::-1], False)
    # Signed scores.  T=sI+t qq^T has T^2=s^2 I + (2st+2t^2) qq^T here.
    q = (1,-1,0)
    for s,t in ((1,1),(3,-1)):
        other = tuple(mix((v,q),(s,t*dot(q,v))) for v in basis)
        test(f"Rank 3 singular mu={2*s*t+2*t*t}", q,basis,q,other,True)
    test("Rank 3 changed kernel", e1,basis,e1,basis[:3]+((1,2,1),),False)
    test("Rank 3 negative scale", q,basis,(-1,1,0),basis,False)
    test("Rank 3 changed covector", e1,basis,e2,basis,False)
    stretched = tuple((a,b,2*c) for a,b,c in basis)
    test("Rank 3 anisotropic transverse metric", e1,basis,e1,stretched,False)
    x,y,z = (1,1,0,0), (1,0,1,0), (4,0,3,0)
    assert weak(e1,basis,(x,y,z)) == [0,0,1]
    assert weak(e1,stretched,(x,y,z)) == [2,0,1]
    axes = tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    q = (1,-1,1,-1)
    transformed = tuple(mix((v,q),(1,dot(q,v))) for v in axes)
    test("Rank 4 signed scores",q,axes,q,transformed,True)
    print("Each bank sampled at",len(samples),"nonzero coefficient vectors. Tie and reversal verified.")


def boundaries():
    a,b = (1,0,0), (0,1,0)
    for g in (gram(a,a,a), gram(a,a,(2,0,0)), gram(a,a,(-1,0,0)),
              gram(a,(0,0,0),b), gram((0,0,0),a,b),
              [[1,1,1],[1,1,0],[1,0,1]], [[1,1,0],[0,1,0],[0,0,1]]):
        try:
            Score.from_gram(g)
        except ValueError:
            continue
        raise AssertionError(g)
    print("Invalid or out-of-domain Grams rejected", 7)
    s = Score.from_gram(gram((1,1,0),a,b))
    shifted = Score.from_gram(gram((1000001,1000000,0),a,b))
    gate = precheck(s,shifted)
    result = outcomes(s,shifted,gate)
    assert not gate["certify_order"] and result["exact_order"] and result["tau"] == 1
    assert s.compare(0,1) == 0 and shifted.compare(0,1) > 0
    print("65-point tie split with same stable order and tau=1 verified")
    exact = Score.from_gram(gram((2,1,0),a,b))
    assert exact.signature() == ("peak", F(1,3), F(-3,5))
    print("from_gram signature", exact.signature())
    print("Direct integer constructor outside Fraction field types", Score(2,-1,1,-1,2).signature())


if __name__ == "__main__":
    grid_checks()
    bank_checks()
    boundaries()

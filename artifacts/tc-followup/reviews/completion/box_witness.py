"""An interior-box adverse completion for openbook3-text, attention singleton."""
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
SELECTION = ROOT / "artifacts/tc-followup/selection"
GRAM = SELECTION / "grams/openbook3-text.json.gz"


def det(a):
    if not a:
        return F(1)
    return sum((-1)**j * entry * det([row[:j]+row[j+1:] for row in a[1:]])
               for j, entry in enumerate(a[0]))


def floor_root(x):
    return isqrt(x.numerator//x.denominator)


def roots(x, unit):
    lower = floor_root(x*unit**2)
    upper = lower + (F(lower,unit)**2 < x)
    assert F(lower,unit)**2 <= x <= F(upper,unit)**2
    return F(lower,unit), F(upper,unit)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def matrix_entry(groups, i, j):
    if i > j:
        i, j = j, i
    index = 68*i - i*(i+1)//2 + j
    value = 0.
    for group in groups:
        value += group[index]
    return F(value)


def ranking(dots, norms):
    keys = [d*abs(d)/n for d, n in zip(dots, norms, strict=True)]
    assert len(set(keys)) == 64
    return sorted(range(64), key=lambda i: (-keys[i], i))


def main():
    data = GRAM.read_bytes()
    manifest = (SELECTION/"primary.sha256").read_text().splitlines()
    assert f"{sha256(data).hexdigest()}  {GRAM.relative_to(ROOT)}" in manifest
    raw = json.loads(gzip.decompress(data))
    assert raw["key"] == "openbook3" and raw["loss"] == "text" and raw["ids"] == list(range(68))
    groups = raw["grams"]
    proxy = [g for g, name in zip(groups, raw["groups"], strict=True)
             if name in ("head","attn4","attn5")]
    assert len(proxy) == 3
    norms = [matrix_entry(groups,i,i) for i in range(64)]
    dots = [[matrix_entry(groups,i,64+j) for j in range(4)] for i in range(64)]
    H = [[matrix_entry(groups,64+i,64+j) for j in range(4)] for i in range(4)]
    S = set(ranking([matrix_entry(proxy,i,64) for i in range(64)],
                    [matrix_entry(proxy,i,i) for i in range(64)])[:16])
    full_order = ranking([row[0] for row in dots], norms)
    Fset = set(full_order[:16])
    assert S-Fset == {62} and Fset-S == {2}

    # The first and third columns move by whole integers inside three quarters of their radii.
    radius = F(3,4)*F(1,1024)
    extended = [row[:] for row in dots]
    for i in range(64):
        for j in (0,2):
            cap2 = radius**2 * norms[i]*H[j][j]
            step = floor_root(cap2)
            assert step**2 <= cap2 < (step+1)**2
            extended[i][j] += -step if i in S|Fset else step
    assert full_order == ranking([row[0] for row in extended], norms)

    for k in range(1,5):
        assert det([row[:k] for row in H[:k]]) > 0
    determinant = det(H)
    adj = [[(-1)**(i+j)*det([row[:i]+row[i+1:] for index, row in enumerate(H) if index != j])
            for j in range(4)] for i in range(4)]
    inverse = [[t/determinant for t in row] for row in adj]

    def projection(a, b):
        return dot(a,[dot(row,b) for row in inverse])

    residual2 = [norms[i]-projection(row,row) for i, row in enumerate(extended)]
    assert min(residual2) > 92647
    lengths = [roots(x,2**50) for x in residual2]
    c = [F(3,4) if i in S else F(-1,4) for i in range(64)]
    d = [F(3,4) if i in Fset else F(-1,4) for i in range(64)]
    common = [i for i in range(64) if c[i] == d[i]]
    total_lo = sum(abs(c[i])*lengths[i][0] for i in common)
    polygon_lo = max([F(0)]+[abs(c[i])*sum(lengths[i])-total_lo for i in common])
    h = 116
    assert polygon_lo == 0 and total_lo > 26874 > h
    # Perpendicular to the bank, take row 62 along +e1, row 2 along -e1,
    # and the weighted sum of the 62 remaining planar rows along +116 e1.
    v0, v1 = lengths[62]
    w0, w1 = lengths[2]
    left = (h+(3*v0+w0)/4, h+(3*v1+w1)/4)
    right = (h-(v1+3*w1)/4, h-(v0+3*w0)/4)
    assert left[0] > 0 and right[1] < 0
    p = [dot(c, col) for col in zip(*extended, strict=True)]
    q = [dot(d, col) for col in zip(*extended, strict=True)]
    x_min = projection(p,p) + left[0]**2
    y_min = projection(q,q) + right[1]**2
    z_max = projection(p,q) + left[0]*right[1]
    assert z_max > 0 and min(x_min,y_min) > 0
    cosine_hi = roots(z_max**2/(x_min*y_min),10**9)[1]
    assert cosine_hi == F(799455639,10**9) < F(4,5)
    print("openbook3-text-attention-single, 64/64 full ranks preserved, no score ties")
    print("squared candidate norms and 4x4 query Gram fixed, dot columns 0 and 2 perturbed")
    print("each displacement <= 3/4 of its contracted radius, all residual squared norms > 92647")
    print("S-only row 62, F-only row 2, common polygon covers [0,26874], chosen length 116")
    print("outward cosine upper bound", cosine_hi, "< 4/5")


if __name__ == "__main__":
    assert __debug__
    main()

"""No scale inferred from missing dots. Supply exactly one dyadic observation at a time."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import gzip
import json

import common as cp

HERE = Path(__file__).resolve().parent
BASE = "208c6c9ddfe93f6258313f2f53ab9c472ac1f82ef403e41606df0e060ee89cbb"
UNIT = 1<<64


def input_integer(value):
    x = value*UNIT
    if x.denominator!=1:
        raise ArithmeticError("cannot represent observed value on this grid")
    return x.numerator


def screen(a,b,read,counter):
    # This is the complete service side. Only a,b and the callback are inputs.
    diag = [input_integer(read(i,i)) for i in range(64)]
    dots = [[input_integer(read(i,j)) for j in range(64,68)] for i in range(64)]
    bottom = [[None]*4 for _ in range(4)]
    for i,j in combinations_with_replacement(range(4),2):
        bottom[i][j] = bottom[j][i] = input_integer(read(64+i,64+j))
    paid = cp.Paid(diag,dots+bottom)
    def probe(i,already):
        return [input_integer(read(i,j)) for j in already]
    return cp.policy(paid,a,b,probe,counter)


def panel(i,source):
    # Test fixture for the exact source, with no shared denominator.
    raw = (HERE.parent/f"selection/qwen/final-{i:02}.json.gz").read_bytes()
    assert sha256(raw).hexdigest()==source
    parts = json.loads(gzip.decompress(raw))["grams"]
    values = {}
    for pair,column in zip(combinations_with_replacement(range(68),2),
                           zip(*parts,strict=True),strict=True):
        x = 0.
        for item in column:
            x += item
        values[pair] = F(x)
    return values


def main():
    checks = Counter()
    total = Counter()
    raw = (HERE/"common.json").read_bytes()
    assert sha256(raw).hexdigest()==BASE
    aux = (HERE/"switch.json").read_bytes()
    assert sha256(aux).hexdigest()==cp.SOURCE
    for v,g in zip(json.loads(raw)["panels"],json.loads(aux)["panels"],strict=True):
        i = v["idx"]
        assert i==g["idx"]
        if not v["rows"]:
            continue
        mat = panel(i,g["sha256"])
        paid = {(i,j) for i,j in mat if i==j or j>=64}
        assert len(paid)==330
        digits = lambda keys:max(mat[key].denominator.bit_length()-1 for key in keys)
        total["panels"] += 1
        total["scale_mismatch"] += int(digits(mat)>digits(paid))
        for item in v["rows"]:
            a,b = item["a"],item["b"]
            requested = cp.r.ids(a^b)+item["order"][:len(item["chain"])-1]
            expect = [(min(j,k),max(j,k)) for p,j in enumerate(requested) for k in requested[:p]]
            seen = set()
            def gated(j,k):
                key = min(j,k),max(j,k)
                if len(seen)<330:
                    assert key in paid
                else:
                    assert key==expect[len(seen)-330]
                assert key not in seen
                seen.add(key)
                return mat[key]
            out = screen(a,b,gated,checks)
            assert out["probes"]==requested and out["chain"]==item["chain"]
            assert out["order"]==item["order"] and out["total"]==item["charged"]
            assert seen==paid|set(combinations(sorted(requested),2))
            total["requests"] += 1
            total["rows"] += len(requested)
            total["contractions"] += len(expect)
            total["tests"] += len(out["chain"])
    assert total["requests"]==648
    print(dict(total))
    print("fixed denominator 2^64",dict(checks))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()

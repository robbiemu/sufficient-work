"""Check two archived requests from their raw score and measured Gram tables."""
from fractions import Fraction as F
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, sqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
X = HERE.parents[1]
SPAN = X/"span"
OLD = X.parent/"tc-overnight"/"t"
sys.path.insert(0, str(SPAN))
import polytope
import regions


def digest(blob):
    return sha256(blob).hexdigest()


def sample_receipts():
    # Aggregate digest of the two original region and two critical samples.
    expected = "14627df44f9a72bac2235ec1edf8dd95403a663e51c7dea40f57af1df93bc956"
    def strip(path):
        if path.suffix == ".gz":
            z = json.loads(gzip.decompress(path.read_bytes()))
            del z["elapsed"]
            for d in z["regions"].values():
                del d["elapsed"]
        else:
            z = json.loads(path.read_bytes())
            del z["seconds"]
        return z

    def run(name, pattern):
        with TemporaryDirectory(dir=HERE) as tmp:
            subprocess.run([sys.executable, "-B", SPAN/(name+".py"), X/"selection/qwen",
                            tmp, "0", "2"], check=True, stdout=subprocess.DEVNULL)
            return [strip(Path(tmp)/pattern.format(i)) for i in range(2)]
    reg = run("regions", "region-{:02}.json.gz")
    assert reg == run("regions_checked", "region-{:02}.json.gz")
    sharp = run("critical", "critical-{:02}.json")
    actual = digest(json.dumps(reg+sharp, sort_keys=True, separators=(",",":")).encode())
    assert expected == actual
    print("Replayed non-clock fields SHA-256", actual)
    return zip(reg,sharp)


def score_keys(i, data):
    panel = (OLD/f"panels/final-{i:02}.json").read_bytes()
    four = (OLD/f"four/four-{i:02}.json").read_bytes()
    p, f = map(json.loads, (panel,four))
    assert digest(panel) == data["source"] == f["canonical"] and digest(four) == data["four"]
    assert p["idx"] == f["idx"] == data["idx"] == i
    assert p["subject"] == f["subject"] == data["subject"]
    for mode,table in zip(("head","full"), data["tables"], strict=True):
        keys = [[F(t/sqrt(r[0])) for t in row[1:]]
                for r,row in zip(p[mode]["rows"],f["dots"][mode],strict=True)]
        scale = max(t.denominator for r in keys for t in r)
        assert [[t*scale for t in r] for r in keys] == table
    return data["tables"]


def gram_test(i, data, pin):
    path = X/f"selection/qwen/final-{i:02}.json.gz"
    wire = path.read_bytes()
    assert digest(wire) == pin
    rec = json.loads(gzip.decompress(wire))
    plan = json.loads((X/"plans/qwen-pins.json").read_bytes())
    assert rec["code"]["qwen.py"] == digest((X/"selection/qwen.py").read_bytes())
    assert rec["code"]["qwen-pins.json"] == digest((X/"plans/qwen-pins.json").read_bytes())
    assert rec["subject"] == data["subject"] and rec["idx"] == i
    assert rec["ids"] == plan["training"][i] and rec["validation"] == plan["four"][i]
    assert rec["groups"] == ["readout","input","cross","small"] + [
        part+str(j) for j in range(24) for part in ("attention","mlp")]
    assert len(rec["grams"]) == 52
    # Sum the stored components in binary64 order, then work on exact dyadics.
    packed = [0.]*2346
    for block in rec["grams"]:
        packed = [x+y for x,y in zip(packed,block,strict=True)]
    scale = max(x.as_integer_ratio()[1] for x in packed)
    m = [[0]*68 for _ in range(68)]
    idx = 0
    for a in range(68):
        for b in range(a,68):
            m[a][b] = m[b][a] = int(F(packed[idx])*scale)
            idx += 1
    matrix,unit = regions.paid.positive(regions.read(path)[1].sum(0))
    assert m == matrix.tolist() and unit == scale
    production = regions.evaluator(matrix[:64,:64].tolist())

    @cache
    def moment(a,b):
        v,w = [[3 if bits & (1<<j) else -1 for j in range(64)] for bits in (a,b)]
        assert sum(v) == sum(w) == 0
        return sum(v[j]*m[j][l]*w[l] for j in range(64) for l in range(64))

    @cache
    def measure(pair):
        a,b = pair
        x,y,z = moment(a,a),moment(b,b),moment(a,b)
        assert x > 0 and y > 0 and z*z <= x*y
        result = z >= 0 and 25*z*z >= 16*x*y, z/sqrt(x*y)
        assert result == production(pair)
        return result
    return measure, scale


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def winners(tables,p):
    return tuple(sum(1<<i for i in sorted(range(64),key=lambda i:(-dot(t[i],p),i))[:16])
                 for t in tables)


def contains(tables,p,pair,closed):
    """At a limit allow arbitrary tie priority. At included points enforce ID order."""
    for t,mask in zip(tables,pair):
        assert 0 <= mask < 1<<64 and mask.bit_count() == 16
        scores = [(dot(row,p),-i if closed else 0) for i,row in enumerate(t)]
        assert min(s for j,s in enumerate(scores) if mask>>j & 1) >= max(
            s for j,s in enumerate(scores) if not (mask>>j & 1))


def segment(tables,a,b,pair,include_a,include_b):
    assert min(a+b) >= 0 and min(sum(a),sum(b)) > 0
    contains(tables,a,pair,include_a)
    contains(tables,b,pair,include_b)
    contains(tables,[x+y for x,y in zip(a,b)],pair,True)


def rays(tables,data,measure,sharp):
    moves = []
    for j,path in enumerate(data["paths"]):
        def at(t):
            return [t.denominator-t.numerator+4*t.numerator*(j==i) for i in range(4)]
        runs = [(F(t),after,tuple(pair)) for t,after,pair in path]
        assert runs[0][:2] == (F(0),False)
        assert runs[0][2] == tuple(data["sets"][4:6])
        if j == 0:
            assert runs[-1][2] == tuple(data["sets"][1:3])
        for (t,side,pair),(s,end,_) in zip(runs,runs[1:]+[(F(1),True,None)]):
            assert (t,side) < (s,end)
            segment(tables,at(t),at(s),pair,not side,end)
            moves.append((t,side,j,pair,*measure(pair)))
    bad = min((v[:4] for v in moves if not v[4]), default=None)
    r = sharp["ray"]
    assert bad == ((F(r["radius"]),not r["hit"],r["ray"],tuple(r["masks"])) if r else None)
    return moves


def radius(p):
    return 1-F(4*min(p),sum(p))


@cache
def intersection(a,b,c):
    # Cofactors span the nullspace of three independent active planes.
    def det(i,j,k):
        return (a[i]*(b[j]*c[k]-c[j]*b[k]) + a[j]*(b[k]*c[i]-c[k]*b[i])
                + a[k]*(b[i]*c[j]-c[i]*b[j]))
    p = (det(1,2,3),-det(0,2,3),det(0,1,3),-det(0,1,2))
    if max(p) <= 0:
        p = tuple(-x for x in p)
    if min(p) >= 0 and max(p) > 0:
        return tuple(x//gcd(*p) for x in p)


def inhabited(points,strict):
    return points and all(any(dot(a,p) > 0 for p in points) for a in strict)


def verify_tree(tables,r,tree,measure):
    """Take only the proposed tests. Rebuild every node from its halfspaces."""
    it = iter(tree)
    pairs = set()
    leaves = 0
    def visit(rows,strict):
        nonlocal leaves
        pts = {p for abc in combinations(rows,3) if (p := intersection(*abc))
               and all(dot(h,p) >= 0 for h in rows)}
        if not inhabited(pts,strict):
            return
        word = next(it)
        if word:
            m,i = divmod(word-1,4096)
            i,j = divmod(i,64)
            assert i < j
            a = tuple(x-y for x,y in zip(tables[m][i],tables[m][j]))
            rev = tuple(-x for x in a)
            visit(rows+[a],strict)
            visit(rows+[rev],strict+[rev])
            return
        leaves += 1
        pair = winners(tables,tuple(map(sum,zip(*pts))))
        pairs.add(pair)
        assert measure(pair)[0]
        ties = {}
        for p in pts:
            for m,(table,mask) in enumerate(zip(tables,pair)):
                v = [dot(row,p) for row in table]
                x = min(v[i] for i in range(64) if mask>>i & 1)
                y = max(v[i] for i in range(64) if not mask>>i & 1)
                assert x >= y
                if x == y:
                    for i in range(64):
                        if v[i] == x and mask>>i & 1:
                            for j in range(i):
                                if v[j] == x and not mask>>j & 1:
                                    ties.setdefault((m,i,j),[]).append(p)
        assert all(not inhabited(face,strict) for face in ties.values())

    visit([tuple(4*r.denominator*(i==j)-r.denominator+r.numerator for j in range(4))
           for i in range(4)], [])
    assert next(it,None) is None and pairs
    return leaves, pairs


def main():
    records = json.loads((SPAN/"rays.json").read_bytes())
    scores = paths = balls = leaves = direct = witness = 0
    for i,(reg,sharp) in enumerate(sample_receipts()):
        data = records[i]
        tables = score_keys(i,data)
        assert reg["sha256"] == sharp["sha256"]
        measure,scale = gram_test(i,data,reg["sha256"])
        assert scale == reg["scale"]
        moves = rays(tables,data,measure,sharp)
        paths += len(moves)
        for key,z in reg["regions"].items():
            r = F(key)
            active = [v for v in moves if v[:2] <= (r,False)]
            assert z["ray"] == all(v[4] for v in active)
            assert z["ray_low"] == min(v[5] for v in active)
            masks,p = z["arg"]
            assert winners(tables,p) == tuple(masks) and radius(p) <= r
            assert measure(tuple(masks)) == (z["status"] == "complete", z["low"])
            if z["status"] == "complete":
                n,pairs = verify_tree(tables,r,z["tree"],measure)
                assert n == z["leaves"] and len(pairs) == z["pairs"]
                assert digest(str(sorted(pairs)).encode()) == z["digest"]
                assert min(measure(pair)[1] for pair in pairs) == z["low"]
                leaves += n
                balls += 1
            else:
                assert z["status"] == "witness"
                witness += 1
        if i == 0:
            p = (34,26,31,34)
            z = reg["regions"]["1/4"]
            assert radius(p) == F(21,125) and z["ray"] and abs(z["ray_low"]-0.827) < 0.001
            assert winners(tables,p) == tuple(z["arg"][0]) and abs(z["low"]-0.749985) < 1e-6

        assert sharp["status"] == "complete"
        w,r = sharp["witness"],F(sharp["radius"])
        assert not w["hit"] and w["limit_good"]
        a,b,pair = w["limit"],w["inside"],tuple(w["masks"])
        assert radius(a) == r < radius(b) == F(w["interior_radius"])
        segment(tables,a,b,pair,False,True)
        assert measure(pair) == (False,w["cos"])
        # Recheck the complete closed sharp ball, with no sectors or heap.
        z = polytope.walk(tables,r,16,lambda pair,p: True,lambda: None,4000)
        assert z["status"] == "complete"
        n,pairs = verify_tree(tables,r,z["tree"],measure)
        assert n == z["leaves"] and winners(tables,a) in pairs
        direct += n
        scores += measure.cache_info().currsize
    print("Archived ray runs and distinct measured pairs checked across all tests", paths, scores)
    print("Fixed closed balls, passing leaves, failing witnesses", balls, leaves, witness)
    print("Closed sharp balls and verified leaves", 2, direct)
    print("Both limits pass and both approaching segments fail up to the limit")


if __name__ == "__main__":
    assert __debug__
    main()

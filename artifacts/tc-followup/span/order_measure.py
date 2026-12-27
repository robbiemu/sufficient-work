"""Compare the earlier box answers with the actual numerical full order and update."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
import gzip
import json
import sys
import rerank as r

X = r.ROOT.parent
sys.path.insert(0,str(X/"reviews/qwen-angles"))
import moments

RESULT = "8d378e7c563e37a0e894ac5eb43a73517e089ce24e7ee2717d7b8db7caa42985"


def matrix(z,groups):
    j = z["idx"]
    ref = json.loads((r.ROOT/f"regions/critical-{j:02}.json").read_bytes())
    wire = (X/f"selection/qwen/final-{j:02}.json.gz").read_bytes()
    assert ref["sha256"]==sha256(wire).hexdigest()
    data = json.loads(gzip.decompress(wire))
    assert data["subject"]==z["subject"] and data["idx"]==j
    assert len(data["grams"])==52 and data["groups"][:4]==["readout","input","cross","small"]
    mat = [[0.]*68 for _ in range(68)]
    for (i,j),v in zip(combinations_with_replacement(range(68),2),
                       zip(*data["grams"],strict=True),strict=True):
        total = 0.
        for entry in v:
            total += entry
        mat[j][i] = mat[i][j] = total
    gram,scale,partition = moments.certify(mat)
    assert all(F(x)==F(y,scale) for u,v in zip(mat,gram) for x,y in zip(u,v))
    assert [c for c in partition if len(c)>1]==groups
    old = r.originals(z)
    for i,j in combinations_with_replacement(range(68),2):
        if i==j or j>=64:
            a = (old.n[i] if i==j else old.d[i][j-64]) if i<64 else old.g[i-64][j-64]
            d = lambda t: old.n[t] if t<64 else old.g[t-64][t-64]
            assert r.inside(a,F(mat[i][j]),d(i),d(j))
    return gram,ref["sha256"]


def measure(z,groups):
    gram,source = matrix(z,groups)
    angle = moments.moments(gram)
    out = []
    for p in r.MIXES:
        head = r.rank([r.dot(row,p) for row in z["tables"][0]])
        vals = []
        for i in range(64):
            a = r.dot(gram[i][64:],p)
            vals.append(F(a*abs(a),gram[i][i]))
        full = r.rank(vals)
        A,B = r.mask(head),r.mask(full)
        hits = (A&B).bit_count()
        d = r.inversions(head,full)
        cosine,passes = moments.angle(*angle(A,B))
        raw,raw_pass = moments.angle(*angle(A,B,False))
        out.append(dict(head=head,full=full,p=list(p),hits=hits,inversions=d,distinct=len(set(vals)),
                        cosine=round(cosine,10),raw=round(raw,10),raw_pass=raw_pass,
                        scored=dict(kendall=d<=504,recall=hits>=12,exact=A==B,direction=passes)))
    return dict(idx=z["idx"],subject=z["subject"],sha256=source,requests=out)


def compare(results,obs):
    assert results["idx"]==obs["idx"] and results["subject"]==obs["subject"]
    for row,trial in zip(results["requests"],obs["requests"],strict=True):
        assert row["head"]==trial["head"] and row["p"]==trial["p"]
        choices = [x for x in row["results"] if x["full"]==r.mask(trial["full"])]
        [w] = choices
        assert w["hits"]==trial["hits"] and w["minimum"]<=trial["inversions"]<=w["maximum"]
        assert all(not v or trial["scored"][k] for k,v in row["outcomes"].items())


def main():
    wire = (r.ROOT/"order-range.json").read_bytes()
    assert sha256(wire).hexdigest()==RESULT
    z = json.loads(wire)
    assert z["measurements"]==r.PIN and z["classes"]==r.REPEAT
    rows = [measure(t,g) for t,g in r.cases()]
    for t in z["unrestricted"]+z["adjusted"]:
        compare(t,rows[t["idx"]])
    out = (json.dumps(rows,sort_keys=True,separators=(",",":"))+"\n").encode()
    if sys.argv[1:]==["--save"]:
        with (r.ROOT/"order-measured.json").open("xb") as f:
            f.write(out)
    else:
        assert len(sys.argv)==1 and (r.ROOT/"order-measured.json").read_bytes()==out
    print(len(out),sha256(out).hexdigest())
    for j in range(5):
        vals = [w["requests"][j] for w in rows]
        print(j,*(sum(t["scored"][g] for t in vals) for g in r.GOALS),
              "raw",sum(t["raw_pass"] for t in vals),
              "full ties",sum(t["distinct"]<64 for t in vals))
    for t in rows:
        for j,value in enumerate(t["requests"]):
            if not all(value["scored"][g] for g in ("kendall","recall","direction")):
                print("miss",t["idx"],t["subject"],j,value["inversions"],
                      value["hits"],value["cosine"],value["raw"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()

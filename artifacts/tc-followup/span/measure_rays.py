"""Exact comparison on the fresh numerical Qwen Grams at the saved memberships."""
from collections import Counter
from fractions import Fraction as F
from math import sqrt
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"selection"))
import paid
from evaluate import poll
import screen

PIN = "b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"
EPS = F(1, 1024)


def ids(mask):
    return [i for i in range(64) if (mask >> i) & 1]


def moments(mat, a, b, center):
    v = [[4*int((val>>i)&1)-int(center) for i in range(64)] for val in (a,b)]
    x, y, z = paid.moments(*mat, [[F(w,4) for w in row] for row in v])
    return x/256, y/256, z/256


def report(terms):
    x, y, z = terms
    assert min(x,y) > 0 and z*z <= x*y
    return float(z)/sqrt(float(x*y)), z >= 0 and 25*z*z >= 16*x*y


def sym(mat):
    return [[(F(x)+F(mat[j][i]))/2 for j, x in enumerate(row)] for i, row in enumerate(mat)]


def uncertainty(record, mode, g):
    ref = record["n"][mode]
    h = sym(record["H"][mode])
    q, d = record["d"][mode], g[:64,64:]
    ref = list(map(F, ref))
    a = max(abs(F(g[i,i])-x)/x for i,x in enumerate(ref))
    b = max((F(d[i,k])-F(q[i][k]))**2/(ref[i]*h[k][k]) for i in range(64) for k in range(4))
    c = max((F(g[i+64,j+64])-h[i][j])**2/(h[i][i]*h[j][j]) for i in range(4) for j in range(4))
    return dict(rows=float(a), dots=sqrt(float(b)), bank=sqrt(float(c)),
                tested=64+256+10, fits=max(a*a,b,c) <= EPS**2)


def archive_gram(record, mat):
    gram = sym(record["gram"])
    s = [ids(mask) for mask in record["sets"]]
    assert s[0] == list(range(64))
    m, scale = mat
    errors = []
    for i, a in enumerate(s):
        for j, b in enumerate(s):
            v = F(sum(m[r,c] for r in a for c in b), scale*len(a)*len(b))
            assert gram[i][i] > 0 and gram[j][j] > 0
            errors.append((v-gram[i][j])**2/(gram[i][i]*gram[j][j]))
    def centered(i, j):
        return gram[i][j]+gram[0][0]-gram[i][0]-gram[0][j]
    x, y, z = centered(4,4), centered(5,5), centered(4,5)
    actual = moments(mat, *record["sets"][4:6], True)
    a, b, c = [abs(v-w)/unit for v,w,unit in zip(actual,(x,y,z),(x,y,(x+y)/2))]
    return dict(means=sqrt(float(max(errors))), anchor=[float(t) for t in (a,b,c)],
                fits=max(a,b,c) <= EPS, means_fit=max(errors) <= EPS**2)


def read(path):
    data = path.read_bytes()
    z = json.loads(gzip.decompress(data))
    names = ["readout","input","cross","small"]+[
        f"{part}{j}" for j in range(24) for part in ("attention","mlp")]
    assert names == z["groups"]
    ix = np.triu_indices(68)
    g = np.empty((52,68,68))
    g[:, *ix] = g[:, ix[1], ix[0]] = z["grams"]
    assert np.isfinite(g).all()
    return z, g, sha256(data).hexdigest()


def compare(record, path):
    tic = perf_counter()
    rec, g, digest = read(path)
    i = record["idx"]
    assert i == rec["idx"] and record["subject"] == rec["subject"]
    masks = record["sets"]
    full = g.sum(0)
    table = paid.positive(full)
    score = {}
    errors = {}
    for mode, a in (("head",g[0]),("full",full)):
        errors[mode] = uncertainty(record,mode,a)
        m = paid.positive(a)[0] if mode == "head" else table[0]
        for j, q in enumerate(["single", "average"]):
            k = (4 if j else 1)+int(mode == "full")
            ids0 = paid.order_exact(m,q)
            score[mode+"-"+q] = dict(reference=ids0[:16], archived=ids(masks[k]),
                  agreement=len(set(ids0[:16]) & set(ids(masks[k]))))
    stats = archive_gram(record, table)
    clock = dict(data=perf_counter()-tic)
    tic = perf_counter()
    bank = screen.Gram(record["d"]["full"], record["n"]["full"], sym(record["H"]["full"]), EPS)
    clock["setup"] = perf_counter()-tic
    clock.update(angles=0., screen=0.)
    rows = {}
    counts = Counter()
    for pair, verdict in record["entries"].items():
        poll()
        a,b = map(int,pair.split("-"))
        assert len(ids(a)) == len(ids(b)) == 16
        t = perf_counter()
        centered, good = report(moments(table, a, b, True))
        raw, raw_good = report(moments(table, a, b, False))
        clock["angles"] += perf_counter()-t
        t = perf_counter()
        checks = bank.decide(ids(a), ids(b)) if bank.ok else None
        clock["screen"] += perf_counter()-t
        verdicts = dict(verdict["flags"])
        verdicts["support"] = bool(checks and checks["box"] == "guaranteed")
        verdicts["either"] = verdicts["union"] or verdicts["support"]
        counts["pairs"] += 1
        counts["good"] += int(good)
        counts["raw"] += int(raw_good)
        counts["defined"] += 1
        if checks:
            counts["box_"+checks["box"]] += 1
            counts["exact_"+checks["exact"]["answer"]] += 1
        if verdict["stored"] is not None:
            j,k = verdict["stored"]
            z = sym(record["gram"])
            def cen(u,v):
                return z[u][v]-z[0][v]-z[u][0]+z[0][0]
            previous = (cen(j,j), cen(k,k), cen(j,k))
            x0,y0,z0 = previous
            ok0 = min(x0,y0)>0 and z0>=0 and 25*z0*z0>=16*x0*y0
            counts["stored"] += 1
            counts["changed"] += int(ok0 != good)
        else:
            counts["unmeasured"] += 1
            counts["unmeasured_good"] += int(good)
        for label, value in verdicts.items():
            for prefix in (["", "new_"] if verdict["stored"] is None else [""]):
                counts[prefix+label] += int(value)
                counts[prefix+label+"_wrong"] += int(value and not good)
        rows[pair] = dict(cos=centered, good=good, raw=raw, raw_good=raw_good, tests=verdicts,
                          flags=checks, measured=verdict["stored"] is not None)
    views = {}
    for radius in [F(0), F(1,16), F(1,4), F(1)]:
        relevant = [rows[f"{a}-{b}"] for path in record["paths"]
                    for t,after,(a,b) in path if (F(t),after) <= (radius,False)]
        views[str(radius)] = dict(good=all(v["good"] for v in relevant),
            lowest=min(v["cos"] for v in relevant), raw=all(v["raw_good"] for v in relevant),
            **{label: all(v["tests"][label] for v in relevant) for label in verdicts})
    return dict(idx=i, subject=record["subject"], sha256=digest, envelope=errors, means=stats,
                top=score, feasible=bank.ok, records=rows, counts=dict(counts), timing=clock, rays=views)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("grams", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--end", type=int, default=26)
    args = ap.parse_args()
    poll()
    data = (HERE/"rays.json").read_bytes()
    assert sha256(data).hexdigest() == PIN
    batch, overall = [], Counter()
    for i, record in enumerate(json.loads(data)[:args.end]):
        poll()
        item = compare(record, args.grams/f"final-{i:02}.json.gz")
        overall.update(item["counts"])
        print(i, item["feasible"], item["envelope"]["full"], item["means"]["fits"],
              item["counts"]["good"], item["counts"]["pairs"], flush=True)
        batch.append(item)
    if len(batch)==26:
        assert overall["pairs"]==2040 and overall["new_span_residual"]==735
        assert overall["stored"]==66 and overall["new_union"]==756
    result = dict(total=dict(overall), data=batch)
    b = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False)
    wire = gzip.compress((b+"\n").encode(), compresslevel=5, mtime=0)
    with args.output.open("xb") as f:
        f.write(wire)
    print(len(batch), sha256(wire).hexdigest(), dict(overall), flush=True)


if __name__ == "__main__":
    assert __debug__
    main()

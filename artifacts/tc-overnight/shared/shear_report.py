"""Light verification of the nearest-menu receipts, with no checkpoint.

Rechecks source links, saved numerical implications, requested masks and costs.
Recomputing the actual minors or Gram entries requires the original factors.
"""
from collections import Counter
import json
import math
from pathlib import Path
from statistics import median

import budget
import mid_report as mid


ROOT = Path(__file__).resolve().parent
R = (.25, .5, 1., 2., 4., 8., 16.)
MODULI = (65521, 65519, 65497)
TOTAL = 168
TREE = "db220b7d861f605f8504113213f73bdfffd951945951555bd307572175cb471d"
STAGES = ("tile", "row", "thin")
SOURCES = ("measure_shear.py", "shear_rank.py", "shear_bound.py", "measure_tree.py",
           "price_tree.py", "budget.py")
JOINT = ("measure_private.py", "joint_menu.py")


def read(p):
    return json.loads(p.read_bytes())


def pins():
    logs = mid.read_logs()
    assert budget.digest(ROOT/"midpoints"/"tree01.out") == TREE
    return logs, read(budget.TABLES/"capture.json")


def link(rec, old, cap, private=False):
    """Match the same projection, setup and revision, then check all driver pins."""
    for key in ("pos", "layer", "name", "tensor", "bank"):
        assert rec[key] == old[key]
    u = rec["run"]
    i = rec["pos"]
    assert 0 <= u["first"] <= i < u["through"] <= TOTAL
    assert rec["table"] == budget.receipts()[i]["sha256"]
    assert rec["checks" if private else "codes_checked"] == 2*len(old["costs"]["pieces"])
    assert u["activation"] == cap["activation_sha256"] and u["tree_log"] == TREE
    for k in ("capture", "checkpoint", "revision", "threads", "guard_sha256", "data_sha256",
              "draw_sha256", "label_ids", "numpy", "torch", "panels_sha256"):
        assert u[k] == old["run"][k]
    expected = set(old["run"]["source"]).union(SOURCES, JOINT if private else ())
    assert set(u["sources"]) == expected
    for k in expected:
        files = [p/k for p in [ROOT, ROOT.parent/"t", ROOT.parent/"checks"] if (p/k).is_file()]
        assert len(files) == 1 and budget.digest(files[0]) == u["sources"][k]
        if k in old["run"]["source"]:
            assert old["run"]["source"][k] == u["sources"][k]
    assert 0 <= u["checks_s"] <= u["setup_s"] and 0 < rec["peak_kib"]
    m, k, n1, n2 = old["costs"]["sizes"]
    assert n1 == n2 == 32 and m % 64 == 0 and k > 64
    assert old["w_bits"] == m*(4*k+16) and old["x_bits"] == 64*(8*k+16)
    return m, k


def clocks(rec, fields):
    charge = {k:rec[k+"_s"] for k in fields}
    assert all(math.isfinite(v) and v >= 0 for v in charge.values())
    assert sum(charge.values()) <= rec["wall_s"] + 1.e-7
    return dict(charge, wall=rec["wall_s"])


def costs(records, fields):
    groups = {}
    for rec in records:
        u = rec["run"]
        key = (u["first"], u["through"], u["setup_s"])
        assert groups.setdefault(key, u) == u
    vals = [clocks(rec, fields) for rec in records]
    times = {k:math.fsum(row[k] for row in vals) for k in (*fields, "wall")}
    setup = math.fsum(k[-1] for k in groups)
    return dict(invocations_with_records=len(groups), setup_s=setup, stage_s=times,
                setup_plus_wall_s=setup+times["wall"],
                peak_kib=max((r["peak_kib"] for r in records), default=None))


def unique(ids, n):
    assert ids == sorted(set(ids)) and all(type(i) is int and 0 <= i < n for i in ids)


def prime_minor(cert, columns):
    p = cert["p"]
    assert p in MODULI and 0 < cert["det"] < p
    unique(cert["pivots"], columns)


def sparse(rec, m, k, width):
    vs = rec["sparse"]
    s = 1 if width == 64 else next(i for i in range(1, k-64) if i*(k-64-i) >= m)
    g = m//width
    assert (vs["s"], vs["left"], vs["right"], vs["width"], vs["g"]) == (s,k-64-s,64+s,width,g)
    assert [p for p, _ in vs["failed"]] == list(MODULI[:len(vs["failed"])])
    if not vs["certified"]:
        assert len(vs["failed"]) == len(MODULI)
        return dict(rank=s, failures=vs["failed"])
    p, fr, test = vs["prime"], vs["frame"], vs["response"]
    assert p == MODULI[len(vs["failed"])]
    prime_minor(dict(fr, p=p), 64+s)
    unique(fr["keep"], 64)
    assert len(fr["keep"]) == len(fr["pivots"])
    assert fr["free"] == sorted(set(range(64+s)).difference(fr["pivots"]))
    assert len(fr["free"]) >= s
    parts = test["pivots"]
    assert len(parts) == math.ceil(g/test["block"]) and all(0 < x < p for x in parts)
    assert math.prod(parts) % p == test["det"] != 0
    assert len(bytes.fromhex(test["residue_sha256"])) == 32
    return dict(rank=s, prime=p, minor=test["det"], activation_rank=len(fr["keep"]),
                failures=vs["failed"])


def size(rec, m, k, width, mask):
    x = rec["test"]
    assert x["width"] == width
    if not x["certified"]:
        return dict(unknown=x["unknown"])
    cut = rec["split"]
    assert cut["left"] == (k-64)//2 and cut["right"] == k-cut["left"]
    span = cut["projection"]
    unique(span["keep"], 64)
    assert 0 <= span["ortho"] < .25 and 0 <= span["residual"] < .025
    assert span["error"] >= span["ortho"]+2*span["residual"]*(4+span["residual"])
    assert 0 < x["eigen_lower"] <= x["shift"]-x["remainder"]-x["gram_gap"]
    assert 0 <= x["gram_gap"] < 1 and 0 <= x["target_gap"] < 1
    lo, hi = x["lower"], x["upper"]
    assert 0 <= lo**2 <= x["squared_lower"] <= x["squared_upper"] <= hi**2 < 2**101
    assert x["yes"] == [r for r in R if hi < r]
    assert x["no"] == [r for r in R if lo >= r]
    assert x["solve_s"]+x["verified_s"] <= x["solve_and_verify_s"]+1.e-7
    assert 0 <= mask < 1 << (m//width)
    info = dict(lower=lo, upper=hi, all_strict=x["yes"], excluded=x["no"],
                estimate_squared=x["estimate2"], eigen_lower=x["eigen_lower"],
                projection_rank=len(span["keep"]), solve_s=x["solve_s"],
                verification_s=x["verified_s"])
    if "witness" not in x:
        return dict(info, failed_materialization=x["witness_unknown"])
    w = x["witness"]
    assert int(w["mask_hex"], 16) == mask
    assert w["cap"] == next((r for r in R if r > hi), 2*hi+1)
    assert w["epsilon"] > 0 and (w["epsilon"]*math.sqrt((m//width)/x["eigen_lower"]) < w["cap"]-hi)
    for wrong, margin in (("wrong","min_scaled_margin"), ("factored_wrong","factored_min")):
        assert 0 <= w[wrong] <= m//width and (w[wrong] == 0) == (w[margin] > 0)
    return dict(info, witness=w)


def summarize(vals):
    return dict(min=min(vals), median=median(vals), max=max(vals)) if vals else None


def phase_report(phase, logs, cap):
    files = sorted((ROOT/"shears").glob("shear-"+phase+"-???.json"))
    records = [read(path) for path in files]
    fields = ("read", "encode", "measured", "check", "get_mask", "materialize")
    times = costs(records, fields)
    width = 64 if phase == "tile" else 1
    rows = []
    for rec, file in zip(records, files, strict=True):
        i = rec["pos"]
        assert rec["phase"] == phase and file.name == f"shear-{phase}-{i:03d}.json"
        if phase == "row":
            old, proof, *_ = mid.get(i,logs)
            assert proof["check"]["status"] == "exact"
            mask = int(proof["proof"]["candidate"],16)
        else:
            old = budget.load(i)
            if phase == "tile":
                choice = budget.select(old,"tile","middle")
                assert choice["status"] == "optimal" and len(choice["modes"]) == 1
                mask = int(choice["modes"][0]["mask_hex"],16)
        m,k = link(rec,old,cap)
        detail = dict(pos=i, layer=rec["layer"], name=rec["name"], sha256=budget.digest(file))
        if phase != "row":
            detail["sparse"] = sparse(rec,m,k,width)
        if phase != "thin":
            detail["size"] = size(rec,m,k,width,mask)
        rows.append(detail)
    gaps = sorted(set(range(TOTAL)).difference(r["pos"] for r in rows))
    assert len(gaps)+len(rows) == TOTAL
    ans = dict(completed=len(rows), missing=gaps, scheduled=TOTAL, times=times,
               code_checks=sum(r["codes_checked"] for r in records), rows=rows)
    if phase != "row":
        ok = [r["sparse"] for r in rows if "prime" in r["sparse"]]
        ans["sparse"] = dict(certified=len(ok), rank_cap=Counter(str(z["rank"]) for z in ok),
                             primes=Counter(str(z["prime"]) for z in ok),
                             unknown=[r["pos"] for r in rows if "prime" not in r["sparse"]],
                             rank_test_s=math.fsum(r["rank_s"] for r in records))
    if phase != "thin":
        ok = [r["size"] for r in rows if "upper" in r["size"]]
        built = [r["witness"] for r in ok if "witness" in r]
        cert = []
        for radius in R:
            yes = sum(radius in row["all_strict"] for row in ok)
            no = sum(radius in row["excluded"] for row in ok)
            cert.append(dict(radius=radius, all_strict=yes, excluded=no,
                             uncertain=len(rows)-yes-no, missing=len(gaps)))
        ans["size"] = dict(
            certified=len(ok), radius=cert, upper=summarize([r["upper"] for r in ok]),
            max_gap=max((r["upper"]-r["lower"] for r in ok),default=None),
            solve_s=math.fsum(r["solve_s"] for r in ok),
            verification_s=math.fsum(r["verification_s"] for r in ok),
            build_s=math.fsum(r["build_s"] for r in records),
            unknown=[r["pos"] for r in rows if "upper" not in r["size"]],
            witness_count=len(built),
            witness_over_cap=sum(w["measured_norm"] >= w["cap"] for w in built),
            wrong_direct=sum(w["wrong"] for w in built),
            wrong_factored=sum(w["factored_wrong"] for w in built),
            checked_groups=sum(budget.load(r["pos"])["costs"]["sizes"][0]//width
                               for r in rows if "witness" in r["size"]),
            residual=summarize([w["fixed_residual"] for w in built]))
    return ans


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    logs, cap = pins()
    print(json.dumps(dict(plan=budget.digest(ROOT.parent/"plans"/"shear.md"),
                          phases={k:phase_report(k,logs,cap) for k in STAGES}),
                     indent=2, sort_keys=True, allow_nan=False))

"""Check all arms from costs by testing forbidden boxes, including tied witnesses.

No new optimization. Each issued interval has a feasible solution. Show that
every assignment within its upper budget has at least that much first loss.
Count *all* solutions equaling this price at every threshold, even if a later
solution with identical price does not advance the Pareto staircase.
"""
from collections import Counter
from fractions import Fraction as F
import json
import math

import budget
import joint_menu as menu
import shear_report as shear

ROOT = shear.ROOT
FOLDER = ROOT/"private"
ARMS = ("00", "01", "10", "11")


def verify_cover(table, points, work):
    """Input table entries are (first,second), answers are (second,first,mask)."""
    assert points and all(a[0]<b[0] and a[1]>b[1] for a,b in zip(points,points[1:]))
    n = len(table)
    lower = [[0,0] for _ in range(n+1)]
    for i in reversed(range(n)):
        lower[i] = [lower[i+1][j]+min(v[j] for v in table[i]) for j in (0,1)]
    assert points[0][0] == lower[0][1] and points[-1][1] == lower[0][0]
    # The maximum possible second loss closes the infinite final interval.
    top = sum(max(v[1] for v in choices) for choices in table)
    events = {}
    for p,(start,target,mask) in enumerate(points):
        end = points[p+1][0]-1 if p+1<len(points) else top
        assert type(mask) is int and 0 <= mask < 1 << n and start <= end
        chosen = [group[(mask>>i)&1] for i,group in enumerate(table)]
        assert tuple(map(sum,zip(*chosen))) == (target,start)
        hits = Counter()

        def visit(i,a,b,mult):
            work[0] += 1
            if work[0] > 50_000_000:
                raise ArithmeticError("independent certificate check node ceiling")
            if a+lower[i][0] > target or b+lower[i][1] > end:
                return
            if i == n:
                # Any lower first price or earlier budget disproves the answer.
                assert a == target and start <= b <= end
                hits[b] += mult
                return
            for (x,y),count in Counter(table[i]).items():
                visit(i+1,a+x,b+y,mult*count)

        visit(0,0,0,1)
        assert hits and min(hits) == start
        count = 0
        for b in sorted(hits):
            count += hits[b]
            events[b] = target,count
        assert len(events) <= 124744
    return events


def policy_check(arms,allowed,steps,mid):
    """Sweep every change in price *or multiplicity* at any admissible arm."""
    assert all(arms[k] for k in ARMS) and set(allowed) <= set(ARMS) and "00" in allowed
    marks = sorted({b for k in allowed for b in arms[k]} | {mid})
    seen = {}
    issued = []
    result = dict(mixed_required=False, mixed_possible=False, policy_tie=False,
                  weight_tie=False, improves=False, strict_both_feasible=False)
    ties = []
    for b in marks:
        for k in allowed:
            if b in arms[k]:
                seen[k] = arms[k][b]
        assert seen
        price = min(x for x,n in seen.values())
        winners = {k:n for k,(x,n) in sorted(seen.items()) if x == price}
        improves = "00" not in winners
        mixed = all(k[0] != k[1] for k in winners)
        wt = max(winners.values()) > 1
        if len(winners) > 1 or wt:
            ties.append(dict(bound=str(b),winners=winners))
        result["mixed_required"] |= mixed
        result["mixed_possible"] |= any(k[0]!=k[1] for k in winners)
        result["policy_tie"] |= len(winners) > 1
        result["weight_tie"] |= wt
        result["improves"] |= improves
        result["strict_both_feasible"] |= improves and "00" in seen
        if not issued or price < issued[-1][1]:
            issued.append((b, price))
        assert issued[-1][1] == price
        if b == mid:
            result.update(midpoint_improved=improves, midpoint_mixed=mixed,
                          midpoint_winners=winners, midpoint_first=price,
                          midpoint_old=seen["00"][0])
    assert issued == [(b,a) for b,a,k,m in steps]
    return dict(result,ties=ties,checked_intervals=len(marks),first_threshold=steps[0][0],
                last_price=steps[-1][1])


def conditions(r,shear_row,k):
    groups = r["groups"]
    assert len(groups["active"]) == len(groups["bins"]) == len(groups["ids"])
    assert all(type(t) is bool for t in groups["active"])
    assert groups["ids"] == [row[0] for row in groups["bins"]]
    assert sorted(groups["zeros"]+sum(groups["bins"],[])) == list(range(64))
    assert len(groups["zeros"]) == r["x_stats"]["zeros"]
    count = [[sum(t<32 for t in row),sum(t>=32 for t in row)]
             for row,on in zip(groups["bins"],groups["active"]) if on]
    assert count == groups["counts"]
    # Nonnegative rows are dependent iff either is zero or they are proportional.
    n,m = (sum(row[j] for row in count) for j in range(2))
    if not n or not m:
        policies = ["00"]+(["10"] if n else ["01"] if m else [])
    elif any(n*y != m*x for x,y in count):
        policies = list(ARMS)
    else:
        policies = ["00","11"]
    assert groups["predicted"] == policies
    cert = groups["proof"]
    if cert is not None:
        shear.prime_minor(cert,k)
        assert len(cert["pivots"]) == len(groups["ids"])
    source = ("minor" if "prime" in shear_row["sparse"] else
              "gram" if "upper" in shear_row["size"] else None)
    assert r["weight"] == source and r["shear"] == shear_row["sha256"]
    covered = source is not None and cert is not None
    assert covered == r["covered"] and r["allowed"] == (policies if covered else list(ARMS))
    return dict(covered=covered, allowed=r["allowed"], count=policies,
                zeros=len(groups["zeros"]), distinct=len(groups["ids"]),
                repeated=64-len(groups["ids"])-len(groups["zeros"]), active=len(count),
                input_minor=cert is not None, all_masks=source is not None)


def tables(old, record):
    extra, original, unit = record["extra"],old["costs"],record["units"]
    assert extra["arithmetic"] == [dict(piece["arithmetic"],unit=piece["unit"])
                                    for piece in original["pieces"]]
    assert extra["unit"] == original["unit"] == unit["unit"]
    assert math.gcd(extra["gcd"],original["gcd"]) == unit["gcd"] > 0
    assert len(extra["tiles"])*64 == len(original["rows"]) == original["sizes"][0]
    alt = [x for t in extra["tiles"] for v in t for x in v]
    assert all(type(x) is int and x>=0 for x in alt) and math.gcd(*alt) <= 1
    base0, base1 = original["gcd"]//unit["gcd"], extra["gcd"]//unit["gcd"]
    params = {k:[] for k in ARMS}
    for i,t in enumerate(extra["tiles"]):
        rows = original["rows"][64*i:64*(i+1)]
        assert len(t) == 2 and all(len(v)==2 for v in t)
        for k in ARMS:
            params[k].append([tuple(base1*t[h][j] if k[j]=="1" else
                                   base0*sum(a[h][j] for a in rows) for j in range(2))
                              for h in range(2)])
    tier = budget.read_points(old["results"]["tiled"],"deterministic")
    return params,[(b*base0,a*base0,m) for b,a,m in tier]


def verify(i,r,old,s,cap):
    _,k = shear.link(r,old,cap,private=True)
    flags = conditions(r,s,k)
    assert len(bytes.fromhex(r["x_alt"])) == 32
    assert 0 <= r["x_stats"]["saturated"] <= 64*k and 0 <= r["x_stats"]["ties"] <= 64*k
    result = r["result"]
    assert 0 <= result["expanded"] <= menu.EXPANSIONS and result["peak"] <= menu.RESIDENT
    tables0,base = tables(old,r)
    row = dict(pos=i, layer=r["layer"], name=r["name"], **flags, complete=result["complete"],
               sha256=budget.digest(FOLDER/f"private-{i:03d}.json"), peak=result["peak"],
               expanded=result["expanded"])
    if not result["complete"]:
        assert menu.query(old,r,"middle")["status"] == "unknown"
        return dict(row,stop=result["stop"])
    assert set(result["arms"]) == set(ARMS) and set(result["stages"]) == set(ARMS[1:])
    arms, visits = {}, [0]
    used = 3
    kept = 0
    for name in ARMS:
        points = [(b,a,int(m,16)) for b,a,m in result["arms"][name]]
        if name == "00":
            assert points == base
        else:
            stage = result["stages"][name]
            sizes = stage["sizes"]
            assert len(sizes) == 1+stage["conflicts"] and sizes[0] == 1
            assert sizes[-1] == len(points) and stage["expanded"] == 2*sum(sizes[:-1])
            used += stage["expanded"]
        kept += len(points)
        used += len(points)
        arms[name] = verify_cover(tables0[name],points,visits)
    assert used == result["expanded"] and result["peak"] >= 2048+8*kept
    steps = result["steps"]
    mid = F(base[0][0]+base[-1][0],2)
    ans = policy_check(arms,r["allowed"],steps,mid)
    for b,a,key,mask in steps:
        assert key in r["allowed"] and [b,a,mask] in result["arms"][key]
        assert arms[key][b][0] == a
    assert ans["first_threshold"] <= base[0][0] and ans["last_price"] <= base[-1][1]
    # If the original endpoints collapse, the same midpoint is still charged.
    y = budget.ticks(r["units"])
    for q in ("below","first","middle","last"):
        z = menu.query(old,r,q)
        if q == "below":
            assert z["status"] == "infeasible"
            continue
        val = {"first":steps[0][1], "last":steps[-1][1], "middle":ans["midpoint_first"]}[q]*y
        if r["covered"]:
            assert z["status"] == "optimal" and F(z["first"]) == val
            if q == "middle":
                assert sorted(ans["midpoint_winners"]) == z["optimal_batches"]
        else:
            assert z["status"] == "lower bound" and F(z["lower_first"]) == val
    return dict(row,**ans,old_threshold=base[0][0],old_price=base[-1][1],
                lower_threshold=ans["first_threshold"] < base[0][0],
                lower_price=ans["last_price"] < base[-1][1],
                arms_kept=kept,union=len(steps),verified_nodes=visits[0],tick=str(y),midpoint=str(mid))


def aggregate(rows):
    names = ("mixed_required","mixed_possible","policy_tie","weight_tie","improves",
             "strict_both_feasible","midpoint_improved","midpoint_mixed","lower_threshold","lower_price")
    improved = [1-F(r["midpoint_first"],r["midpoint_old"]) for r in rows if r["midpoint_improved"]]
    return dict(n=len(rows), **{k:sum(r[k] for r in rows) for k in names},
                midpoint_choices=Counter("+".join(sorted(r["midpoint_winners"])) for r in rows),
                positive_fractional_savings=shear.summarize(list(map(float,improved))),
                single_step=sum(r["union"]==1 for r in rows),
                points=sum(r["union"] for r in rows), arm_points=sum(r["arms_kept"] for r in rows),
                events=sum(r["checked_intervals"] for r in rows),
                proof_nodes=sum(r["verified_nodes"] for r in rows))


def report():
    logs,cap = shear.pins()
    src = {r["pos"]:r for r in shear.phase_report("tile",logs,cap)["rows"]}
    receipts = sorted(FOLDER.glob("private-???.json"))
    reserves = {}
    for f in sorted(FOLDER.glob("private-reserve-???.json")):
        u = shear.read(f)
        i = u["pos"]
        assert f.name == f"private-reserve-{i:03d}.json" and i in src
        assert u == dict(pos=i,memory=1_000_000,work=50_000_000,
                         driver=budget.digest(ROOT/"measure_private.py"))
        reserves[i] = budget.digest(f)
    rows, seen, recs = [], {}, []
    for f in receipts:
        r = shear.read(f)
        i = r["pos"]
        assert f.name == f"private-{i:03d}.json" and i in reserves
        data = (r["x_alt"],r["x_stats"],r["groups"])
        assert seen.setdefault(r["bank"],data) == data
        rows.append(verify(i,r,budget.load(i),src[i],cap))
        recs.append(r)
    good = [r for r in rows if r["covered"] and r["complete"]]
    timed = shear.costs(recs,("read","encode","eligibility","verify","costs","assemble","solve_and_check"))
    timed.update(target_s=math.fsum(r["extra"]["target_s"] for r in recs),
                 decoded_s=math.fsum(r["extra"]["decoded_s"] for r in recs))
    assert timed["target_s"]+timed["decoded_s"] <= timed["stage_s"]["costs"]+1.e-6
    return dict(plan=budget.digest(ROOT.parent/"plans"/"private-menus.md"),
                scheduled=shear.TOTAL,completed=len(rows),covered=sum(r["covered"] for r in rows),
                reservations={str(k):v for k,v in reserves.items()},
                interrupted=sorted(set(reserves).difference(r["pos"] for r in rows)),
                unreserved=sorted(set(range(shear.TOTAL)).difference(reserves)),
                not_covered=[r["pos"] for r in rows if not r["covered"]],
                capped=[r["pos"] for r in rows if not r["complete"]],
                distinct_banks=len(seen), duplicate_columns=sum(r["repeated"] for r in rows),
                all_four=sum(len(r["allowed"]) == 4 and r["covered"] for r in rows),
                exact=aggregate(good),
                names={k:aggregate([r for r in good if r["name"]==k])
                       for k in sorted({r["name"] for r in rows})},
                time=timed,expanded=sum(r["expanded"] for r in rows),
                peak=max((r["peak"] for r in rows),default=None),rows=rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(report(),sort_keys=True,indent=2,allow_nan=False))

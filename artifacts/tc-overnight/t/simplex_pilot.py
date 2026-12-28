"""A preselection Kendall test on tetrahedra of validation weights.

An independent trial passes only after all its cells are covered. The calculation
on all IDs is a separate validation pass. Coefficients are exact stored dyadics.
"""
from collections import Counter
from itertools import combinations
import json
from operator import itemgetter

from four_profile import configuration, inspect_rows, HERE4, MODES
from selection import ROOT, digest, file, read, setup
from selection_cell import smallest
from theory.optional_bound import threshold


PLAN = "b779387c3a06ab41364b441a77a550b008b93ddb93b246fed9383178eb73cef5"
CAP, DEPTH = 2047, 36
SCALE = 16 << DEPTH
SIZES = tuple(range(32,61,4))
EDGES = tuple(combinations(range(4),2))
FAMILIES = {"center":0,"quarter":1,"all":4}


def vertices(q):
    # q/4 is the radius. Each halving stays integral up to the depth bound.
    return tuple(tuple((4-q+4*q*(j==i))<<DEPTH for i in range(4)) for j in range(4))


def halves(cell):
    def distance(edge):
        a,b = edge
        return sum((x-y)**2 for x,y in zip(cell[a],cell[b]))
    i,j = max(EDGES,key=distance)
    sums = [x+y for x,y in zip(cell[i],cell[j])]
    assert not any(n&1 for n in sums)
    middle = tuple(n//2 for n in sums)
    return tuple(cell[:a]+(middle,)+cell[a+1:] for a in (i,j))


def orders(table,w):
    """One bit at i*n+j iff i<j and the larger index j outranks i."""
    n = len(table)
    a,b,c,d = w
    ranked = [(a*x+b*y+c*z+d*t,i) for i,(x,y,z,t) in enumerate(table)]
    # Stable decreasing sort preserves original IDs at equality.
    ranked.sort(key=itemgetter(0),reverse=True)
    seen = board = 0
    for _,i in ranked:
        board |= ((seen>>i)<<i)<<(i*n)
        seen |= 1<<i
    return board


def cell_bound(pairs):
    head,full = pairs[0]
    all_h = any_h = head
    all_f = any_f = full
    for h,f in pairs[1:]:
        all_h &= h
        any_h |= h
        all_f &= f
        any_f |= f
    return ((any_h & ~all_f) | (any_f & ~all_h)).bit_count()


def inspect(head,full,q,limit,cap=CAP):
    ids = sorted(head)
    assert sorted(full)==ids and ids
    a = [head[i] for i in ids]
    b = [full[i] for i in ids]
    cache = {}
    log = []
    above = 0
    high = -1
    pending = [(vertices(q),0)]
    answer = {}
    while pending:
        if len(log)==cap:
            answer = dict(status="unknown",reason="cells")
            break
        cell,dep = pending.pop()
        for w in cell:
            if w in cache:
                continue
            h,f = orders(a,w),orders(b,w)
            cache[w] = h,f
            count = (h^f).bit_count()
            high = max(high,count)
            if count>limit:
                log.append("x")
                answer = dict(status="violation",weight=w)
                break
        if answer:
            break
        upper = cell_bound([cache[w] for w in cell])
        if upper<=limit:
            log.append(".")
            above = max(above,upper)
        elif dep==DEPTH:
            log.append("?")
            answer = dict(status="unknown",reason="depth")
            break
        else:
            log.append("+")
            left,right = halves(cell)
            pending.extend(((right,dep+1),(left,dep+1)))
    if not answer:
        assert high<=above<=limit
        answer = dict(status="pass",upper=above)
    return dict(answer,limit=limit,order_pairs=len(cache),observed=high,
                visits=len(log),tree="".join(log))


def one(i,items,permutations):
    source = file("final",i)
    req = HERE4/f"four-{i:02d}.json"
    panel,data = read(source),read(req)
    task = items["final"][i]
    assert task==panel["subject"]==data["subject"]
    assert data["idx"]==i==panel["idx"] and data["canonical"]==digest(source)
    ids = permutations["indices"][task]
    lower = [smallest(data["query_grams"][k]["four"])[0] for k in MODES]
    assert min(lower)>0
    tests = {key:[] for key in FAMILIES}
    for m in (*SIZES,64):
        keys = [inspect_rows(panel,data,ids[:m],k) for k in MODES]
        for key,q in FAMILIES.items():
            tests[key].append(dict(m=m,**inspect(*keys,q,threshold(m))))
    return dict(subject=task,canonical=digest(source),request=digest(req),
                lower=list(map(str,lower)),tests=tests)


def summary(rows,key,policy):
    truth = Counter()
    checks = Counter()
    cases = []
    full = cells = orders_read = coeff_rows = 0
    for row in rows:
        tests = row["tests"][key]
        valid = tests[-1]["status"]
        truth[valid] += 1
        count = 64
        for r in (tests[-1:] if policy=="audit" else tests[:1] if policy=="fixed" else tests[:-1]):
            m = r["m"]
            coeff_rows += m
            cells += r["visits"]
            orders_read += r["order_pairs"]
            checks[r["status"]] += 1
            if r["status"]=="pass":
                count = m
                break
        full += count
        if count<64:
            cases.append((valid,count))
    n = len(rows)
    return dict(truth=dict(truth),tests=dict(checks),stops=dict(Counter(str(m) for _,m in cases)),
                full=full,head_only=64*n-full,queries=4*n,coefficient_row_pairs=coeff_rows,
                visits=cells,order_pairs=orders_read,assured=len(cases) if policy!="audit" else None,
                abstain=n-len(cases) if policy!="audit" else None,
                wrong=sum(v=="violation" for v,m in cases),unknown=sum(v=="unknown" for v,m in cases))


def study():
    assert digest(ROOT/"plans/simplex-pilot.md")==PLAN
    tasks = setup()
    orders = configuration(tasks)
    cases = [one(i,tasks,orders) for i in range(26)]
    total = {key:{p:summary(cases,key,p) for p in ("fixed","optional","audit")} for key in FAMILIES}
    return dict(plan=PLAN,permutations=digest(ROOT/"plans/query-draws.json"),
                caps=[CAP,DEPTH],denominator=SCALE,tasks=cases,results=total,
                visits=sum(x["visits"] for row in cases for t in row["tests"].values() for x in t),
                order_pairs=sum(x["order_pairs"] for row in cases for t in row["tests"].values() for x in t))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))

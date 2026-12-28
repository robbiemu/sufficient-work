"""Independent exact examples and receipt checks. Run at the project root."""
from bisect import bisect_left
from collections import Counter, defaultdict
from datetime import datetime
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import prod, sqrt
from pathlib import Path
import gzip
import json
import struct

BASE = Path("artifacts/tc-overnight")


def read(name, digest=None):
    data = (BASE / name).read_bytes()
    if digest is not None:
        assert sha256(data).hexdigest() == digest
    return json.loads(data)


def scalar():
    magnitudes = [Q(3, 4), Q(7, 8), Q(1)]
    laws = []
    for neg in [(3, 1, 3), (1, 3, 1)]:
        law = []
        for z, m, v in zip(magnitudes, (15, 28, 13), neg, strict=True):
            for r, s in product((-1, 1), repeat=2):
                mass = Q(m * (v if s < 0 else 64 - v), 56 * 128)
                x = r * z
                law.append((mass, (x, s, 1, x*s, x)))
        laws.append(law)

    def moment(law, powers):
        return sum(p*prod(row[i] for i in powers) for p, row in law)

    indices = [idx for d in range(4) for idx in combinations_with_replacement(range(5), d)]
    left, right = laws
    assert all(moment(left, idx) == moment(right, idx) for idx in indices)
    assert moment(left, (0, 0, 0, 3)) != moment(right, (0, 0, 0, 3))
    assert len({sum(p*abs(row[0])*row[1] for p,row in law) for law in laws}) == 2
    for key in [lambda x: tuple(map(abs, x))] + [lambda x, i=i: x[i] for i in range(5)]:
        measures = []
        for law in laws:
            counter = Counter()
            for p, row in law:
                counter[key(row)] += p
            measures.append(counter)
        assert measures[0] == measures[1]

    for law, expected in zip(laws, (Q(477, 3584), Q(479, 3584)), strict=True):
        d = sum(p*(1-abs(row[0]))**2 for p, row in law)
        c = sum(4*p*abs(row[0]) for p, row in law if row[1] < 0)
        assert d == Q(11, 448) and d+c == expected
        count = 0
        for split in ((1,1,1), (2,1,1), (1,2,1), (1,1,2)):
            # Repetitions cover duplicate book entries as well.
            for u, v, w in product(*(product((-1,0,1), repeat=h) for h in split)):
                choices = [(a*b, a*f) for a, b, f in product(u, v, w)]
                both = 0
                # The sole varying field sees either X, S, or a constant.
                group = defaultdict(list)
                for p, (x,s,_,y,z) in law:
                    both += p*min((y-a)**2+(z-b)**2 for a, b in choices)
                    group[x if len(u)>1 else s if len(v)>1 else 0].append((p, y))
                local = sum(min(sum(p*(y-a)**2 for p,y in g) for a,_ in choices)
                            for g in group.values())
                assert both >= 2*d+c and local >= d+c
                count += 1
        assert count == 270
        for endpoint in (3, 4):
            loss = [sum(p*(row[i]-(1 if row[endpoint]>0 else -1))**2
                        for p,row in law) for i in (3,4)]
            assert sorted(loss) == [d, d+c]
        print("One bit", count, "ordered books, floor", d, "first", d+c)
    assert Q(3,4)**2 == Q(9,16) < Q(1,4)**2+4*Q(3,4)*Q(1,4) == Q(13,16)
    print("Equal moments", len(indices), "through degree 3, different fourth moment")


def dot(u,v):
    return sum(x*y for x,y in zip(u,v,strict=True))


def forced():
    c, s = Q(3,5), Q(4,5)
    h = c*c/2
    e = (1,0,0)
    g = (1,1,0)
    fs = [(0,c,s),(0,s,-c),e,(0,c,-s),(0,s,c),e,(1,-1,0),(0,0,1),(0,0,1),e]
    # The second loss has multiplier 1/10, so the main signal Gram adds gg^T.
    gram = [[sum(v[i]*v[j] for v in fs+[g]) for j in range(3)] for i in range(3)]
    assert gram == [[5,0,0],[0,4,0],[0,0,4]]
    p, q = 4, 16
    assert p+q-1 == 19 and p*q == 2**6
    assert [(a,b,t) for a in range(p,65) for b in range(q,65)
            for t in range(1,65//(a*b)+1)] == [(4,16,1)]
    for sign in (-1,1):
        w = (0,s,sign*c)
        normal = (0,c,-sign*s)
        floor = sum(dot(f, normal)**2 for f in fs)/20
        budget = dot(g,normal)**2/2
        assert budget == h and floor == Q(91,500)
        assert floor+budget/10 == Q(4,20)
        vanished = [i for i in (0,3) if dot(fs[i], w)==0]
        assert len(vanished)==1 and dot(fs[vanished[0]],e)==0
        delta = Q(1,10)
        # Each linked first coordinate (0,x) and second (1,s) have determinant -x.
        links = [dot(fs[i],w) or delta for i in (0,3,0)]
        assert all(links) and floor+delta**2/20 == Q(73,400)
    assert dot(fs[3],(0,s,c)) == 0 < dot(fs[4],(0,s,c))
    print("19 atoms, 6 bits, two orientations, budget", h, "limit", floor,
          "repair", floor+delta**2/20)


def rank(rows):
    a = [list(map(Q,row)) for row in rows]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r,len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[r] = a[r], a[pivot]
        u = [x/a[r][j] for x in a[r]]
        for i in range(r+1,len(a)):
            a[i] = [x-a[i][j]*y for x,y in zip(a[i],u,strict=True)]
        r += 1
    return r


def geometric():
    book = (-2,1)
    assert min((a*b+c*d)**2 for a,b,c,d in product(book, repeat=4)) == 1
    assert (2*min(book,key=abs)**2)**2 == 4
    # Positive diagonal scaling, ternary ties toward zero or up.
    def diag(products, up):
        possible = {0}
        for p in products:
            cuts = {Q(1,2), 2*p}
            samples = cuts | {sum(cuts)/len(cuts), min(cuts)/2, 2*max(cuts)}
            values = {int(min(t,p/t)>=Q(1,2) if up else min(t,p/t)>Q(1,2))
                      for t in samples if t>0}
            possible = {x+y for x in possible for y in values}
        return min((z-sum(products))**2 for z in possible)
    assert diag([Q(3,4),0,0],False) == Q(1,16)
    assert diag([Q(1,4)]*3,False) == Q(9,16)
    assert diag([Q(1,4)]*3,True) == Q(1,16)
    print("C4 unconstrained alphabet 1, forced zeros 4, diagonal tie 9/16 to 1/16")

    def mult(a,b):
        return [[dot(row,col) for col in zip(*b)] for row in a]
    v = [[1,t,t*t] for t in (1,2,3)]
    first, second = [], []
    for i in (3,4):
        x = [[t**j for t in (1,2,i)] for j in range(4)]
        def change(t):
            return [[1,0,0],[0,1,0],[1,1,t]] if i==3 else [[t,1,1],[0,1,0],[0,0,1]]
        y = mult(change(0),v)
        assert min(map(min,y))>0
        first.append(mult(x,y))
        second.append(mult(x,list(zip(*x))))
        errors = []
        for t in (Q(1,10), Q(1,20)):
            inv = ([[1,0,0],[0,1,0],[-1/t,-1/t,1/t]] if i==3 else
                   [[1/t,-1/t,-1/t],[0,1,0],[0,0,1]])
            u = mult(x, change(t))
            assert mult(u, mult(inv,list(zip(*x)))) == second[-1]
            errors.append(sum((a-b)**2 for a,b in zip(sum(first[-1],[]),sum(mult(u,v),[]))))
        assert errors[0] == 4*errors[1] > 0
    assert [rank(x) for x in first+second] == [2,2,3,3]
    assert rank(sum(first,[])) == 3 and rank(sum(second,[])) == 4
    # The stacked first means of the five-slot routing failure are an isometry.
    rows = [(1,0,0),(0,1,0),(0,0,0),(0,0,1)]
    assert mult(list(zip(*rows)),rows) == [[1,0,0],[0,1,0],[0,0,1]]
    assert rank(rows) == 3 and rank([u[:2] for u in rows]) == 2
    print("Matrix ranks 2+2 span 3, 3+3 span 4, routed isometry rank 3 at width 2")


def training():
    mixed = read("../tc-decision-sprint/t-template.json")["mixed"]
    assert mixed["early_yes"] == mixed["early_no"] == 24
    assert mixed["exact_scores"] == 2 and mixed["guards"] == 50 and mixed["validation_rows"] == 18
    assert (mixed["setup_entries"],mixed["candidate_products"],
            mixed["baseline_candidate_products"]) == (54,36,900)
    rows = read("reports/selection.json")["rows"]["final"]
    assert len(rows)==26 and all(0<r["ranking"]["inversions"]<=504 for r in rows)
    assert sum(r["gates"]["uniform"]["approve"] for r in rows)==19
    assert sum(r["ranking"]["overlap"]<12 for r in rows)==1
    print("T template 48 early and 2 exact, 36/900 products. Final orders 26 Kendall, 0 exact")

    clocks = read("reports/path-clock.json")
    for name, digest in clocks["code"].items():
        assert sha256((BASE/"t"/name).read_bytes()).hexdigest()==digest
    grid = [Q(i,256) for i in range(257)]
    total = examined = probes = peak = trials = 0
    saved = read("reports/paths.json")["rows"]
    for row, timing in zip(saved,clocks["rows"],strict=True):
        i = timing["idx"]
        assert i == row["idx"]
        four = read(f"t/four/four-{i:02d}.json",timing["four_sha256"])
        orig = read(f"t/panels/final-{i:02d}.json",timing["final_sha256"])
        assert four["canonical"]==timing["final_sha256"]
        x = [[Q(d/sqrt(ref[0])) for d in dots[1:5]]
             for ref,dots in zip(orig["full"]["rows"],four["dots"]["full"],strict=True)]
        assert len(x)==64
        for ray, rec in enumerate(row["cutoff"]["paths"]):
            # Scale independently per row by a positive denominator.
            lines = []
            for vals in x:
                mid = sum(vals)/4
                den = max(mid.denominator,vals[ray].denominator)
                lines.append((int(mid*den),int((vals[ray]-mid)*den)))
            assert all(b for a,b in lines)
            roots = [(Q(-a,b), b>0, j) for j,(a,b) in enumerate(lines)]
            ordered = [j for _,_,j in sorted(roots)]
            cuts = sorted({Q(0),Q(1)} | {q for q,_,_ in roots if 0<q<1})
            tests = set(grid+cuts+[(l+r)/2 for l,r in zip(cuts,cuts[1:])])
            assert len(tests)==rec["verified_requests"]
            masks, calls = {}, {}
            for t in tests:
                def yes(j):
                    a,b = lines[j]
                    return a*t.denominator+b*t.numerator>0
                def stopped(j):
                    calls[t] += 1
                    return yes(j)==(lines[j][1]<0)
                calls[t] = 0
                k = bisect_left(ordered,True,key=stopped)
                masks[t] = sum(1<<j for j in range(64) if yes(j))
                assert masks[t] == sum(1<<j for z,j in enumerate(ordered)
                                       if (z<k)!=(lines[j][1]<0))
            assert sum(calls[t] for t in grid)==rec["grid_sorted"]
            assert max(calls.values())==rec["all_worst"]
            peak = max(peak,max(calls.values()))
            probes += rec["grid_sorted"]
            total += 1
            examined += len(tests)
            digest = sha256(b"".join(masks[t].to_bytes(8,"little") for t in grid)).hexdigest()
            selected = [a for a in timing["attempts"] if a["ray"]==ray]
            assert sorted(a["round"] for a in selected)==[0,1,2]
            for log in selected:
                runs = {r["method"]:r for r in log["runs"]}
                assert len(runs)==5
                assert all(r["digest"]==digest and r["center"]==masks[Q(1,2)]
                           for r in runs.values())
                single = {k:r["setup_ns"]+r["one_ns"] for k,r in runs.items()}
                assert all(single["direct"]<v for k,v in single.items() if k!="direct")
                trials += 1
    assert (total,examined,probes,peak,trials)==(104,31440,160540,7,312)
    print("T paths, distinct requests, peak probes, grid probes", total, examined, peak, probes)
    print("T timed five-way comparisons including setup, direct single-use wins",trials)


def certify_rows(rows, meta, archive_hash):
    # Check the six requests. The base is cheapest-second, with first breaking ties.
    info = read(f"shared/midpoints/midpoint-{meta['pos']:03d}.json",meta["proof_sha256"])
    assert info["table"]==archive_hash
    a = b = 0
    trades = []
    for row in rows:
        (x,y),(z,w) = sorted(row,key=lambda r:r[::-1])
        a += x
        b += y
        if z<x:
            assert w>y
            trades.append((w-y,x-z))
    trades.sort(key=lambda t: Q(t[1],t[0]), reverse=True)
    costs = [0]
    gains = [0]
    for c,v in trades:
        costs.append(costs[-1]+c)
        gains.append(gains[-1]+v)
    # Below b nothing is feasible. The endpoints separately minimize each task.
    assert b == sum(min(row[0][1],row[1][1]) for row in rows)
    assert a-gains[-1] == sum(min(row[0][0],row[1][0]) for row in rows)
    for mode in (0,1):
        assert b+costs[-1] <= sum(row[mode][1] for row in rows)

    budget = b+Q(costs[-1],2)
    assert budget == Q(info["budget"]) == Q(meta["second_budget"])
    mask = int(info["proof"]["candidate"],16)
    assert mask.bit_length()<=len(rows)
    first,second = map(sum,zip(*(pair[(mask>>j)&1] for j,pair in enumerate(rows))))
    assert second<=budget and first==meta["first"]
    allowance = int(budget)-b
    # Closed-form priced sum from two prefix arrays. Adjust only fixed items.
    tree = info["proof"]["tree"]
    seen = set()
    todo = [(0,{})]
    while todo:
        j,fixed = todo.pop()
        assert 0<=j<len(tree) and j not in seen
        seen.add(j)
        token = tree[j]
        if isinstance(token,list):
            i,child = token
            i -= 1
            assert i not in fixed and 0<=i<len(trades)
            for bit in (0,1):
                todo.append((child+bit, fixed | {i:bit}))
        elif token==-1:
            assert sum(trades[i][0]*v for i,v in fixed.items())>allowance
        else:
            if token==0:
                pivot = len(trades)
                d,u = 1,0
            else:
                pivot = -token-2
                assert 0<=pivot<len(trades)
                d,u = trades[pivot]
            value = d*gains[pivot]+u*(allowance-costs[pivot])
            for i,bit in fixed.items():
                c,v = trades[i]
                z = d*v-u*c
                value += bit*z-max(0,z)
            assert value//d <= a-first
    assert len(seen)==len(tree)
    return len(tree)


def tile_curve(rows, answer):
    # Enumerate all combinations after dropping componentwise dominated options.
    viable = []
    for i in range(0,len(rows),64):
        options = [tuple(map(sum,zip(*(r[k] for r in rows[i:i+64])))) for k in (0,1)]
        x,y = sorted(options)
        viable.append((x,y) if x[0]<y[0] and x[1]>y[1] else (min(options),))
    totals = set()
    for assignment in product(*viable):
        first,second = map(sum,zip(*assignment))
        totals.add((second,first))
    frontier = []
    for b,a in sorted(totals):
        if not frontier or a<frontier[-1][1]:
            frontier.append((b,a))
    assert frontier==[(b,a) for b,a,_ in answer]
    for b,a,hexmask in answer:
        mask = int(hexmask,16)
        assert mask.bit_length()<=len(viable)
        assert tuple(map(sum,zip(*(r[mask>>(j//64)&1] for j,r in enumerate(rows))))) == (a,b)
    return len(frontier)


def calibration():
    banks = read("shared/tables/capture.json")["banks"]
    packs = read("reports/pack.json")["records"]
    census = read("reports/census.json")["projections"]
    proofs = read("reports/midpoint.json")["rows"]
    raw, encoded = {}, {}
    capture = sha256((BASE/"shared/tables/capture.json").read_bytes()).hexdigest()
    bounds = Counter()
    sizes = curves = stopped = vertices = nodes = coefficients = 0
    for i,(r,old,new) in enumerate(zip(packs,census,proofs,strict=True)):
        assert r["pos"] == old["pos"] == new["pos"] == i
        assert old["tiled"]["completed"] and new["first"]==new["first_bound"]
        assert old["row"]["completed"] == (new["status"]=="match")
        stopped += int(new["status"]=="new")
        key = banks[r["bank"]]
        m,k = r["shape"]
        assert raw.setdefault(key,128*k)==128*k==r["raw"]
        g = (m+63)//64
        overhead = 2*(k-1).bit_length()
        a,b = 1046+(32*m-1).bit_length()+overhead, 517+overhead
        bound = 56+(2*a+7)//8+(2*g*b+7)//8
        assert bound==r["bound"]
        bounds[key] += bound
        packet = (BASE/f"shared/sketches/projection-{i:03d}.q4").read_bytes()
        assert sha256(packet).hexdigest()==r["sha256"]
        assert sha256(packet[:-32]).digest()==packet[-32:]
        assert len(packet)==r["sketch"]<=bound
        sizes += len(packet)
        curves += r["curve"]
        archive = (BASE/f"shared/tables/projection-{i:03d}.json.gz").read_bytes()
        assert sha256(archive).hexdigest()==r["archive"]
        rec = json.loads(gzip.decompress(archive))
        assert rec["pos"]==i and rec["bank"]==r["bank"] and rec["run"]["capture"]==capture
        costs = rec["costs"]
        assert encoded.setdefault(key,costs["x_sha256"])==costs["x_sha256"]
        step = costs["gcd"]*Q(2)**costs["unit"]
        rows = costs["rows"]
        assert len(rows)==m and step==Q(new["tick"])
        nodes += certify_rows(rows,new,r["archive"])
        vertices += tile_curve(rows,rec["results"]["tiled"]["deterministic"])
        tag,n,width,groups,u,w,v,h = struct.unpack(">4sIIIHHHH",packet[:24])
        assert (tag,n,width,groups)==(b"Q4E1",m,k,g)
        split = 24+(2*w+7)//8
        base = int.from_bytes(packet[24:split],"little")
        diff = int.from_bytes(packet[split:-32],"little")
        for j in range(2):
            offset = ((base>>(w*j))%(2**w))*Q(2)**(u-532)
            ds = [(diff>>(h*(2*t+j)))%(2**h) for t in range(g)]
            changes = [(-1)**(d%2)*(d//2)*Q(2)**(v-313) for d in ds]
            assert offset==sum(r[0][j] for r in rows)*step
            for t,change in enumerate(changes):
                assert change==sum(r[1][j]-r[0][j] for r in rows[64*t:64*(t+1)])*step
            if i==9:
                for mask in range(2**g):
                    answer = offset+sum(changes[t] for t in range(g) if mask>>t&1)
                    direct = sum(pair[mask>>(z//64)&1][j] for z,pair in enumerate(rows))
                    assert answer==direct*step
        coefficients += 1+g
        if i==158:
            exact = new["first"]*Q(new["tick"])
            assert round(exact,6)==Q("994.637696")
    assert all(bounds[k]<b for k,b in raw.items())
    totals = len(packs), len(raw), sum(raw.values()), sum(bounds.values()), sizes, curves
    assert totals==(168,96,23199744,693432,115420,28058) and stopped==7
    print("C projections, banks, distinct bytes, bound, signed packets, estimated curve",*totals)
    assert (coefficients,vertices,nodes)==(4920,540,61866)
    print("C coefficient pairs, deterministic tile vertices, midpoint proof nodes",coefficients,vertices,nodes)
    print("C position 9 all four masks on both tasks passed. Seven later midpoint proofs")


def resources():
    first = read("checks/worker.json")
    last = read("checks/worker-close.json")
    assert sha256((BASE/"checks/worker.json").read_bytes()).hexdigest()==last["snapshot"]
    totals, blocked = Counter(), Counter()
    count = samples = files = scripts = initial = 0
    shared = "capture deficiency fixed linear lowbits obstruction private quant shear tree wire".split()
    for data, summary in [(first,(25588304,2.54,0)), (last,(28790776,0.43,0))]:
        passed = []
        for label, events in data["jobs"].items():
            phase = label.rstrip("0123456789")
            branch = "new" if data is last else "shared" if phase in shared else "selection"
            times = [int(datetime.fromisoformat(e["utc"]).timestamp())*10**9 for e in events]
            end = max(data["files"][label+ext]["modified"] for ext in (".out",".log"))
            assert times==sorted(times) and times[-1]<=end<1798105800*10**9
            span = end-times[0]
            totals[branch] += span
            totals[branch+" jobs"] += 1
            if label.startswith("fusedpoint"):
                totals["points"] += span
            for j,e in enumerate(events):
                gpu = e["gpu_pct"]>=15
                psi = e["full_avg10"]!="0.00"
                assert e["available_kib"]>=20*1024**2 and e["load1"]<4
                assert e["pass"]== (not (gpu or psi))
                if e["pass"]:
                    passed.append(e)
                else:
                    assert j==len(events)-1 and data is first
                    blocked[gpu,psi] += 1
                    initial += int(j==0)
            count += 1
            samples += len(events)
        files += sum(not p.endswith((".log",".out")) for p in data["files"])
        scripts += len(data["scripts"])
        assert (min(e["available_kib"] for e in passed), max(e["load1"] for e in passed),
                max(e["gpu_pct"] for e in passed))==summary
    assert (count,samples,files,scripts)==(125,1965,2324,64)
    assert blocked == {(True,False):16,(False,True):35,(True,True):1} and initial==4
    assert [totals[k+" jobs"] for k in ("selection","shared","new")]==[94,27,4]
    totals["combined"] = totals["shared"] + totals["new"]
    seconds = [round(totals[k]/10**9,3) for k in ("selection","shared","new","combined","points")]
    assert seconds==[24207.851,1286.667,27.019,1313.686,1.738]
    local = read("checks/offline-times.json").values()
    runs = len(local),round(sum(r["wall_s"] for r in local),3),max(r["peak_rss_bytes"] for r in local)
    assert runs==(24,40.533,114130944)
    print("Worker attempts, samples, blocked, initially blocked",count,samples,sum(blocked.values()),initial)
    print("Spans selection, first shared, added, combined shared, final point jobs",*seconds)
    print("Selected offline runs, seconds, largest peak RSS in bytes",*runs)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    scalar()
    forced()
    geometric()
    training()
    calibration()
    resources()

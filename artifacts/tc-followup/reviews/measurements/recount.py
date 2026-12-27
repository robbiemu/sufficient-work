"""Read stored numerical tables and priorities only. Keep all comparisons exact."""
from collections import Counter, defaultdict
from fractions import Fraction
from gzip import decompress
from itertools import combinations
from json import loads
from math import copysign, sqrt
from pathlib import Path

X = Path(__file__).resolve().parents[2]
O = X.parent / "tc-overnight"
S, P = X / "selection", X / "plans"
ids = list(range(64))
queries = ("single", "average")
positions = {(i, j): 68*i-i*(i+1)//2+j for i in range(68) for j in range(i, 68)}


def read(path):
    raw = path.read_bytes()
    return loads(decompress(raw) if path.suffix == ".gz" else raw)


def packed(values):
    # All stored binary64 numbers here have denominators dividing 2**192.
    out = []
    for z in values:
        a, b = z.as_integer_ratio()
        assert b <= 1 << 192
        out.append(a << (193-b.bit_length()))
    return out


def angle(x, z, y):
    assert min(x, y) > 0 and z*z <= x*y
    return copysign(sqrt(z*z/(x*y)), z), z >= 0 and 25*z*z >= 16*x*y


def add(*tables):
    return list(map(sum, zip(*tables, strict=True)))


def query_sum(g, q):
    return sum(g[positions[min(i, j), max(i, j)]] for i in q for j in q)


def order(g, q):
    assert query_sum(g, q) > 0
    def key(i):
        d = sum(g[positions[i, j]] for j in q)
        n = g[positions[i, i]]
        assert n > 0
        return -Fraction(d*abs(d), n), i
    return sorted(ids, key=key)


def cosines(g, a, b):
    # Both means use full coordinates. Expand against the whole-pool indicator.
    a, b = set(a[:16]), set(b[:16])
    def bilinear(l, r):
        return sum(g[positions[min(i, j), max(i, j)]] for i in l for j in r)
    aa, ab, bb = bilinear(a, a), bilinear(a, b), bilinear(b, b)
    u, v, w = bilinear(a, ids), bilinear(b, ids), bilinear(ids, ids)
    return angle(16*aa-8*u+w, 16*ab-4*(u+v)+w, 16*bb-8*v+w), angle(aa, ab, bb)


def record(label, name, a, b, perm, angles, target, direct=False):
    assert sorted(perm) == ids
    pos = {j:i for i,j in enumerate(b)}
    edges = [(i,j) for i,j in combinations(a, 2) if pos[i] > pos[j]]
    sample = set(perm[:32])
    k = None if direct else sum(i in sample and j in sample for i,j in edges)
    h = len(set(a[:16]) & set(b[:16]))
    (c, ok), (r, raw) = angles
    assert (len(edges), h) == (target["m"], target["overlap"])
    good = (len(edges) <= 504, h >= 12, h == 16, ok, raw)
    for x, flag, key in [(c, ok, "cos"), (r, raw, "raw")]:
        assert abs(x-target[key]) < 1e-10 and flag == (target[key] >= .8)
        delta.append(abs(x-target[key]))
        margins.append(abs(x-.8))
    rows[label].append((name, k, good))
    if k in (49, 50, 51):
        print("+", label, name, k, len(edges), h, f"{c:.6f}", f"{r:.6f}")
    return k, good


def separate(label, name, a, b, draw, good, part):
    # Directly compare the last sampled insider with the first sampled outsider.
    inside = set(a[:16])
    assert cosines(part, a, a)[0][1]
    for gate, s, t, j in [("recall",9,22,1), ("exact",16,46,2),
                          ("direction",16,46,3), ("thinned",16,16,3)]:
        perm = draw["exact" if gate == "direction" else gate]
        assert sorted(perm) == ids and 0 <= draw["coin"] < 40
        bot = max([b.index(i) for i in perm if i in inside][:s])
        top = min([b.index(i) for i in perm if i not in inside][:t])
        released = bot < top and (gate != "thinned" or draw["coin"] < 3)
        gates[label+" "+gate].append((good[j], released, s+t if released else 64))
        if released and not good[j]:
            assert gate == "exact" and name == "common0" and max(map(b.index, inside)) == 16
            extra = sorted(inside-set(b[:16]))
            missed = sorted(set(b[:16])-inside)
            omitted = [i for i in perm if i not in inside][t:]
            assert missed == [42] and extra == [28] and omitted == [12,42]
            print("false exact", label, name, "extra",extra,"missed",missed,
                  "omitted",omitted,"pass probability 2/48")


def originals():
    bank = read(O/"reports/selection.json")["rows"]["final"]
    draw = read(O/"plans/draws.json")
    for i in range(26):
        name = f"final-{i:02}"
        z = read(O/"t/panels"/(name+".json"))
        assert z["subject"] == draw["final"][i] == bank[i]["task"]
        def keys(method):
            v = z[method]
            assert v["query"]["norm2"] > 0 and all(x[0] > 0 for x in v["rows"])
            return sorted(ids, key=lambda j:(-v["rows"][j][2], j))
        a, b = keys("head"), keys("full")
        m = [packed(row) for row in z["direction"]["gram"]]
        def update(s):
            x, y = (m[j][j]+s*(m[0][0]-m[0][j]-m[j][0]) for j in [1,2])
            z = m[1][2]+s*(m[0][0]-m[1][0]-m[0][2])
            return angle(x,z,y)
        perm = draw["pilots"][z["subject"]]["order"]
        t = bank[i]
        target = dict(m=t["ranking"]["inversions"], overlap=t["ranking"]["overlap"],
                      cos=t["centered"], raw=t["raw"])
        k, _ = record("Qwen final original head", name, a,b,perm,(update(1),update(0)),target)
        assert t["gates"]["uniform"] == dict(discordant=k, approve=k<=48, probes=32)
        old[name] = (z["subject"],a,b,set(perm[:32]))
        if k <= 48 and target["overlap"] < 12:
            print("Qwen recall miss", name, k, target["overlap"])


def panels(bank, keys, folder, stem, draws):
    data = read(S/"results"/(bank+".json"))["rows"]
    tied = bank == "energy-qwen"
    assert all(set(data[q]) == set(keys) for q in queries)
    for i, name in enumerate(keys):
        z = read(S/folder/(stem.format(name)+".json.gz"))
        g = list(map(packed, z["grams"]))
        assert all(len(v)==2346 for v in g)
        d = (len(g)-(4 if tied else 3))//2
        assert d in (6,12,24)
        full = add(*g)
        layers = []
        if folder == "fresh" or (folder == "transfer" and not name.endswith("0")):
            model = bank.split("-")[1]
            groups = read(S/"depth"/f"{model}-{name}.json.gz")["grams"]
            layers = [tuple(map(packed,layer[:2])) for layer in groups]
        def suffix(j):
            return [0]+([2] if j and not tied else [])+list(range(len(g)-2*j,len(g)))
        for qi, query in enumerate(queries):
            q = range(64, 65 if qi == 0 else 68)
            ref = order(full, q)
            info = data[query][name]
            energy = [query_sum(v,q) for v in g]
            if tied:
                energy[2] = 0
                perm = draws[i][qi]
            elif folder == "fresh":
                perm = draws[name][query]
            else:
                draw = draws[name+"-"+query]
                perm = draw["kendall"]
            depth = next((j for j in range(d) if
                          10*sum(energy[l] for l in suffix(j))>=9*sum(energy)),d)
            assert depth == info["info"]["selected_depth"] and min(energy) >= 0
            masks = dict(head=[0],attention=[0,len(g)-4,len(g)-2],suffix=suffix(d//3),
                         chosen=suffix(depth) if depth < d else None)
            detail = {}
            for method, mask in masks.items():
                u = info["methods"][method]
                part = full if mask is None else add(*(g[j] for j in mask))
                a = order(part, q)
                assert u["selected"]==a[:16] and u["reference"]==ref[:16]
                label = f"{bank} {query} {method}"
                k, good = record(label,name,a,ref,perm,cosines(full,a,ref),u["target"],mask is None)
                detail[method] = (k,good[0])
                assert u["pre"] == ("query" if mask is None else None)
                assert u["inversions"] == k and u["pilot"] == (k is not None and k<=48)
                if tied and qi==0 and method=="head":
                    subject, h, f, before = old[name]
                    assert (z["subject"],a,ref)==(subject,h,f)
                    common.append(len(before & set(perm[:32])))
                if folder=="grams" and method in ("head","attention") and int(name.split("-")[0][-1])>=2:
                    rows[f"held 2-7 {query} {method}"].append(rows[label][-1])
                    if method=="attention":
                        separate(f"held {query} attention",name,a,ref,draw,good,part)
                if folder=="grams" and method=="head":
                    separate(f"primary {query} head",name,a,ref,draw,good,part)
                if folder=="transfer" and method!="chosen":
                    separate(f"{bank[7:]} {query} {method}",name,a,ref,draw,good,part)
            if folder=="transfer":
                cuts = [("head",25), ("attention",40), ("suffix",25)]
                which = next((m for m,t in cuts if detail[m][0]<=t),"full")
                assert which=="full" or detail[which][1]
                series = (bank[7:], query)
                adaptive[series][which] += 1
                eligible[series] += which=="full" and any(detail[m][1] for m,_ in cuts)
            if layers:
                lines(model,folder,name,q,query,full,g[0],perm,layers)


def lines(model,folder,name,q,query,full,head,perm,layers):
    label = model+"-"+name
    all_lines = add(*(a for a,_ in layers))
    chosen = head
    for a,_ in layers[::-1]:
        if 10*query_sum(chosen,q) >= 9*query_sum(full,q):
            break
        chosen = add(chosen,a)
    else:
        chosen = full
    proxies = dict(head=head,control=add(head,*(b for _,b in layers)),
                   last2=add(head,layers[-2][0],layers[-1][0]),all=add(head,all_lines),
                   choice=chosen,omit=[x-y for x,y in zip(full,all_lines,strict=True)])
    b = order(full,q)
    for method, v in proxies.items():
        a = order(v,q)
        t = depth[model][folder]["rows"][name]["queries"][query]["test"][method]
        assert (t["first"],t["reference"])==(a[:16],b[:16])
        k, _ = record(f"key lines {query} {method}",label,a,b,perm,cosines(full,a,b),t,v is full)
        assert t["pilot"] == (v is not full) and (k is None or t["sub"]==k)


def check():
    output = [" ".join(line.split()) for line in (X/"reports/measurements.txt").read_text().splitlines()]
    def totals(group, misses):
        return "/".join(str(sum(g[i]!=misses for g in group)) for i in range(5))
    for label, bank in rows.items():
        n = len(bank)
        tried = [(k,g) for _,k,g in bank if k is not None]
        fields = [label,n,n-len(tried),totals([g for _,g in tried],False)]
        for cutoff in [48,51]:
            passed = [g for k,g in tried if k<=cutoff]
            assert all(g[0] for g in passed)
            fields.extend([len(passed), n-len(passed), 64*n-32*len(passed), totals(passed,True)])
        line = " ".join(map(str,fields))
        if label.endswith(" omit") and line not in output:
            print("extra comparison", line)
        else:
            assert line in output, line
    for label, bank in gates.items():
        n = len(bank)
        fields = [label,n,sum(g for g,_,_ in bank),sum(a for _,a,_ in bank),
                  sum(a and not g for g,a,_ in bank),sum(not a for _,a,_ in bank),
                  sum(t for _,_,t in bank)]
        assert " ".join(map(str,fields)) in output, label
    for series,v in adaptive.items():
        line = " ".join([*series, "adaptive", str(dict(sorted(v.items()))),"wrong 0 full",
                         str(32*(16+v["full"]))])
        assert line in output, line
        print(line,"eligible refusals",eligible[series])
    for k in [48,51]:
        first,later = ({i for i,x,_ in rows[label] if x<=k} for label in
                        ["Qwen final original head","energy-qwen single head"])
        print(k,"Qwen old new",len(first),len(later),"old only",sorted(first-later),"new only",sorted(later-first))
    print("Qwen 26 identical first-query order pairs, 32-ID overlap",min(common),max(common))
    print("Compared",len(rows),"uniform series incl held subsets and omit,",len(gates),"stratified")
    print("Max absolute cosine difference",f"{max(delta):.3g}","min distance from 0.8",f"{min(margins):.3g}")


if __name__=="__main__":
    assert __debug__
    old, rows, gates = {}, defaultdict(list), defaultdict(list)
    delta, margins, common = [], [], []
    adaptive, eligible = defaultdict(Counter), Counter()
    depth = read(S/"results/depth-report.json.gz")
    print("Changes at 51 by bank, query, proxy, request, sample, total, hits, centered, raw")
    originals()
    panels("energy-qwen", list(old), "qwen", "{}", read(P/"query-policy-draws.json"))
    primary = [s+str(j)+"-"+l for s in ["easy","challenge","openbook","hellaswag"]
               for j in range(8) for l in ["letter","text"]]
    panels("energy-primary",primary,"grams","{}",read(P/"draws.json"))
    for m in ["70","160"]:
        transfer = [s+str(j) for s in ["common","quartz","wiki","program"] for j in range(4)]
        panels("energy-"+m,transfer,"transfer",m+"-{}",read(P/"transfer-draws.json"))
        panels("fresh-"+m,["bool","math","extract","same"],"fresh",
               m+"-{}-reference-reference",read(P/"fresh-draws.json"))
    check()

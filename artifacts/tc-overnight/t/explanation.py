"""Retrospective label and tie decompositions. These never authorize selection."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import comb

from selection import HERE, STAGES, SIZES, read, digest, file, panel, setup, stats, totals

CLASSES = HERE / "token-classes.json"
CLASSES_SHA = "cf507c6205ba842212c03f5119ecd2975f5ab069ef2137e6548f89a5759ce00d"
KINDS = ("head", "full")
SEGMENTS = ("all", "same_label", "other_label", "both_query", "only_one_query", "neither_query")


def quota(labels, h, f, k):
    """H and F are permutations of candidate ids. Keep each order's label sequence."""
    n = len(labels)
    assert 0 < k <= n and sorted(h) == sorted(f) == list(range(n))
    counts = Counter(labels)
    sh, sf = (Counter(labels[i] for i in a[:k]) for a in (h, f))
    common = sum(max(0, sh[c]+sf[c]-nc) for c, nc in counts.items())
    upper = sum(min(sh[c], sf[c]) for c in counts)
    mean = sum(Q(sh[c]*sf[c], nc) for c, nc in counts.items())
    assert common <= len(set(h[:k]) & set(f[:k])) <= upper
    assert common <= mean <= upper
    # Uniformly permute the rows of each class into F's slots of that class,
    # independently across classes. H stays fixed.
    ch, cf = (Counter((labels[i], labels[j]) for i, j in combinations(a, 2))
              for a in (h, f))
    inv = Q(sum(comb(nc, 2) for nc in counts.values()), 2)
    for c, d in combinations(counts, 2):
        inv += Q(ch[c, d]*cf[d, c]+ch[d, c]*cf[c, d], counts[c]*counts[d])
    return dict(lower=common, upper=upper, mean_hits=str(mean), mean_inversions=str(inv),
                mean_tau=str(1-2*inv/comb(n, 2)))


def pair_stats(r, ids):
    y = r["labels"][1:]
    q = r["labels"][0]
    tally = {k:Counter(dict(pairs=0, bad=0, head_tie=0, full_tie=0, tied_both=0,
                            strict=0, strict_bad=0, distinct=0, distinct_bad=0,
                            same_input=0, same_input_label=0)) for k in SEGMENTS}
    scores = {k:[v[2] for v in r[k]["rows"]] for k in KINDS}
    rows = {}
    for k in KINDS:
        v = scores[k]
        a = r[k]["order"]
        positions = [rank for rank, i in enumerate(a) if y[i] == q]
        rows[k] = dict(triples=len(set(map(tuple, r[k]["rows"]))), scores=len(set(v)),
                       comparison_tie=v[a[15]] == v[a[16]],
                       complete_label_prefix=positions==list(range(len(positions))))
    reuse = {k:0 for k in KINDS}
    for i, j in combinations(range(len(y)), 2):
        earlier = {k:scores[k][i] >= scores[k][j] for k in KINDS}
        equal = {k:scores[k][i] == scores[k][j] for k in KINDS}
        bad = earlier["head"] != earlier["full"]
        strict = not any(equal.values())
        same = ids[i] == ids[j]
        same_lab = y[i] == y[j]
        if same and same_lab:
            for k in KINDS:
                reuse[k] += r[k]["rows"][i] != r[k]["rows"][j]
        sub = ("neither_query", "only_one_query", "both_query")[(y[i]==q)+(y[j]==q)]
        for section in ("all", "same_label" if same_lab else "other_label", sub):
            tally[section].update(dict(pairs=1, bad=int(bad), head_tie=equal["head"],
                                       full_tie=equal["full"], tied_both=all(equal.values()),
                                       strict=strict, strict_bad=bad and strict, distinct=not same,
                                       distinct_bad=bad and not same, same_input=same,
                                       same_input_label=same and same_lab))
    assert tally["all"]["bad"] == r["metrics"]["ranking"]["inversions"]
    assert tally["all"]["pairs"] == 2016
    return dict(pairs=tally, scores=rows, changed_triples_same_labeled_input=reuse)


def first_indices(seq):
    assert len(seq)==65 and all(type(x) is int and 0 <= x <= i and seq[x]==x
                                for i, x in enumerate(seq))


def layer_inputs(x, r):
    y = r["labels"]
    info = r["inputs"]
    assert (x["stage"], x["idx"], x["subject"]) == (r["stage"], r["idx"], r["subject"])
    for k in ("raw","pieces","ids"):
        first_indices(x[k])
    # Equal text implies equal token pieces, then equal capped tokens.
    for a, b in (("raw","pieces"), ("pieces","ids")):
        assert all(x[b][x[a][i]] == x[b][i] for i in range(65))
    assert max(Counter(x["ids"][1:]).values()) == x["max_multiplicity"]
    assert len(x["lengths"]) == len(x["keep"]) == len(x["truncated"]) == 65
    marker, rem = divmod(info["original_tokens"]-sum(map(sum,x["lengths"])),65)
    assert not rem and 0 < marker <= 58
    assert sum(map(sum,x["keep"]))+65*marker == info["input_tokens"]
    for full, keep, t in zip(x["lengths"],x["keep"],x["truncated"],strict=True):
        assert len(full) == len(keep) == 5
        assert all(0 <= a <= b for a,b in zip(keep,full,strict=True))
        assert min(sum(full)+marker, 64) == sum(keep)+marker
        assert t is (sum(full)+marker > 64)
    assert sum(x["truncated"]) == info["truncated"]
    counts = {k:len(set(x[k][1:])) for k in ("raw","pieces","ids")}
    counts.update(labeled=len(set(zip(x["ids"][1:],y[1:],strict=True))),
                  query=sum(v==0 for v in x["ids"][1:]),
                  query_labeled=sum(v==0 and lab==y[0] for v,lab in zip(x["ids"][1:],y[1:],strict=True)),
                  truncated_candidates=sum(x["truncated"][1:]),truncated_query=int(x["truncated"][0]))
    return counts


def one(x, d, stage, i):
    c = panel(d, stage, i)
    r = read(file(stage,i))
    assert x["panel_sha256"] == c["sha256"]
    counts = layer_inputs(x,r)
    y = r["labels"][1:]
    h, f = (r[k]["order"] for k in KINDS)
    match = [a==r["labels"][0] for a in y]
    m = sum(match)
    binary, four = quota(match,h,f,16), quota(y,h,f,16)
    assert binary["lower"] <= four["lower"] <= c["ranking"]["overlap"]
    category = ("below" if m<16 else "above" if m>16 else "equal")
    return dict(stage=stage, idx=i, subject=r["subject"],counts=counts, match=m,category=category,
                selected_matching=c["labels_in_top"], binary=binary, four=four,
                overlap=c["ranking"]["overlap"], label_overlap=c["label_only"]["overlap"],
                label_tau=c["label_only"]["tau"], tau=c["ranking"]["tau"],
                centered=c["centered"], raw=c["raw"], outcomes=c["outcomes"],
                **pair_stats(r,x["ids"][1:]))


def tau(t, name="pairs", bad="bad"):
    return 1-2*t[bad]/t[name] if t[name] else None


def describe(rows):
    assert rows
    segment = {}
    for k in SEGMENTS:
        rr = [r["pairs"][k] for r in rows]
        s = totals(rr)
        strict = ("strict", "strict_bad")
        distinct = ("distinct", "distinct_bad")
        segment[k] = dict(**s, pooled=tau(s), pooled_strict=tau(s,*strict),
                          pooled_distinct=tau(s,*distinct),
                          per_task=stats([tau(t) for t in rr]),
                          strict_per_task=stats([tau(t,*strict) for t in rr]),
                          distinct_per_task=stats([tau(t,*distinct) for t in rr]))
    comp = {}
    for k in ("binary","four"):
        rr = [r[k] for r in rows]
        comp[k] = dict(forced_threshold=sum(a["lower"]>=12 for a in rr),
                       forced_exact=sum(a["lower"]==16 for a in rr),
                       lower=stats([a["lower"] for a in rr]),
                       label_shuffle_hits=stats([float(Q(a["mean_hits"])) for a in rr]),
                       label_shuffle_tau=stats([float(Q(a["mean_tau"])) for a in rr]))
    seen = [r for r in rows if r["binary"]["lower"]<12]
    return dict(n=len(rows),pairs=segment,quota=comp,counts=totals([r["counts"] for r in rows]),
                unique_prompts=sum(r["counts"]["ids"]==64 and not r["counts"]["query"] for r in rows),
                split=Counter(r["category"] for r in rows),
                max_matching={k:sum(r["selected_matching"][k]==min(r["match"],16) for r in rows)
                              for k in KINDS},
                entire_prefix={k:sum(r["scores"][k]["complete_label_prefix"] for r in rows) for k in KINDS},
                ties_at_cut={k:sum(r["scores"][k]["comparison_tie"] for r in rows) for k in KINDS},
                outcomes=totals([r["outcomes"] for r in rows]),
                **{k:stats([r[k] for r in rows]) for k in ("overlap","tau","centered","raw",
                                                             "label_overlap","label_tau")},
                exact_set=sum(r["overlap"]==16 for r in rows),
                label_passes=sum(r["label_overlap"]>=12 for r in rows),
                not_forced=dict(n=len(seen), passes=sum(r["overlap"]>=12 for r in seen),
                                label_passes=sum(r["label_overlap"]>=12 for r in seen)),
                changed=totals([r["changed_triples_same_labeled_input"] for r in rows]))


def main():
    assert __debug__ and digest(CLASSES)==CLASSES_SHA
    inp = read(CLASSES)
    assert inp["source"] == digest(HERE/"night_duplicates.py")
    base = read(file("development",0))["run"]
    fields = ["checkpoint","data_sha256","draw_sha256","guard_sha256","label_ids","panels_sha256",
              "revision","threads","torch"]
    assert all(inp["meta"][k] == base[k] for k in fields)
    d = setup()
    keys = [(s,i) for s,n in zip(STAGES,SIZES,strict=True) for i in range(n)]
    data = [one(x,d,*key) for x,key in zip(inp["rows"],keys,strict=True)]
    result = {}
    for s in STAGES:
        rr = [r for r in data if r["stage"]==s]
        result[s] = describe(rr)
        groups = {g:[r for r in rr if r["category"]==g] for g in ("below","equal","above")}
        groups["unique"] = [r for r in rr if r["counts"]["ids"]==64 and not r["counts"]["query"]]
        groups["unforced"] = [r for r in rr if r["binary"]["lower"]<12]
        result[s]["groups"] = {k:describe(v) for k,v in groups.items() if v}
    print(json.dumps(dict(token_receipt=CLASSES_SHA,summary=result,rows=data),
                     allow_nan=False,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()

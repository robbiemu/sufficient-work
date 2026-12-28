"""Generate the human-readable calibration ledger, offline and in a fixed order."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from statistics import mean

from analyze import (DIRECT, PRICED, MASK, METHODS, SCREENS, CONDITIONS, HIGHLIGHTS,
                     PAIRS, MODELS, Panel, runs)
from inputs import HERE, capture, read
from ledger import Ledger, category
from replay_paired import assess, compare, passes, winning_orders

NAMES = {"qwen":"Qwen2.5-0.5B","pythia":"Pythia-160M","qwen7":"Qwen2.5-7B"}
ROT = range(4)


def seconds(ns):
    return f"{ns/1e9:.4f}"


def span(ns):
    return f"{seconds(min(ns))}–{seconds(max(ns))}"


def table(header, rows):
    def line(cells):
        assert len(cells) == len(header)
        return "| " + " | ".join(map(str,cells)) + " |"
    return "\n".join([line(header),line(["---"]*len(header)),*map(line,rows)])


def winners(group, methods, tier="free"):
    return " · ".join(f"`{method}` {runs(v)}" for method in methods
                      if (v:=group.wins(method,tier,methods))) or "none"


def hits(counts,tag):
    return " / ".join(f"{counts[tag+'_'+name]:,}" for name in CONDITIONS)


def fallback(group,method):
    arms = group.arms[method]
    # Avoid counting rotations as new independent maps. Require agreement
    # of the counts across the four orders before showing a single value.
    def common(fn):
        values = {fn(a) for a in arms}
        assert len(values)==1
        return values.pop()
    return (common(lambda a:sum(a.falls.values())-a.falls[0]),
            common(lambda a:a.accounted["cap"]),
            common(lambda a:a.accounted["new_stress_fallback"]))


def common_rows(root, panels):
    for model,label in NAMES.items():
        old, fresh = [capture(root,model,c)[0] for c in PAIRS]
        used = set()
        for data in (old,fresh):
            split = data["cohort"]
            prefix = data["inputs"]["prefix"]
            unique = set(prefix)
            counts = Counter()
            unchanged = []
            sizes = []
            for phase in ("dev","hold"):
                p = panels[model,split,phase]
                counts.update(p.total.counts)
                sizes.append(p.common["bf16_input_bytes"])
                unchanged.append(sum(data["banks"][k]==old["banks"][k] for k in data["banks"]
                                     if int(k[1:3]) in p.layers))
            assert sum(sizes)==data["unique_bytes"]
            assert len(data["banks"])==len(set(data["banks"].values()))
            yield (label,split,counts["maps"],len(data["banks"]),len(prefix)-len(unique),
                   len(used & unique),sum(g["truncated"] for g in data["inputs"]["groups"]),
                   "/".join(map(str,unchanged)) if split=="refresh" else "–",
                   f"{sum(sizes):,}",f'{counts["packet"]:,}')
            used.update(unique)


def fixed_capacity(m,k):
    """The shape-only ceiling, including header, digest and both paddings."""
    from decisions import loss_sketch
    g = (m+63)//64
    L = (k-1).bit_length()
    a = 1046 + (32*m-1).bit_length() + 2*L
    b = 517 + 2*L
    fixed = 56 + (2*a+7)//8 + (2*g*b+7)//8
    assert fixed==loss_sketch.fixed_bytes(m,k)
    return fixed


def capacity_rows(root):
    for model,label in NAMES.items():
        depth, _, maps = MODELS[model]
        banks, bounds = {}, Counter()
        for _,bank,m,k in maps.values():
            assert banks.setdefault(bank,128*k)==128*k
            bounds[bank] += fixed_capacity(m,k)
        for split in PAIRS:
            assert depth*sum(banks.values())==capture(root,model,split)[0]["unique_bytes"]
            for layer in range(depth):
                gold = read(root/f"oracle-{model}-{split}/layer-{layer:02}.json.gz")[0]["maps"]
                for tag,(_,bank,m,k) in maps.items():
                    assert gold[tag]["packet_bytes"] <= fixed_capacity(m,k)
        success = depth*sum(bounds[b]<banks[b] for b in banks)
        high = max(banks,key=lambda b:bounds[b]/banks[b])
        yield (label,f"{success}/{depth*len(banks)}",f"{sum(bounds.values())*depth:,}",
               f"{sum(banks.values())*depth:,}",high,f"{bounds[high]:,} / {banks[high]:,}")


def space(root):
    yield """### A check using dimensions alone

Sum the fixed-format capacity for every map reading the same bank. Compare that sum with the bytes for 64 original BF16 vectors counted once. This [shape check](../tc-overnight/shared/loss_sketch.py) predates the cost comparison. It needs no weights or activations. Count each bank once per architecture. Both populations have the same shapes. The last two columns identify the bank using the largest fraction of its input size. The comparison excludes common deployment fields."""
    yield table(("Model","Passes","Capacity B","Input B","Tightest bank","Capacity / input B"),capacity_rows(root))
    per_map = fixed_capacity(4864,896)
    raw = 128*896
    assert per_map*10 < raw <= per_map*11
    yield (f"For a single shared input of width 896, ten maps of 4,864 rows each need at most "
           f"{10*per_map:,} B against {raw:,} B. Eleven require a fixed allocation of {11*per_map:,} B. "
           "The guarantee ends there. A variable-length packet can still fit.")


def selection(root,panels):
    yield """# The calibration comparison in numbers

[Study and interpretation](README.md) · [Original protocol](plan.md) · [Inputs and controls](fixed-inputs.md) · [Regenerate this file](tables.py)

Measured figures come from saved receipts. The separate shape check uses the published dimensions. Times are seconds unless the header gives another unit. A range runs from the smallest to the largest of four method orders on the same projections. A strict comparison uses unrounded nanoseconds paired within each order. The same four passes recur in several views of the data.

## Inputs

The two populations each use 64 last-cue columns per bank. Repeats refer to token prefixes within one population. Overlap counts prefixes shared with the previous population. Identical banks count byte matches at the same address after refresh, split between development and comparison. Even an identical bank is acquired afresh. The BF16 and packet columns cover every layer once."""
    yield table(("Model","Input","Maps","Banks","Repeats","Overlap","Truncated","Identical dev/held",
                 "BF16 bytes","Signed bytes"),common_rows(root,panels))
    yield from space(root)
    yield """## Request mix

The triples count **infeasible / interior / unconstrained** budgets. A ceiling is interior when some mask fits but the first-loss winner without a constraint, including the tie rule, does not. Count each request once, before multiplying by methods or rotations. The repeated 64 requests include the first one. The separate boundary sequence probes each knot at equality and one loss tick to each side."""
    rows = []
    for (m,s,t), p in panels.items():
        c = p.total.counts
        rows.append((NAMES[m],s,t,c["maps"],c["knots"],hits(c,"first"),hits(c,"ordinary"),
                     c["interior_maps"],hits(c,"stress")))
    yield table(("Model","Input","Layers","Maps","Knots","First","All 64","Maps ever interior","Boundary"),rows)
    yield """## Development and comparison

Each entry names methods that beat **every other** applicable certified method in **all four** rotations. The numbers give the complete inclusive ranges of winning prefixes. A missing range means no break-even through 64 requests. Every priced method can also serve a mask. Float has no release guarantee.

The comparison below waives competitors' internal polling and reply encoding. The candidate pays both. The per-model sections give undiscounted component clocks and margins. The candidate also pays the conservative shared preparation charge below, including in comparisons with raw competitors. The stricter cross-model test uses the same candidate, contract and prefix on every held-out refresh."""
    yield table(("Model","Input","Layers","Fastest priced","Fastest mask"),
                [(NAMES[m],s,t,winners(p.total,PRICED),winners(p.total,MASK))
                 for (m,s,t),p in panels.items()])
    yield """### Held-out refresh across all models

The first two results require a win against every applicable certified method with the same output. The next two ask only whether the indicated screen beat every full-precision production route in the five-method direct family. They do not establish superiority to another screen. The last column additionally gives direct controls the search, witness and other discounts described in the accounting notes."""
    def all_wins(k,tier,pool=None):
        ok = set(range(1,65))
        for m in NAMES:
            ok.intersection_update(panels[m,"refresh","hold"].total.wins(k,tier,pool))
        return runs(sorted(ok))
    yield table(("Screen","All, raw","All, free polls and encoding","Direct, raw",
                 "Direct, free polls and encoding","Direct, deeper discount"),
                [(k,all_wins(k,"raw"),all_wins(k,"free"),all_wins(k,"raw",DIRECT),
                  all_wins(k,"free",DIRECT),all_wins(k,"relaxed",DIRECT)) for k in SCREENS])


def prefix_ranges(g,m,pool=None,tier="free"):
    v = [gap for n in range(1,65) for gap in g.gaps(m,n,tier,pool)]
    return f"{min(v)/1e6:+.2f} to {max(v)/1e6:+.2f}"


def reader(p,m,count):
    return span(p.raw_totals(m,count))


def cold(p,book,m,count):
    paid = book.charges(p)["primary"]
    return [paid+a.raw[count-1] for a in p.total.arms[m]]


def combined(a,b,book,m,count):
    assert a.split=="prior" and b.split=="refresh" and a.stage==b.stage
    # Capture each population and obtain the common schedule once.
    shift = book.charges(a)["primary"] + book.charges(b)["forward"] + b.shared
    return [shift+x.raw[count-1]+y.raw[count-1]
            for x,y in zip(a.total.arms[m],b.total.arms[m],strict=True)]


def wins_by_group(groups,method,pool,n=64):
    return sum(min(g.gaps(method,n,"free",pool))>0 for g in groups)


def errors_section(panels):
    yield """## What went wrong without a certificate?

This retrospective check [recomputes both exact losses](analyze.py) for each different wrong mask from the floating control. It leaves the timing comparisons unchanged. Count every request, including repeats, once per pass. The figures are identical in all four orders.

The four categories are disjoint. **Refused** means the answer was infeasible even though some mask fit. **Over** means the returned mask violated the budget. **Dearer** means it fit but its first loss was too high. **Tie** means it achieved the optimum with a larger unsigned mask. Boundary calls deliberately test exact knots and their immediate neighbors. Their error frequencies do not estimate error rates on naturally occurring jobs."""
    rows = []
    for (m,s,t),p in panels.items():
        c = p.total.counts
        for kind,n in (("ordinary",64*c["maps"]),("stress",3*c["knots"])):
            def counts(r):
                v = p.float_errors[r]
                values = tuple(v[kind,f] for f in ("refused","over","dearer","tie"))
                assert sum(values)==p.total.arms["float"][r].accounted[kind+"_wrong"]
                return values
            values, = {counts(r) for r in ROT}
            rows.append((NAMES[m],s,t,kind,n,*values))
    yield table(("Model","Input","Set","Calls","Count","Refused","Over","Dearer","Tie"),rows)


def prefix_section(panels):
    yield """## Preparation shared between projections

The worker finished each projection's 64 calls before the next projection. A later projection can need an activation conversion at its first request that a previous projection paid for only at a later request. Boundary probes run on a copy. [The audit](prefix.py) tracks first use of each half-bank's codes, exact digits and widened values, independently by method and rotation.

The measured columns are sums of the indicated portions of these complete runs. For every aggregate win or margin we also charge the candidate **the whole recorded preparation stage** whenever the prefix omits a conversion that it uses. This can include weight work. We also charge any unassigned time in that product chunk once, covering call overhead. We leave competing methods their lower charges. This bounds omitted components of the recorded bill. It does not predict the timing of a new isolated run. A 64-call total never needs the correction. The layer and family win counts use that endpoint."""
    rows = []
    for (m,s,t),p in panels.items():
        for layer,g in p.layers.items():
            for k,arms in g.arms.items():
                seen = [i+1 for i in range(64) if any(a.carry[i] for a in arms)]
                if seen:
                    affected = [e for e in p.carry if e["layer"]==layer and e["method"]==k]
                    names = sorted({e["producer"] for e in affected})
                    peaks = [max(a.carry) for a in arms]
                    rows.append((NAMES[m],s,t,layer,k,", ".join(names),runs(seen),
                                 f"{max(peaks)/1e6:.6f}"))
    if rows:
        yield table(("Model","Input","Set","Layer","Method","First producer",
                     "Prefixes affected","Largest extra ms in layer"),rows)
    else:
        yield "No shared conversion fell outside the prefix that used it."


def lifecycle(old,p):
    yield """### What changes if both populations need service?

Pair the same rotation, method and prefix on the two populations. A win at a prefix requires a shorter combined clock than **every one of the same five direct methods** in all rotations. Give the direct methods their guard and encoding discounts and let each candidate pay the extra preparation charge. The prior and refreshed schedules use the same previous minimum. The model captures, prior ceiling and input reads apply equally. The final column allows a different best direct method on each population."""
    def joint(method, flexible):
        won = []
        for n in range(64):
            def time(g, k, r):
                a = g.arms[k][r]
                return a.raw[n]+a.carry[n] if k==method else a.free[n]
            def wins(r):
                groups = [old.total,p.total]
                actual = sum(time(g,method,r) for g in groups)
                if flexible:
                    rival = sum(min(time(g,k,r) for k in DIRECT) for g in groups)
                else:
                    rival = min(sum(time(g,k,r) for g in groups) for k in DIRECT)
                return actual < rival
            if all(wins(r) for r in ROT):
                won.append(n+1)
        return runs(won)
    yield table(("Screen","Prior only","Refresh only","Both, one direct method","Both, best per input"),
                [(k,runs(old.total.wins(k,"free",DIRECT)),runs(p.total.wins(k,"free",DIRECT)),
                  joint(k,False),joint(k,True)) for k in SCREENS])


def model_section(panels,book,m):
    label = NAMES[m]
    old,p = (panels[m,s,"hold"] for s in PAIRS)
    g = p.total
    yield f"## {label}"
    yield """### Measured reader clocks

Comparison layers only. Resident starts with authenticated files and includes reading and hashing each bank and weight, measured preparation, verification, optimization and delivery. The [prefix audit](#preparation-shared-between-projections) adds missing shared preparation to comparisons at shorter prefixes. Cold adds startup, outer polls, one complete refresh capture and acquisition of the earlier ceiling including an earlier capture when needed. The final column includes two complete cold services with their two captures and **one** ceiling acquisition. These are attributed sums. The wrapper ledger below reports observed job wall time separately."""
    yield table(("Method","Prior 1","Prior 64","Refresh 1","Refresh 64","Cold refresh 64","Both inputs 64"),
                [(k,reader(old,k,1),reader(old,k,64),reader(p,k,1),reader(p,k,64),
                  span(cold(p,book,k,64)),span(combined(old,p,book,k,64))) for k in METHODS])
    yield """### Refreshed margins

Each cell is the range of **competitor minus screen** milliseconds over all four rotations and all 64 prefixes. Positive favors the screen. The discounted control pays no guard or delivery encoding. Deeper discounts waive search and eager setup outside the product call as specified below."""
    yield table(("Screen","All peers","Discounted peers","All direct","Discounted direct",
                 "Deeply discounted direct"),[(k,prefix_ranges(g,k,tier="raw"),prefix_ranges(g,k),
                         prefix_ranges(g,k,DIRECT,"raw"),prefix_ranges(g,k,DIRECT),
                         prefix_ranges(g,k,DIRECT,"relaxed")) for k in SCREENS])
    yield """### Growth with reuse

Here the cells give **mean resident time over four rotations**. These are the planned reporting prefixes. All 64 prefixes enter the comparisons."""
    yield table(("Method",*map(str,HIGHLIGHTS)),[(k,*(seconds(mean(p.raw_totals(k,j))) for j in HIGHLIGHTS))
                                                    for k in METHODS])
    yield from lifecycle(old,p)
    yield """### Where the screen loses

A layer or family counts as a win only when that screen beats the indicated pool in all four orders at request 64, under the free-poll and free-encoding comparison. Each family is a projection name, aggregated over the comparison layers. A shared bank is still prepared by its first consumer. Common input reads cancel from each comparison."""
    rows = []
    for k in SCREENS:
        def score(pool,groups):
            return f"{wins_by_group(groups.values(),k,pool)}/{len(groups)}"
        lost = [key for key,h in p.families.items() if min(h.gaps(k,64,"free",DIRECT))<=0]
        rows.append((k,score(None,p.layers),score(None,p.families),score(DIRECT,p.layers),
                     score(DIRECT,p.families),", ".join(lost) or "none"))
    yield table(("Screen","Layers vs all","Families vs all","Layers vs direct",
                 "Families vs direct","Families without a direct win"),rows)
    yield """### Exact fallback and the floating control

Count once per comparison map. An internal cap means the provisional screen stopped and asked for exact work. New boundary fallback counts only a switch after request 64. The boundary clock includes all checks on that route's saved hot state. Independent comparison and result logging are outside the delivery clocks."""
    rows = []
    for k in METHODS:
        a,b = old.total.arms[k],g.arms[k]
        f1,_,s1 = fallback(old.total,k)
        f2,cap,s2 = fallback(g,k)
        rows.append((k,f1,s1,f2,cap,s2,span([v.accounted["stress"] for v in a]),
                     span([v.accounted["stress"] for v in b])))
    yield table(("Method","Prior falls","New at boundary","Refresh falls","Internal caps",
                 "New at boundary","Prior boundary s","Refresh boundary s"),rows)
    def wrong(panel,k):
        arms = panel.total.arms["float"]
        return ", ".join(str(a.accounted[k+"_wrong"]) for a in arms)
    yield table(("Input","Float errors on ordinary requests per pass","Errors on boundary requests per pass"),
                [(x.split,wrong(x,"ordinary"),wrong(x,"stress")) for x in (old,p)])

    yield """### Work and state

These are per-pass means on the 64 ordinary refreshed requests. Split and widen include source checks. Code includes actual quantizer selection and code checks. The original, encoded and reduction columns include retries as separate work. The wide column charges arbitrary-width arithmetic. Solve includes witness checks and any gate. Product and solve times are inside the full clocks above. An internal poll can overlap a component."""
    def stage(k,pool,*names):
        return seconds(mean(sum(getattr(a,pool)[name] for name in names) for a in g.arms[k]))
    yield table(("Method","Split + widen","Code","Original","Packing + encoded","Reduction",
                 "Wide","Search and test","Table I/O","Hits"),
                [(k,stage(k,"products","split","widen"),stage(k,"products","code"),
                  stage(k,"products","original"),stage(k,"products","packing","encoded"),
                  stage(k,"products","losses"),stage(k,"products","fallback"),
                  stage(k,"stages","solve_verify","gate"),stage(k,"stages","encode_copy_decode"),
                  g.arms[k][0].accounted["cache_hits"]) for k in METHODS])
    yield """Array and Python payloads below are bytes. The peak array columns are maxima over visits, excluding borrowed arrays. The other columns sum stand-alone service states at 64 requests in the first rotation, as if retained together. BF16 columns count the underlying source data still needed for a possible later fallback, including each shared input only once. Borrowed FP32 weights and prepared arrays are separate. Python sizes include the cache and packet objects and depend on the runtime. Do not add packet and cached byte strings to them."""
    rows = []
    for k in METHODS:
        arms = g.arms[k]
        a = arms[0].accounted
        sizes = [max(v.high[key] for v in arms) for key in ("peak_weight_arrays","layer_x_cache")]
        sizes.extend(a[name] for name in ("source_bf16_inputs","source_bf16_weights","borrowed_w",
                                          "prepared_weights","python_index","packet_bytes","memo_bytes"))
        rows.append((k,*(f"{z:,}" for z in sizes)))
    yield table(("Method","Peak W map","Peak X layer","BF16 X","BF16 W","Borrowed W",
                 "Prepared W","Python","Packet","Memo"),rows)


def ledger_section(panels,book,root):
    yield """## Shared charges and independent checks

Every recorded worker call belongs to one time allowance. Stopped calls are included in the totals. Development policies used the earlier population only. Arithmetic selection used the sums through first reply on two development layers and both method orders. The Gram ratios are time for an expanded floating Gram application, even with free formation, divided by time through the 32-column factors on the preselected development map. This comparison did not certify exact floating solutions."""
    policy = read(HERE/"routes.json")[0]
    yield table(("Model","Compact s","Repair s","Chosen","Gram ratios","First-only solve ×16 s",
                 "Full solve ×16 s"),[(NAMES[m],seconds(o["sum_ns"]["compact"]),
                     seconds(o["sum_ns"]["repair"]),o["route"],
                     " / ".join(f'{row["gram_apply"]/row["factored"]:.2f}' for row in o["gram"]),
                     seconds(o["clipped_16x_ns"]),seconds(o["full_16x_ns"]))
                    for m,o in policy.items()])
    yield """### Local cold accounting

Capture includes model and input validation, tokenization, the FP32 forward, conversion and durable output verification. The 7B refresh uses the first pinned capture. The second is a separate repeatability check. Prior acquisition is the earlier forward when needed for refresh, then a separate job for the exact previous minimum in this set of layers. The smaller Qwen can acquire that minimum from authenticated historical packets. Startup is charged once for each distinct serving process with completed layers. Read includes every map weight. The same shared charges apply to each method."""
    rows = []
    for (m,s,t),p in panels.items():
        bill = book.charges(p)
        rows.append((NAMES[m],s,t,seconds(bill["forward"]),seconds(bill["prior_forward"]),
                     seconds(bill["previous"]),seconds(p.common["startup_ns"]),
                     seconds(p.common["common_poll_ns"]),seconds(p.resident),
                     seconds(bill["primary"]),seconds(bill["remainder"])))
    yield table(("Model","Input","Layers","Capture","Old forward","Old ceiling","Startup","Poll",
                 "Read","Common cold","Extra upper"),rows)
    yield """**Common cold** includes the displayed reads. Add only the method's own measured prefix to it. **Extra upper** adds the entire remaining paired job wall time after subtracting the included startup, outer polls and reads plus every arm's ordinary, stress and audit intervals once. It thus charges one deployment for all shared recovery, independent reference loading, every journal write, teardown and packaging for the full study, even other methods' records. It is a deliberately high common allowance. In particular it includes stopped attempts' uncompleted work. The retained-state clocks stop at reply delivery. Teardown after stress does not time disposal at a shorter prefix.

The two development-only layers are the only layers used to choose between arithmetic implementations. The comparison jobs in this table cover the other layers and still charge a **full** model capture. Prior and refresh are different jobs. When adding both, count the previous minimum and prior forward once. Independent oracle construction, code compilation and the supplemental development tests appear in the job ledger, outside cold service use."""
    yield table(("Model","Input","Layers","Paired job wall","Oracle wall","Journal write","Journal read",
                 "Recovered visits","Peak KiB"),
                [(NAMES[m],s,t,seconds(book.get(m,"trial",s,t)),seconds(book.get(m,"oracle",s,t)),
                  seconds(p.common["journal_write_ns"]),seconds(p.common["journal_read_ns"]),
                  p.common["resumed"],f'{p.common["peak_kib"]:,}') for (m,s,t),p in panels.items()])
    yield """### Worker ledger

A stopped attempt includes telemetry vetoes, memory failures and failed checks. The wrapper covers only on-worker commands. Coordinating edits, transfers between hosts, formulation, offline analysis and review are outside it. Preparation includes obtaining the public inputs missing from the worker. The existing small Qwen checkpoint was already available. The common preparation includes mixed-model files. Charge the whole common row once if provisioning just one model from that starting state."""
    rows = []
    for m in ("common",*NAMES):
        for role in sorted({k[1] for k in book.totals if k[0]==m}):
            attempts = [j for j in book.rows if category(j["name"])[:2]==(m,role)]
            rows.append((NAMES.get(m,m),role,len(attempts),sum(bool(j["code"]) for j in attempts),
                         seconds(book.get(m,role,stopped=True)),seconds(book.get(m,role))))
    yield table(("Allocation","Work","Jobs","Stopped","Stopped s","Total s"),rows)
    checks = [c for j in book.rows for c in j["checks"]]
    approved = [c for c in checks if c["pass"]]
    yield (f"Across {len(book.rows)} wrappers, {len(approved):,} of {len(checks):,} telemetry checks passed. "
           f"The smallest passing available-memory reading was {min(c['available_kib'] for c in approved):,} KiB. "
           f"The two smaller models and common preparation used {seconds(book.small)} of 7,200 s. "
           f"The 7B work used {seconds(book.large)} of 34,200 s. "
           + (f"The 12,600 s mark fell in `{book.cutoff}`." if book.cutoff else "It remained below 12,600 s.")
           + f" All worker calls together cost **{seconds(book.get())} s**, including {seconds(book.get(stopped=True))} s stopped.")
    expected = {(m,s,t,i) for (m,s,t),p in panels.items() for i in p.layers}
    before = book.completions(root,expected)
    counts = [f"{s} {t} {before[s,t]}/{len(panels['qwen7',s,t].layers)}"
              for s in PAIRS for t in ("dev","hold")]
    yield (f"The [ledger check](ledger.py) matches all {len(expected)} comparison layer files to their "
           "wrapper times, sizes, memory readings and recovered visits. Within the first 12,600 seconds "
           "of 7B jobs, the completed 7B layer counts were " + ", ".join(counts) + ". "
           "Each completion uses its process start plus the elapsed clock reported after writing the layer. "
           "Interrupted work consumes time even when the layer finishes in a later attempt.")
    yield """### Accounting notes

* Raw and discounted times always keep the candidate's full clock. The ordinary discount removes competitors' calls to the internal poller and their reply encoding time through each prefix. The deeper discount also removes the entire ordinary search, gate and signed table encoding and decoding charges, even if some occur later. For direct and signed it additionally removes every part of eager setup outside the product call. Nested polls can be discounted twice. The lower charge is floored at zero per map. It is a sensitivity to recorded stages, without a runtime claim for an unimplemented solver.
* All 64 ceilings are issued separately, with their repeated values. Each method starts its own cache. The original direct method can retain the efficient list. The signed method can serve arbitrary masks as well. The decision screens can require the source again. The solver's internal cap can trigger exact work. A terminal resource exception would be unknown and disqualify the comparison.
* To obtain every prefix and each projection family and individual layer, run `python3 -B analyze.py --jsonl detail` from this directory. The raw times for a group exclude common reads. The three timing series per rotation are observed time, free guard and encoding, and the deeper discount. The separate `carry` vector is the conservative extra charge in a layer or model comparison. The full-sequence breakdown by family attributes each conversion to its original producer. Fields under `products`, `stages`, `routes`, `falls` and `accounted` report the recorded operations. A fallback index of zero means no fallback during ordinary requests."""


def extra(root):
    yield """## One joint product for a priced decision

This [separate test](fused.md) followed the original small-model comparison. It uses development layers only. The stronger endpoint control has the same digit and code grids. A win requires the fused bound's full time to beat the fastest discounted priced alternative. Each comparison includes fresh local reads. Independent replay checks every variant's ordinary and boundary replies. The development gate requires at least three of the same four orders to win at **both** prefixes on each model."""
    rows = []
    advances = []
    for m,label in NAMES.items():
        if m=="qwen7" and not all(advances):
            assert not (root/"paired-qwen7").exists()
            break
        v,c = assess(root,m)
        advances.append(passes(v))
        for n in (1,64):
            cmp = compare(v,n)
            rows.append((label,c["maps"],n,span([a+c["read_ns"] for a,_,_ in cmp]),
                         span([b+c["read_ns"] for _,b,_ in cmp]),", ".join(t for _,_,t in cmp),
                         ", ".join(map(str,sorted(winning_orders(v,n)))) or "none",
                         sum(a.accounted["maps"]-a.falls[0] for a in v["fused"])))
    yield table(("Development model","Maps","Prefix","Fused","Fastest discounted","Rivals in order",
                 "Winning orders (0–3)","Fallback visits through 64, all passes"),rows)
    yield (f"Development gate passed on {sum(advances)} of {len(advances)} model runs. "
           "This comparison leaves the original decision rule unchanged.")


def generate(root,log):
    panels = {(m,s,t):Panel(root,m,s,t) for m in NAMES for s in PAIRS for t in ("dev","hold")}
    book = Ledger(log)
    yield from selection(root,panels)
    yield from errors_section(panels)
    yield from prefix_section(panels)
    for m in NAMES:
        yield from model_section(panels,book,m)
    yield from extra(root)
    yield from ledger_section(panels,book,root)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=HERE/"receipts")
    parser.add_argument("--log",type=Path,default=HERE/"worker.json")
    args = parser.parse_args()
    print("\n\n".join(generate(args.root,args.log)))

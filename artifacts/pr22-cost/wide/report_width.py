"""Regenerate RESULTS.md after validating every retrospective receipt."""
from statistics import mean

from replay_width import (MODEL, POP, ALL_MASK, ALL_PRICED, OPTIONS, ORDERS, Ledger,
                          parser, release, validate)
from analyze import Panel, DIRECT, runs
from tables import seconds, span, table

RATES = ("raw","free","relaxed")


def margins(arms,key,pool,n=64,tier="free",closed=True):
    """Each competitor is a single controller serving the entire aggregate."""
    assert n in range(1,65) and (not closed or n==64)
    assert tier in RATES and key in ALL_MASK
    peers = set(pool)-{key}
    assert peers and not peers-set(ALL_MASK)
    if key in ALL_PRICED:
        assert pool==ALL_MASK or not peers-set(ALL_PRICED)
    def price(z,rate):
        return getattr(z,rate)[n-1] + (release(z) if closed else 0)
    return [min(price(arms[other][r],tier) for other in peers)-price(a,"raw")-a.carry[n-1]
            for r,a in enumerate(arms[key])]


def strict(arms,key,pool,tier):
    return runs(n for n in range(1,65) if min(margins(arms,key,pool,n,tier,False))>0)


def common(values):
    x, = set(values)
    return x


def service(v,n=64,closed=False):
    assert not closed or n==64
    return [z.raw[n-1]+z.carry[n-1]+(release(z) if closed else 0) for z in v]


def summaries(x):
    c = x.common
    for key in OPTIONS:
        a = x.arms[key]
        live = service(a)
        done = service(a,closed=True)
        yield (f"`{key}`",span(service(a,1)),span(live),span([release(v) for v in a]),
               span([c["resident"]+c["raw_release_ns"]+t for t in done]),
               span([c["cold"]+c["raw_release_ns"]+t for t in done]),
               seconds(c["cold"]+c["raw_release_ns"]+mean(done)),
               common(182-v.falls[0] for v in a))


def peers(x,methods):
    for key in methods:
        gs = [margins(x.arms,key,methods,tier=t) for t in RATES]
        layers = sum(min(margins(g,key,methods))>0 for g in x.layers.values())
        yield (f"`{key}`",*(span(v) for v in gs),
               sum(t>0 for t in gs[1]),layers,span(margins(x.arms,key,DIRECT)))


def delivery(x,methods):
    for key in methods:
        yield (f"`{key}`",*(strict(x.arms,key,methods,tier) for tier in RATES),
               strict(x.arms,key,DIRECT,"free"))


def routes(x):
    for key in OPTIONS:
        stats = [x.stats[key,r] for r in ORDERS]
        def same(f):
            return common(c[f] for c in stats)
        for a,q in zip(x.arms[key],stats,strict=True):
            assert a.routes["dyadic"]==q["dyadic"]
            assert a.products["fallback"]==q["dyadic_ns"]
        yield (f"`{key}`",same("attempted"),same("passed"),same("rows"),same("later"),
               same("old_dyadic"),same("dyadic"),same("saved"),same("new"),
               seconds(mean(v["old_dyadic_ns"] for v in stats)),
               seconds(mean(v["dyadic_ns"] for v in stats)),same("changed_trace"))


def retrospective(p):
    # Combining these two clocks does not require moving a shared X stage.
    # direct always prepares both sides. down_proj has a private bank.
    assert not any(u["method"] in ("direct","bounded_cost") for u in p.carry)
    assert not any(u["bank"]=="down" for u in p.carry)
    for n in range(64):
        for r in ORDERS:
            unit = p.total.arms["bounded_cost"][r]
            mix = sum(g.arms["bounded_price" if name=="down_proj" else "direct"][r].raw[n]
                      for name,g in p.families.items())
            yield n+1,r,unit.raw[n]-mix,unit.free[n]-mix


def families(p,x):
    for name,orig in p.families.items():
        def values(z):
            avg = lambda key:mean(v.raw[-1] for v in z[key])
            return [seconds(avg("direct")-avg(k)) for k in ("bounded_cost","global")]
        yield (f"`{name}`",*values(orig.arms),*values(x.families[name]))


def sections(p,x):
    c = x.common
    yield """# Does the 7B saving survive stronger direct arithmetic?

[Protocol](width-test.md) · [Arithmetic and scope](arithmetic.md) · [Initial comparison](../RESULTS.md) · [Reproduction](../REPRODUCE.md)

This comparison is retrospective. It uses exactly the same 182 refresh projections, prior tolerances and 64 ordinary requests per projection as the initial 7B comparison. The 26 comparison layers supply no new holdout. The primary study retains its original verdict.

## Why repeat this part?

On the first run, direct encountered 88 arbitrary-width chunks per order. All came from down projections. Only that family made the exact-first screen faster in aggregate. A simple alternative was to use direct on the other six families and the local mask screen with exact pricing on down projections. Each down projection has its own activation bank. Combining the recorded components therefore retains the sharing among the other six families."""

    hybrid = list(retrospective(p))
    initial = [q for _,_,q,_ in hybrid]
    free = [q for _,_,_,q in hybrid]
    yield (f"The attributed saving of that combination over `bounded_cost` was {span(initial)} s over "
           f"{len(initial)} prefix and order pairs, with the combination ahead {sum(m>0 for m in initial)} times. "
           f"Waiving the latter controller's polling and encoding reduced the minimum to {min(free)/1e9:.6f} s. "
           "This sum mixed separately ordered measurements and omitted dispatch. It motivated the rerun.")

    yield """## What the rerun changes

All thirteen methods get the [same additional arithmetic check](norm_split.py). For a long activation vector that fails the first digit test, see whether each digit vector has small enough total magnitude to make all partial products exact. Keep the arbitrary-width fallback for any unresolved check. The eleven original methods keep their old decision rules.

* `bank_price` uses `direct` through input width 8,192 and `bounded_price` above it.
* `bank_mask` uses `global` through that width and `decision` above it.

The [two rules](wide_rules.py) were fixed before this timing and chosen after the original measurements. Each has fresh caches and pays for its own dispatch and products. There is no oracle choice by layer or prefix. All methods receive ordinary requests only. Each order is paired **within this run**. The process history and the ordering of methods differ from the initial study. Differences across runs cannot isolate the effect of the changed arithmetic."""

    yield (f"[Replay](replay_width.py) checked {c['cells']:,} cell comparisons and {c['certified']:,} certified "
           f"replies in all four orders, with zero disagreements. The uncertified floating method differed "
           f"on {c['float_wrong']:,} of {c['float']:,} replies. Per order, {c['interior']:,} of "
           "11,648 budgets required a tradeoff between feasible masks. Counts include repeated budgets.")

    yield """## Through delivery and disposal

Times are seconds. Ranges cover all four orders. The first two columns cover method work through delivery. Disposal is the service and activation cache release at 64. The resident total adds local operand reads and raw-array release. The cold total also includes captures, earlier budget acquisition, startup and outer polling. Each includes disposal. Fallback counts maps that upgraded a provisional answer to a complete solve during the ordinary calls. An early direct solve need not register such a switch."""
    yield table(("Method","Call 1","Call 64","Disposal","Resident total","Cold total","Cold mean","Fallback"),
                summaries(x))
    def comparison(arms, closed):
        direct, screen = (mean(service(arms[k], closed=closed)) for k in ("direct", "bounded_cost"))
        return seconds(direct - screen)

    yield """## Does the stopping point matter?

Here **direct minus exact first** is the mean difference in seconds at call 64. Each pair uses one run and one stopping point. The first experiment went on to test boundary budgets. Its eventual teardown cannot be used as the release time after call 64."""
    yield table(("Experiment", "Through delivery", "Including disposal"), [
        ("Original", comparison(p.total.arms, False), "unmeasured"),
        ("Stronger control", comparison(x.arms, False), comparison(x.arms, True)),
    ])

    yield """**The width rules at call 64.** Seconds saved against the fastest other eligible method, chosen afresh in each order, with its polling and reply encoding free. A negative value means that rival was faster. The price comparison can change sign in one order when the service is released. The shared read and raw disposal terms cancel in paired differences."""
    differences = []
    for key, pool in (("bank_price", ALL_PRICED), ("bank_mask", ALL_MASK)):
        for closed in (False, True):
            values = margins(x.arms, key, pool, closed=closed)
            differences.append((key, "With disposal" if closed else "Delivery", *map(seconds, values)))
    yield table(("Rule", "Through", "Order 1", "Order 2", "Order 3", "Order 4"), differences)

    for title,pool in (("Exact mask and first price",ALL_PRICED),("Exact mask alone",ALL_MASK)):
        yield f"""## {title}

At 64 with release, each entry is the fastest other eligible method's time minus the candidate's, in seconds. A positive minimum wins in all four orders. Poll and encoding discounts help only the rivals. The deep sensitivity also waives their recorded searches, gate checks, packet conversion and, for eager direct and signed arms, setup outside the initial product. The latter discount can overlap with polling. Every rival still pays the measured release. The order and layer counts use the polling and encoding discount. The last column restricts rivals to the [five direct methods](../README.md#the-comparison), excluding the candidate."""
        yield table(("Candidate","Recorded","Discounted","Deep","Orders / 4","Layers / 26","Direct rivals"),
                    peers(x,pool))
        yield """Before disposal, each range below gives every prefix that wins strictly in **all four** orders. Even the recorded comparison charges the candidate for any missing early [activation preparation](../prefix.py). The alternative receives its observed bill without this extra charge. Prefixes describe delivery on a live service. They do not estimate the release cost at an earlier stopping point."""
        yield table(("Candidate","Recorded","Discounted","Deep","Direct rivals discounted"),delivery(x,pool))

    yield """## What fell back to arbitrary-width arithmetic?

Counts per order agree across the four orders. Attempts and passes count 32-column activation halves reaching the second split test. Rows counts exceptional vectors with an admissible cut, including any in a half that later fails. Later counts cuts beyond the first width-compatible shift. Old and new count arbitrary-width product chunks. Saved and added refer to matching requests, tasks and masks. Seconds are means of the corresponding fallback routine clocks. The last column counts projection traces with a changed product query or cell commitment before delivery. The original trace for a dispatcher's map uses the method selected on that map."""
    yield table(("Method","Attempts","Passes","Rows","Later","Old","New","Saved","Added",
                 "Old s","New s","Trace changes"),routes(x))
    for key in ("direct","bounded_cost"):
        stats = x.stats[key,0]
        shifts = ", ".join(f"{i} ({stats['shift_'+str(i)]})" for i in range(27) if stats["shift_"+str(i)])
        yield f"Accepted vector shifts on `{key}` with occurrence counts in order one — {shifts or 'none'}."

    yield """## Which projections account for the difference?

Mean through-delivery seconds saved at 64 relative to direct in each study. Each column compares paired arms in its own study. A negative value favors direct. A family carries the activation conversions it actually performed. These are contributions to a shared run, so a single family in isolation may pay additional preparation."""
    yield table(("Family","Original exact-first","Original global mask","Rerun exact-first","Rerun global mask"),
                families(p,x))

    yield """## Ledger

The suffix `width_check` is the separate on-worker fixture replay and `width` is the comparison, including any interruptions. Both count against the additional 7,800 s inside the full 7B allowance. Stopped jobs are included once. Reusing the same inputs avoids a second physical capture but both cold comparisons pay for that capture. Charging every attempt to the worker budget avoids treating deployment estimates as measured job wall time."""
    yield table(("Entry","Seconds"),[(label,seconds(c[k])) for k,label in (
        ("capture","Current capture"),("prior_forward","Earlier capture"),("previous","Earlier ceiling"),
        ("starts","Starts with completed layers"),("common_poll_ns","Outer polls"),
        ("read_w","Weight reads"),("input_ns","Activation reads"),("raw_release_ns","Raw disposal"),
        ("check","Width check"),("worker","Width comparison"),
        ("stops","Of both, stopped"),("journal_read_ns","Recovery on finishing attempts"),
        ("journal_write_ns","Journal on finishing attempts"),("residual","Other comparison time"))])
    yield (f"The worker restored {c['resumed']:,} completed visits. Its maximum reported resident size at a "
           f"layer completion was {c['peak_kib']:,} KiB. The bill for both jobs including retries was "
           f"{seconds(c['check']+c['worker'])} s. Other comparison time subtracts disjoint measured intervals "
           "for setup, reads, outer polls, every arm through delivery, comparison with references and release. "
           "It includes journal work, reference loading, receipt production and interrupted work outside saved clocks. "
           "The [measurement boundary](arithmetic.md#measurement-boundary) describes what was retained.")
    changes = sorted({(z["layer"],z["method"],z["first"],z["last"]) for z in x.carry})
    yield ("The extra activation-preparation charges apply at these layer, method and prefix combinations — "
           + ", ".join(f"{i} `{k}` {a}–{b}" for i,k,a,b in changes) + "." if changes else
           "No prefix required an extra charge for preparation.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    args = parser().parse_args()
    data = validate(args.root,args.plan.resolve(),Ledger(args.log, fresh_stop_utc=args.fresh_stop_utc))
    original = Panel(args.root,MODEL,POP,"hold")
    print("\n\n".join(sections(original,data)))

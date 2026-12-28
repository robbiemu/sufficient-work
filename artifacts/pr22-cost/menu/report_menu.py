"""Regenerate the complete menu comparison after verifying all numerical receipts."""
from statistics import mean

from replay_menu import DIRECT, ELIGIBLE, OPTIONS, ROUNDS, SCREENS, parser, validate
from tables import NAMES, seconds, span, table


def same(iterator):
    answer, = set(iterator)
    return answer


def times(block, key, tier="raw"):
    return [item[tier] for item in block[key]]


def margins(block, key, controls, tier="free"):
    others = set(controls) - {key}
    return [min(block[other][r][tier] for other in others) - block[key][r]["raw"]
            for r in ROUNDS]


def sign(job, key, controls, tier="free"):
    return min(margins(job.arms, key, controls, tier)) > 0


def summaries(jobs):
    yield """# Choosing a set of masks across the whole tradeoff range

[Interpretation](README.md) · [Fixed comparison](plan.md) · [Numerical replay](replay_menu.py) · [Table generation](report_menu.py) · [Proof](lean/README.md)

This separate retrospective test uses the new population on the original comparison layers. Each projection must deliver **65 masks**, one for every relative allowance from 0/64 to 64/64. The reference answers use the exact losses. Each method must discover its own endpoints. Previously measured activations, model files and receipt checks are shared. No previous loss minima are needed.

## Did the new request involve tradeoffs?

**Varying** counts projections with different endpoint masks. **Switches** counts winners at all absolute budgets, including initial feasibility. **Visited** counts different winners reached on the grid, summed over maps. **Inside** counts positions whose integer ceiling is strictly between endpoint costs. **Other mask** counts answers different from both endpoint masks. These are distinct tests. Count the grid once, including repetitions."""
    fields = ("maps", "varying", "knots", "labels", "positions", "interior", "distinct")
    yield table(("Input", "Maps", "Varying", "Switches", "Visited", "Positions", "Inside", "Other mask"),
                [(NAMES[m], *(f"{job.common[f]:,}" for f in fields)) for m, job in jobs.items()] +
                [("Total", *(f"{sum(j.common[f] for j in jobs.values()):,}" for f in fields))])
    yield """## Which screens saved time on every refresh?

A yes requires the same candidate to beat the best eligible rival in **each of the four orders on each model**, including disposal. Each candidate pays its complete measured bill. Direct means any of the four exact production controls. All eligible also includes competing certified screens. The ordinary discount removes rival polling and answer encoding. The deeper discount gives direct methods every operation outside their product kernels for free, apart from common costs. We exclude the uncertified floating reference from these tests."""
    def verdict(key, pool, tier):
        return "yes" if all(sign(j, key, pool, tier) for j in jobs.values()) else "no"
    yield table(("Candidate", "Direct raw", "Direct discounted", "Direct products only", "All eligible raw",
                 "All eligible discounted"),
                [(key, *(verdict(key, group, rate)
                         for group, rate in ((DIRECT, "raw"), (DIRECT, "free"), (DIRECT, "core"),
                                             (ELIGIBLE, "raw"), (ELIGIBLE, "free")))) for key in SCREENS])


def details(model, job):
    c = job.common
    yield f"## {NAMES[model]}"
    yield """**Cold seconds per complete menu job.** Each entry includes full refresh capture, setup, verified reads, calibration, all masks, any fallback and disposal. Captured starts with local captured operands and includes the same preparation and reads within the calibration job. Show the mean over four orders there. Ranges below and comparisons use the same paired jobs. Refine counts projections requiring extra exact work after the initial screen. The last column compares the entire menu with the exact reference, counting the number of wrong positions in one order."""
    def row(k):
        raw = times(job.arms, k)
        return (k, *(seconds(c["cold"]+v) for v in raw), seconds(c["cold"]+mean(raw)),
                seconds(c["shared"]+mean(raw)), same(times(job.arms, k, "refine")) if k in SCREENS else "–",
                same(times(job.arms, k, "wrong")))
    yield table(("Method", "Order 1", "Order 2", "Order 3", "Order 4", "Cold mean", "Captured", "Refine", "Wrong"),
                [row(k) for k in OPTIONS])
    yield """**Control minus candidate, seconds.** Positive favors the candidate. Each range spans the four method orders. Layer counts require beating the discounted direct controls in all four orders on that one layer. Times exclude only identical shared work in the differences."""
    def compare(k):
        n = sum(min(margins(b, k, DIRECT)) > 0 for b in job.layers.values())
        return (k, *(span(margins(job.arms, k, pool, rate)) for pool, rate in
                     ((DIRECT, "raw"), (DIRECT, "free"), (DIRECT, "core"),
                      (ELIGIBLE, "raw"), (ELIGIBLE, "free"))), f"{n}/{len(job.layers)}")
    yield table(("Screen", "Direct raw", "Direct discounted", "Direct products", "All raw",
                 "All discounted", "Layers vs direct"), [compare(k) for k in SCREENS])
    yield """**Where did the time go?** Mean seconds across orders. Calls include preparation and reduction inside every product call. Wide is the portion spent on arbitrary-width recovery inside calls. Other includes construction outside those calls, search, checks and delivery. Release measures the end of each service and the activation caches. Points count search expansions per pass and exclude the separate comparisons of intervals. All counts use one pass."""
    def parts(key):
        avg = lambda tag: mean(times(job.arms, key, tag))
        return (key, seconds(avg("products")), seconds(avg("arbitrary_ns")),
                seconds(avg("raw") - avg("products") - avg("release")), seconds(avg("release")),
                f'{same(times(job.arms, key, "expanded")):,}', same(times(job.arms, key, "dyadic")))
    yield table(("Method", "Calls", "Wide", "Other", "Release", "Points", "Wide chunks"),
                [parts(key) for key in OPTIONS])
    def n(k, name):
        return f"{same(times(job.arms, k, name)):,}"
    yield table(("Interval method", "Extended", "Prefix visits", "All pairs", "Difference terms",
                 "Of which relative", "Second only", "Full fallback"),
                [(k, *(n(k, tag) for tag in ("extensions", "visits", "pairs", "terms", "relative_terms",
                                               "route_second_only", "route_order")))
                 for k in ("intervals", "exact_first")])
    positions = [f"layer {i} {name} ({why})" for r, i, name, why in job.falls if r == 0]
    yield "Refined projections for intervals with both tasks bounded — " + (", ".join(positions) or "none") + "."
    yield """**Family breakdown.** Control minus intervals, seconds in each order. These use complete per-map charges against the best discounted direct service for the family. Activation preparation shared between families stays on the map that performed it. Shared activation-cache release is in layer and model totals only. The family comparison need not represent a stand-alone family deployment."""
    yield table(("Family", "Order 1", "Order 2", "Order 3", "Order 4"),
                [(family, *(seconds(d) for d in margins(g, "intervals", DIRECT)))
                 for family, g in job.families.items()])


def log(jobs):
    yield """## Verification and accounting

These totals count every delivered position in every order. The cell count includes repeated checks of intermediate tables against independent exact losses. The payload is for a single 65-position mask service over all comparison maps, with its one-byte answer tag per position. Peak W and X are separate maxima of prepared-array payloads, excluding borrowed source arrays. The resident peak is the high-water reading reported from each layer worker, including the experiment's multiple private caches. These quantities have different meanings."""
    yield table(("Input", "Certified", "Uncertified", "Cells", "Output B", "Peak W B", "Peak X B", "Peak KiB"),
                [(NAMES[m], *(f"{job.common[t]:,}" for t in ("certified", "float", "cells")),
                  f'{same(z["wire"] for rows in job.arms.values() for z in rows):,}',
                  *(f"{job.common[t]:,}" for t in ("peak_w", "peak_x", "peak_kib")))
                 for m, job in jobs.items()])
    yield """The cold common charge includes one [full refresh capture](../RESULTS.md#local-cold-accounting). It includes the starts of the distinct processes completing layers, the input and weight reads and checks, outer polling, and dropping the common sources. These are attributed components of the recorded comparison. They include a start when a restarted process completes another layer. A stopped process can leave complete service visits but no complete layer. Its unused setup is in the remaining wrapper bill."""
    yield table(("Input", "Capture", "Start", "X read", "W read", "Outer polls", "Raw release", "Cold common"),
                [(NAMES[m], *(seconds(job.common[k]) for k in
                  ("capture", "starts", "input_ns", "read_w", "common_poll_ns", "raw_release_ns", "cold")))
                 for m, job in jobs.items()])
    yield """All columns in the next table except restored visits are seconds. Wrapper time includes all 11 methods in four orders, recovery and stops. Subtract captured-input common costs, the sum of service clocks including disposal, and independent per-visit audits to get the remainder. That remainder includes reference reads, journal work, packaging, uncompleted work and extra costs of interruption. The stopped column is part of the wrapper. A stopped attempt can already contain completed visits. Common provisioning and preparation are in the [whole study ledger](../RESULTS.md#worker-ledger)."""
    yield table(("Input", "Wrapper", "Stopped", "Captured common", "Services", "Audit", "Remainder",
                 "Journal read", "Journal write", "Restored visits"),
                [(NAMES[m], *(seconds(j.common[k]) for k in
                   ("wrapper", "stopped", "shared", "sum", "audit", "other", "journal_read_ns", "journal_write_ns")),
                  j.common["resumed"]) for m, j in jobs.items()])
    yield """The product-only sensitivity retains only each inner product piece's time inside the competing control. That includes splitting or widening, encoding, both products and the cell reduction. It drops even the Python wrapper around those pieces, as well as search, reply, polling and disposal. No discount changes the shared costs. Every comparison uses integer nanoseconds before rounding. A small margin across four orders does not predict timing variation across machines or other inputs."""


def report(jobs):
    yield from summaries(jobs)
    for model, job in jobs.items():
        yield from details(model, job)
    yield from log(jobs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    args = parser().parse_args()
    print("\n\n".join(report(validate(args.root, args.plan, args.logfile, fresh_stop_utc=args.fresh_stop_utc))))

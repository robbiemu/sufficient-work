"""Test how the separate old-budget job affects a two-population comparison."""
from analyze import Panel, SCREENS, DIRECT
from inputs import HERE, read
from ledger import Ledger
from replay import layout, path
from tables import NAMES, ROT, seconds, table

ROOT = HERE / "receipts"


def previous(model):
    """Count verified nonoverlapping components, including layers saved before a guard stop."""
    wrapped = Ledger().get(model, "previous", "prior", "hold")
    work = layer = products = 0
    for index, _, _ in layout(model, "hold"):
        rec, _ = read(path(ROOT, "previous", model, index))
        layer += rec["total_ns"]
        for row in rec["maps"].values():
            work += row["elapsed_ns"]
            if model == "qwen":
                assert "packet" in row and "call" not in row
            else:
                assert row["call"]["side"] == "second" and row["call"]["mode"] == "exact"
                products += row["call"]["ns"]
    assert 0 <= products <= work <= layer <= wrapped
    return products, work, layer, wrapped


def differences(prior, fresh, name, positions):
    for pos in positions:
        for r in ROT:
            def delta(group):
                arm = group[name][r]
                return group["direct"][r].raw[pos] - arm.raw[pos] - arm.carry[pos]
            yield delta(prior) + delta(fresh)


def stress(arms, name):
    def duration(key, r):
        item = arms[key][r]
        assert item.carry[-1] == 0
        return item.raw[-1] + item.accounted["stress"]
    return [min(duration(k, r) for k in DIRECT) - duration(name, r) for r in ROT]


def span(values):
    # Use a comma so two negative endpoints are easy to read.
    return f"[{min(values)/1e9:+.4f}, {max(values)/1e9:+.4f}]"


def sections():
    yield """# Could the first service also supply the next budget?

[Primary comparison](RESULTS.md) · [Acquisition](previous.py) · [Exact service](service.py) · [Regenerate](reuse.py)

The first job computes the minimum second loss on the prior inputs. The registered refresh uses that minimum to set its ordinary ceilings. The two-population comparison also serves 64 calls on the prior inputs. It charges for one independent acquisition of the minimum and one capture of each population. This is a useful comparison for a supplied tolerance. It need not be the cheapest way to serve both populations.

Eager direct already constructs a complete checked curve from the prior inputs before its first query. Its first cost is the minimum. One could get that number from the curve and use it for both jobs. Any service with the same prior curve could do the same. The small Qwen checkpoint also has archived signed packets that can answer old queries. Neither optimization was timed as an integrated service.

## What would have to be saved?

All entries are seconds. Each column includes the one to its left. The products column counts the exact second-loss calls inside the separate job, including their preparation. The maps column includes reading weights or historical packets. The layer total adds loading the captured banks and layer overhead. The wrapper total counts the full previous-minimum job for the comparison layers, including restarts. A historical packet needs no new product. Each layer is counted once, even after restart."""
    rows, stress_rows, old = [], [], []
    for model, label in NAMES.items():
        product, work, layer, wrapped = previous(model)
        old.append((label, *map(seconds, (product, work, layer, wrapped))))
        a, b = (Panel(ROOT, model, pop, "hold").total.arms for pop in ("prior", "refresh"))
        for key in SCREENS:
            def gap(positions):
                return list(differences(a, b, key, positions))
            def credit(amount):
                return span([v - amount for v in gaps])
            gaps = gap(range(64))
            rows.append((label, key, span(gap([0])), span(gap([63])),
                         credit(0), credit(product), credit(wrapped)))
            by_two, first, extra = set(), set(), set()
            for arm, second in zip(a[key], b[key], strict=True):
                by_two.add(arm.falls[1] + arm.falls[2])
                first.add(arm.falls[1])
                extra.add(second.accounted["new_stress_fallback"])
                assert second.accounted["new_stress_fallback"] == second.falls[0]
                assert arm.falls[1] + arm.falls[2] == arm.accounted["maps"]
            assert len(by_two) == len(first) == len(extra) == 1
            stress_rows.append((label, key, first.pop(), by_two.pop(), extra.pop(), span(stress(b, key))))
    yield table(("Model", "Products", "Maps", "Layers", "Wrapper"), old)
    yield """**Paired difference = eager direct minus screen.** Positive means the screen costs less. The first two columns of differences use the original full charge on both jobs at the indicated prefix. The last three take the range across all 64 prefixes and four orders. The screen pays the [conservative preparation charge](RESULTS.md#preparation-shared-between-projections). Eager direct pays its raw time. Give only eager direct a credit of zero, just the separate product calls, or the entire previous-minimum job. All other charges stay fixed. This one-sided sensitivity uses the recorded component clocks. The separate job is the only term removed. No prior forward pass is waived."""
    yield table(("Model", "Screen", "At 1", "At 64", "All, no credit",
                 "All, product credit", "All, job credit"), rows)
    yield """At the 64th request on 7B, even the product credit alone exceeds the advantage of each mask screen over eager direct. At the first request the global mask screen still has an advantage with that credit. Waiving the entire job erases every advantage for a screen on 7B, even at the first request. A stopped attempt completed nine of the 26 previous-minimum layers. Omitting it would also omit real work.

If both deployments instead use the same prior service and differ only on the refreshed inputs, the prior bill cancels. The [refresh comparison](RESULTS.md#held-out-refresh-across-all-models) then applies to the measured service components. A new implementation could also retain or transfer more information between runs. That policy would need its own memory and timing checks.

## What makes a second request expensive?

The second request sets the ceiling to the prior minimum itself. The first two counts give prior maps that had reached exact fallback by requests one and two. On the refresh, the extra count measures maps first requiring exact fallback during the separate boundary test. Compare all 64 fresh calls plus the boundary probes against the best of the five direct methods, using raw clocks through replies. The difference is direct minus screen. These deliberately chosen probes are a stress test, with no deployment frequency attached."""
    yield table(("Model", "Screen", "Prior by 1", "Prior by 2", "Extra on refresh", "Refresh with probes"), stress_rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("\n\n".join(sections()))

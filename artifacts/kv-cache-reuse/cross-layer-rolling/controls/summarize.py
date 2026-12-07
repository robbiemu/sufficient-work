"""Summarize matched full-layer traffic and independently reconcile every phase."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path


def p95(values):
    return sorted(values)[(95*len(values) + 99)//100-1]


def summarize(cases):
    pool = defaultdict(list)
    group_pool = defaultdict(list)
    for case in cases:
        src = case["source"]
        labels = ("all", src["workload"],f"{src['workload']}/{src['nominal_context']}",f"case/{src['id']}")
        aggregate = {}
        for row in case["rows"]:
            for arm in (row["static"], row["paid"]):
                assert arm["bytes"] == sum(arm["bill"].values())
            for label in labels:
                group_pool[src["layer"], label, row["group"]].append((src,row))
            aggregate.setdefault(row["offset"], {}).update({row["group"]: row})
        try:
            groups, size = src["geometry"]["groups"], src["geometry"]["dim"]
        except KeyError:
            groups, size = 2, 128
        for pairs in aggregate.values():
            assert set(pairs) == set(range(groups))
            assert all((r["rows"],r["phase"])==(pairs[0]["rows"],pairs[0]["phase"]) for r in pairs.values())
            raw_key = pairs[0]["rows"] * 2 * size * groups
            static = sum(r["static"]["bytes"] for r in pairs.values())
            paid = sum(r["paid"]["bytes"] for r in pairs.values())
            skey = sum(r["static_key_bytes"] for r in pairs.values())
            pkey = sum(r["conservative_paid_key_bytes"] for r in pairs.values())
            costs = Counter()
            for r in pairs.values():
                costs.update(r["paid"]["bill"])
                costs.subtract(r["static"]["bill"])
            assert paid - static == sum(costs.values())
            key_delta = costs["key_read"] + costs["synopsis_read"]
            routed = [r for g,r in pairs.items() if g in src["route_groups"]]
            frame = dict(
                id=src["id"], offset=pairs[0]["offset"], phase=pairs[0]["phase"], calls=len(pairs), raw_key=raw_key,
                raw_joint=2*raw_key, static=static, paid=paid, static_key=skey, paid_key=pkey,
                delta=paid-static, delta_pp=Fraction(100*(paid-static), 2*raw_key), cost_deltas=dict(costs),
                key_plus_synopsis_delta=key_delta,
                positive_route_cost_without_spools=key_delta + costs["router_order"],
                closed=sum(r["paid"]["closed_pages"] for r in routed),
                fallback=sum(r["paid"]["fallback"] for r in pairs.values()),
                static_fallback=sum(r["static"]["fallback"] for r in pairs.values()),
                mass_guard=sum(r["paid"]["mass_reopened_pages"]>0 for r in pairs.values()),
                mass_reopened=sum(r["paid"]["mass_reopened_pages"] for r in pairs.values()),
                mass_upper=max(max(r["paid"]["missed_mass_upper"]) for r in pairs.values()),
                mass_dense=max(max(r["paid"]["ignored_mass"]) for r in pairs.values()),
                output_upper=max(r["paid"]["bound_max"] for r in pairs.values()),
                output_dense=max(r["paid"]["observed_max"] for r in pairs.values()),
                persists_index=sum(r["persistent_index"] for r in routed),
                routed_groups=len(routed),
            )
            for label in labels:
                pool[src["layer"],label].append(frame)
    summary = {}
    for (layer,label),rows in sorted(pool.items()):
        by_phase = {"all": rows, "warm": [r for r in rows if r["phase"]=="warm"]}
        phase_stats = {}
        for phase, trace in by_phase.items():
            if not trace:
                continue
            deltas=Counter()
            history=Counter()
            for r in trace:
                deltas.update(r["cost_deltas"])
                history[r["id"]]+=r["delta"]
            phase_stats[phase] = dict(
                calls=len(trace), wins=sum(r["delta"]<0 for r in trace),
                ties=sum(r["delta"]==0 for r in trace),
                history_deltas_B=dict(history),
                delta_B=sum(r["delta"] for r in trace),
                paired_p95_pp=float(p95([r["delta_pp"] for r in trace])),
                paired_p95_B=p95([r["delta"] for r in trace]),
                static_p95_pct=float(p95([Fraction(100*r["static"],r["raw_joint"]) for r in trace])),
                regional_p95_pct=float(p95([Fraction(100*r["paid"],r["raw_joint"]) for r in trace])),
                static_key_p95_pct=float(p95([Fraction(100*r["static_key"],r["raw_key"]) for r in trace])),
                regional_key_p95_pct=float(p95([Fraction(100*r["paid_key"],r["raw_key"]) for r in trace])),
                closed_range=[min(r["closed"] for r in trace),max(r["closed"] for r in trace)],
                closed_total=sum(r["closed"] for r in trace),
                closed_calls=sum(r["closed"]>0 for r in trace),
                worst_mass_upper=max(r["mass_upper"] for r in trace),
                worst_mass_dense=max(r["mass_dense"] for r in trace),
                worst_output_upper=max(r["output_upper"] for r in trace),
                worst_output_dense=max(r["output_dense"] for r in trace),
                fallbacks=sum(r["fallback"] for r in trace),
                static_fallbacks=sum(r["static_fallback"] for r in trace),
                mass_guards=sum(r["mass_guard"] for r in trace),
                mass_reopened=sum(r["mass_reopened"] for r in trace),
                synopsis_rank_max_B=max(r["persists_index"] for r in trace),
                phase_delta_fields=dict(deltas),
                key_savings_pay_synopsis_calls=sum(r["key_plus_synopsis_delta"]<0 for r in trace),
                key_savings_pay_synopsis_route_order_calls=sum(r["positive_route_cost_without_spools"]<0 for r in trace),
                loser=(lambda r: {k:v for k,v in r.items() if k!="delta_pp"})(max(trace, key=lambda r:r["delta_pp"])),
                winner=(lambda r: {k:v for k,v in r.items() if k!="delta_pp"})(min(trace, key=lambda r:r["delta_pp"])),
            )
        summary.setdefault(f"layer_{layer:02d}",{})[label]=phase_stats

    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("receipts", type=Path)
    ap.add_argument("summary", type=Path)
    args = ap.parse_args()
    cases=[]
    for path in sorted(args.receipts.glob("*.json.gz")):
        with gzip.open(path, "rt") as f:
            cases.append(json.load(f))
    summary=summarize(cases)
    args.summary.write_text(json.dumps(summary, indent=2,sort_keys=True)+"\n")
    for layer, labels in summary.items():
        for label, stats in labels.items():
            if label.startswith("case/") or label in ("pg19","ruler"):
                continue
            row=stats["all"]; warm=stats["warm"]
            print(f'{layer:8} {label:16} n={row["calls"]:4d} wins={row["wins"]:4d} '
                  f'delta MB={row["delta_B"]/1.e6:9.3f} p95 pp={row["paired_p95_pp"]:+7.3f} '
                  f'warm p95={warm["paired_p95_pp"]:+7.3f} '
                  f'K p95%={row["static_key_p95_pct"]:.3f}->{row["regional_key_p95_pct"]:.3f} '
                  f'closed={warm["closed_range"]} fallbacks={row["fallbacks"]}')


if __name__ == "__main__":
    main()

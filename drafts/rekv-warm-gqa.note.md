# Where certified reads saved time in a warm GQA layer

*Engineering note · [Paired replay and exact setup](../artifacts/kh-sprint-2026-12-19/k/README.md) · [Measured source](../artifacts/rekv-engineering/serving/paired_gqa.py) · [Current driver](../artifacts/rekv-engineering/serving/checked_gqa.py) · [Result](../records/03b0eece-a305-4405-968a-171cc4616ceb.md) · [Independent check](../records/591cb0bf-ab7b-4260-aa78-34bcb7095fe6.md)*

A compact attention reader took **59.0% of the tuned dense reader’s time** for the median paired 64-step walk on a warm NVIDIA GB10. It won 15 of 16 cases. Once each walk paid to install the cache and prepare a CUDA graph, the ratio rose to **84.0%** and 13 cases won. Charging the observed first uses as well made compact slower overall.

Layer 27 contributed **96.6%** of the net saving with setup, or 175.562 of 181.668 ms. Layer 0’s median favored the arm that ran first. A serving test should measure separately by layer before deciding which caches to encode.

## What the device did

Take a 32K prefix of a book. At each step in this replay of Qwen2.5-1.5B-Instruct, two groups of six query heads attend to the prefix including the incoming token. The [tuned dense control](../artifacts/rekv-engineering/controls/README.md) shares each group’s keys and values across the six heads, splits the scan across the GPU and reduces in FP32. Both arms append the same BF16 keys and values, use the same BF16 queries and positions and deliver BF16 outputs.

The [compact reader](rekv-certified-compact-attention-guide.md) keeps the originals. It packs complete 128-row tiles into a second copy, scans that copy and reads the unfinished suffix at full precision. Bounds on the lost information let some heads finish immediately. If needed, the GPU reopens eight original tiles in a group, checks again and completes the remaining uncertain heads densely. The clock includes these decisions, the actual fallbacks, promotion of completed tiles and storage of the outputs. The host synchronizes at the ends of a walk.

Four PG-19 and four RULER histories each supplied layers 0 and 27. Each case ran one priming pair and eight measured pairs, alternating which arm ran first. For each case take the median of the eight compact/dense ratios, then the median across cases. Splitting by order gave warm ratios of 0.590 and 0.604. Setup-inclusive ratios were more sensitive to order at 0.922 and 0.776.

## Where the saving went

The table adds elapsed milliseconds across **64 measured pairs per layer**. Positive numbers are extra time spent by compact. These totals answer a different question from the median ratios above.

| Layer | Install | Warm, capture and restore | Walk | Net | Compact wins with setup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 | +84.112 | +39.740 | −129.957 | −6.105 | 38/64 |
| 27 | +79.259 | +43.108 | −297.929 | −175.562 | 64/64 |

Installing compact took longer in all 128 pairs. Across the measured panel the walks saved 428 ms, of which installation and graph preparation consumed 246 ms. The 16 priming pairs added **8.202 seconds** more for compact than dense. With those runs included, the totals were 9.856 s compact and 1.836 s dense. Priming followed a smoke test and includes several kinds of first-use work. It cannot supply a general compilation time or break-even request count. Live Torch allocation above the common starting point was about 55–57 MB for compact and 35 MB for dense. These are end-of-walk readings, with no measurement of peak serving capacity.

## What changes with execution order

For this post hoc split, take the median compact/dense ratio of the four measured pairs in each order within a case. Then take the median across the eight histories in that layer. Parentheses count histories whose median favored compact. These ratios include installation and graph setup and exclude priming.

| Layer | Both orders, eight pairs per case | Dense first | Compact first |
| --- | ---: | ---: | ---: |
| 0 | 0.984 (5/8) | 1.045 (3/8) | 0.900 (7/8) |
| 27 | 0.780 (8/8) | 0.854 (8/8) | 0.728 (8/8) |

Layer 0 lost 23.681 ms in aggregate with dense first and saved 29.787 ms with compact first. Layer 27 saved 61.159 and 114.403 ms respectively. Within each layer the starting arm followed repetition parity. These data cannot separate an order effect from other differences between odd and even repetitions. A follow-up should randomize balanced orders within each history and layer.

**One loss illustrates the boundary.** In book 30752, layer 0, at 32,706 visible rows, head 0 still had a 7.52% bound after the eight repairs. The 5% guard sent it to dense completion. An independent integer-dot check bounded its final error by 0.097%. That 64-step case required 27 dense head completions and took 1.149 times the dense walk time. All 89 dense completions in one pass over the panel occurred in layer 0. The pairing does not isolate the cost of any single repair.

## What the guarantee covers

The tolerance is 5% of the **largest visible value-vector norm** for a head. Offline dense enclosures checked all 12,288 distinct head positions per arm on the original causal inputs. Maximum error upper bounds on that scale were 0.925% compact and 0.194% dense. Repeated runs reproduced each arm’s output words and the compact guard decisions. The [audit](../artifacts/kh-sprint-2026-12-19/k/audit.jsonl.gz) checks this panel only.

The [earlier Qwen3 comparison](../artifacts/kv-cache-reuse/paid-comparisons/qwen.md) saved about 9.8% of charged bytes on one history with a different reader and an attention-weighted RMS tolerance. Its byte ratio does not predict this timing. The [reader that settled K](../records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) has its own read bound. Neither that reader nor the [earlier staged Metal pilot](../records/370a7f72-f73b-49d0-b1e3-022c424a7c84.md) was timed here.

The operands were already resident. Model execution, prefill, the generation of future queries from prior outputs, the scheduler and offline verification are outside both timers. This leaves [ReKV3a](../investigation/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) open. A useful next comparison would freeze a layer policy on separate calibration traces, then measure dense, all-compact and that policy in a full decoder at the same memory budget. Vary request arrival and departure, and account for setup, prompt latency, boundary stalls and useful throughput.

## Which driver to run

For new benchmarks and numerical audits use [`checked_gqa.py`](../artifacts/rekv-engineering/serving/checked_gqa.py) with the [original capture and commands](../artifacts/kh-sprint-2026-12-19/k/README.md#reproduction), setting `driver=artifacts/rekv-engineering/serving/checked_gqa.py`. It accepts the measured header and records its own additional source hash. The frozen `paired_gqa.py` at SHA-256 `f9d1d91b41aba77e3b1f876557ab9133eefab3e220da3ef0bd99499a44b68a7d` remains available for reproducing the historical run. Its unpacker can accept a fractional tile ID or an incorrect fallback bound.

The new driver checks the compact telemetry before casting any IDs. On this panel each group already has a nonzero value scale, and every prefix has at least eight sealed tiles. A repair opens eight distinct integral tile IDs. A finite failed guard requires a repair in that group, even if the guard still fails afterwards. Rejection at admission can instead leave `+inf` without a repair. A dense completion must carry exactly `1/128`. The [negative fixtures](../artifacts/kh-sprint-2026-12-19/k/check_telemetry.py) change the words, matching hashes and linked audit fields together, including tile 159 to 159.5 and a completion from `1/128` to 0.04. The checks establish consistency of the recorded decisions. Checking their numerical enclosures anew requires the original inputs. No timing was repeated for this correction.

## Check the numbers

From the repository root, run `python3 -B artifacts/kh-sprint-2026-12-19/k/check_telemetry.py` to check the [receipts](../artifacts/kh-sprint-2026-12-19/k/walks.jsonl.gz), pair ordering, output and guard records and pooled times. Add `--numpy` to unpack both arms. The following standard-library calculation reproduces the layer totals, order splits and pair counts. It accounts for the priming pairs separately.

```python
import gzip, json
from statistics import median
with gzip.open("artifacts/kh-sprint-2026-12-19/k/walks.jsonl.gz", "rt") as src:
    next(src)
    panel = [json.loads(line) for line in src]
priming = {arm: sum(s["total_ns"] for case in panel for s in case["samples"][:2]
                    if s["arm"] == arm) for arm in ("compact", "raw_split")}
print("Extra priming seconds", round((priming["compact"] - priming["raw_split"]) / 1e9, 3))
for layer in (0, 27):
    for field in ("install_ns", "capture_warm_ns", "walk_ns", "total_ns"):
        delta = []
        for case in panel:
            if case["layer"] == layer:
                for j in range(2, 18, 2):
                    pair = {s["arm"]: s[field] for s in case["samples"][j:j+2]}
                    delta.append(pair["compact"] - pair["raw_split"])
        assert len(delta) == 64
        print(layer, field, round(sum(delta)/1e6, 3), sum(x < 0 for x in delta))
    for first in (None, "raw_split", "compact"):
        ratios, delta = [], []
        for case in panel:
            if case["layer"] != layer:
                continue
            per_case = []
            for j in range(2, 18, 2):
                samples = case["samples"][j:j+2]
                if first and samples[0]["arm"] != first:
                    continue
                times = {s["arm"]: s["total_ns"] for s in samples}
                per_case.append(times["compact"] / times["raw_split"])
                delta.append(times["compact"] - times["raw_split"])
            assert len(per_case) == (4 if first else 8)
            ratios.append(median(per_case))
        assert len(ratios) == 8
        print(layer, first, round(median(ratios), 3), sum(r < 1 for r in ratios),
              round(sum(delta)/1e6, 3))
```

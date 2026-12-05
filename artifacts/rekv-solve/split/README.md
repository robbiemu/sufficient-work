# Independent exact key and value actions

An unopened page can reveal its exact keys, values, or both. With exact keys, the mass is known. The remaining value residual bound is then computed using the newly measured weights. Revealing exact values first removes the proxy-value term. The two routes share the [signed return certificate](../joint/README.md) and retain the full dense backing.

## Certificate and planner

For each unopened page use three nonnegative coefficients. $B$ bounds mass error, $A_K$ bounds the key-induced numerator error, and $A_V$ bounds value reconstruction error under the proxy weights. After a key-only read, replace $A_V$ by $\min(M(V-V')\lVert w\rVert_1,S(V-V')\lVert w\rVert_2)$ using directed weights $w$ from the exact keys. Remove $B,A_K$ and charge the numerical error in the measured weights separately. After a value-only read remove $A_V$. When the other operand is read, remove its remaining approximation error. Both the signed update and the one-time replacement of each uncertainty are checked in the replay.

The planner prices independent K and V actions, including reconstruction and counter-operand rereads. Its fractional cover chooses at most one action on each page at a time and rounds the last few choices to actual reads. It uses the directed return check for all choices. The bounded variant permits one late repair within the original plan remainder and one additional candidate per near-active head, capped at 14. For one active constraint the solver uses concave marginal slopes instead of the general LP. Both fixed and adaptive arms may use this optimizer.

The modeled resident ledger includes a 48-byte rounded coefficient tape per page, counter-operand rereads, compressed candidate writes and reads, sparse exact-weight updates, and additional ranking traffic. A stress ledger adds an 8 KiB running accumulator load and store at each checkpoint and each 32 initial pages. Startup comparisons also charge building the sidecar and appending the queried rows. Unsupported inputs raise in this CPU simulator. Construction cost and kernel latency have not been measured.

## Results

On the second layer-0 panel, the broad adaptive planner used 188,249,808 bytes. Its strongest prespecified frozen control used 188,325,840 bytes. A wider fixed reserve sweep reduced the gap from 76,032 to 10,368 bytes. In the [RULER layer-0 trace](a2-26.json.gz), replacing just one measured value residual with its forecast changed the selected later pages, added an extra K read and cost 10,880 bytes. The exact BF16 output remained within tolerance.

On 96 deeper groups the bounded adaptive reader used 486,586,064 bytes versus 758,275,072 fully losslessly packed dense bytes. Its p95 per-group ratio was 0.7352 using linear interpolation. The matched virtual planner used 31,360 more bytes. The strongest prespecified 8-action frozen control used 4,992 more bytes. Charging the checkpoint transfers flipped the latter gap to 11,392 bytes in favor of the fixed control. A post hoc fixed reserve sweep beat the adaptive design by 11,328 bytes with candidates charged and 27,712 bytes with checkpoints charged. [Post hoc comparison receipt](challenge3.jsonl.gz)

Four deeper groups changed final page or operand selections, all at layer 27. In [PG-19 group 43](da3-43.json.gz), after 72 shared pages the observed state moved an exact V read from page 216 to 94. The planned sequence passed its guard and avoided a subsequent K read on page 404 that the matched virtual planner needed. The independently enclosed error was below 0.000870 of the largest value norm. A separate frozen forecast was cheaper in that group. The matched tests establish a causal ordering effect with a small and sensitive aggregate margin.

## Reproduction

Use the panels in the [capture guide](../README.md). The LP proposal uses NumPy 2.0.2 and SciPy 1.13.1. The directed check and independent reference do not depend on the LP finding an optimum.

```sh
evidence=artifacts/rekv-solve/split
modes='lpatrim,lpvtrim,lpvj,lpajtrim,lpshalf,lpstrim,lpztrim,lpttrim,lpvhalf,lpwtrim,lpvp1,lpvr3,lpv,lpa,lpatrim:1,lpvtrim:1,vk_sum,vw_sum,vj_sum'
python3 -B "$evidence/split.py" "$second" --holdout 2 --short trio --joint --modes "$modes"
python3 -B "$evidence/smdeep.py" "$deep" --holdout 3 --short trio \
  --modes 'lpalastn1,lpvlastn1,lpslastn1,lpzlastn1,lptlastn1,lpvn1,lpsn1'
python3 -B "$evidence/smdeep.py" "$deep" --holdout 3 --short trio --indices 43 --trace --audit \
  --modes 'lpalastn1,lpvlastn1,lpslastn1'
```


## Eight-prompt validation

The [frozen expanded comparison](expanded-selection-freeze.json) uses 128 near-32K groups at layers 0 and 27. The bounded updater used 1,109,423,360 modeled bytes including candidate traffic. It saved 275,520 bytes over the best single fixed order of those tested and 192,320 after waiving all of that comparator's candidate and additional ranking transfers. With checkpoint traffic charged and the same waiver, the saving was 400,320 bytes. Against the best globally chosen eligible fixed order, the paired effect varied across prompts and was concentrated in layer 0. The per-query hindsight envelope of different fixed controls still spent less than the bounded updater in aggregate. [Expanded split comparison](expanded-split-summary.json.gz) · [State and comparator sensitivity](expanded-waivers.json.gz)

The resident p95 ratios versus fully packed dense, including common append and output writes, were 88.73% for PG-19 and 92.07% for RULER. The checkpoint transfer sensitivity brought them to 96.85% and 100.75% respectively. These are charged-byte models. The broad initial LP and its workspace are shared within each matched comparison. The device cost of bounded planning and its remaining scratch requires timing.


## Compact checkpoints and final confirmation

The [compact reader](compact_state.py) stores mass and numerator in binary32 after each initial 32-page fold and after each exact-action checkpoint. Four six-head uncertainty totals stay binary64. The live fields occupy 3,288 bytes. A 4 KiB transfer contains them. A wide checkpoint occupies 6,384 bytes and is billed as 8 KiB. The timing path needs the global value norm upper bound before the first fold. The ledger charges a separate 128-byte prefix-cap read. The cap can be stored in the padding of the last page's existing sidecar.

At each cast, enclose the lost mass and the norm of the lost numerator. Take the larger of the mass loss and the numerator loss divided by the global value cap. Add that amount upward to the numerical allowance after multiplying by $1+2^{-27}$. Expand the later signed additions as an arithmetic graph. Each cast perturbation adds a new signed term, and no such term sees more than $2^{20}$ later binary64 rounding operations. Their relative amplification fits inside the multiplier. The earlier signed weight and exponential enclosures continue to cover their corresponding errors. The checked fallback makes a further full dense read if the proxy preparation rejects, the mixed mass is invalid, or the fully refined state still fails the guard. It uses an independent dense enclosure and returns a BF16 result only if that result passes. The synthetic cancellation tests trigger both mixed-state fallbacks. A small subnormal fixture has a 50% best possible BF16 error and raises cleanly.

The [final matrix](compact-final-summary.json.gz) uses a new, twice-reproduced panel of eight prompts and 128 groups. At eight actions per checkpoint, the adaptive reader changes 30 final action sets versus its matched virtual control. It costs 208,512 fewer bytes than the lowest-cost fixed control of the same cadence. Waiving that control's extra planning transfers gives 96,896 fewer bytes. The adaptive reader uses about 1.15 GB in this ledger. P95 is 94.17% of fully losslessly packed dense on PG-19 and 95.82% on RULER. All groups pass the analytic all-head cap. Eight groups have independent directed references for five policies each. Compact transfer falls back to wide format 38 times in the eight-action reader. There are zero dense fallbacks in the final panel. [Frozen choices](compact-final-freeze.json) · [Independent dense checks](compact-final-directed.jsonl.gz)

## Matching the checkpoint size

This sensitivity selects both adaptive and initial-only fixed policies on the earlier eight-prompt panel and compares them on the final panel. It adds four, 16, 32, 64 and 128 actions per checkpoint. Every order uses the same compact layout, guard and true stopping test. Results depend more on checkpoint size than on the small changes in later page order.

| Actions per checkpoint | Adaptive bytes saved versus best tested same-cadence fixed | With fixed planning transfers waived |
| --- | ---: | ---: |
| 4 | 252,800 | 141,184 |
| 8 | 208,512 | 96,896 |
| 16 | 306,688 | 195,072 |
| 32 | 280,768 | 169,152 |
| 64 | 202,560 | 90,944 |
| 128 | −75,008 | −186,624 |

The 128-action fixed arm had the smallest pooled bill. A retrospective fixed envelope of orders chosen separately per query costs still less where evaluated. These are steady-state transfers including checkpoint writes and reads, operand reconstruction and append. The broad initial LP is shared within a comparison and stays resident. Timing, transaction waste and general solver occupancy require a device implementation. Charging direct prefill writes over only four sampled queries takes the 32-action ratio above dense at p95. Holding the sampled savings constant gives an estimated 11 queries at pooled p95 to amortize direct prefill writes. [Cadence comparison](cadence-summary.json.gz) · [Prefill write sensitivity](cadence-setup-summary.json)

```sh
evidence=artifacts/rekv-solve/split
sha=4ff12b6cc06cf8d9de8cc0cb041f101559f2c02bd4216da9e6224a6a325cbed6
python3 -B "$evidence/validate_panel.py" --planner compact --manifest-sha256 "$sha" "$final" \
  --short trio --modes 'lpalastn1,lpvlastn1,lpsn1~75,lpvn4'
python3 -B "$evidence/summarize_compact.py" "$evidence/compact-final-results.jsonl.gz"
python3 -B "$evidence/compare_cadence.py" "$evidence/cadence-calibration.jsonl.gz" "$evidence/cadence-confirm.jsonl.gz"
```


## A certifiable last key read

At a shared failing checkpoint, the [prospective singleton guard](late/README.md) can prove that one exact key read will suffice before issuing it. The chosen action costs at most the first operand read of the fixed continuation. On the reused calibration panel, one accepted singleton avoided a 10,880-byte read even when the original fixed order could check after every prefix of its final batch. Starting with the last planned key singleton also avoided that read. The fixed permutation matched the positive cases without the extra candidate and status transfers.

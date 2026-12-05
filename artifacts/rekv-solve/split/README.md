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

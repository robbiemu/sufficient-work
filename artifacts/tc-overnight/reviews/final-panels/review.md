# Independent review of the single-query panels

**Reproduced at the saved numerical precision.** The [authorization](../../t/authorization.json) permits head selection for Kendall agreement and centered direction. Both passed on all 26 final panels. Recall and the joint endpoint require full scoring under the bank rule. The observed clock totals support an accounting comparison for the complete audit. They leave the runtime of a ranking-only deployment open.

This check addresses the diagnostic question attributed to LESSER §6 in [the project map](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md). It covers the frozen Qwen2.5-0.5B checkpoint on short MMLU answer tasks. Each request scores 64 candidates against a single query by numerical gradient cosine. Prompts are capped at 64 tokens. [T's criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remains open here. Approximate overlap, concordance and update similarity leave individual score-cutoff decisions unresolved. There is no training trajectory or downstream accuracy measurement.

## Evidence and reproduction

The [input manifest](inputs.sha256) pins the four report revisions, all 57 receipts, code, plans and controls. With CPython 3.11.15, all four drivers produced byte-identical reports. The [independent checker](check.py) uses only the standard library and imports no study code. Its [output](check.txt) includes the mismatches from rejected development runs and a constructed tie sensitivity check. From the repository root, run the following commands.

```sh
set -e
a=artifacts/tc-overnight
r=$a/reviews/final-panels
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
tmp=$(mktemp -d)
python3.11 -B "$r/check.py" > "$tmp/check.txt"
cmp "$tmp/check.txt" "$r/check.txt"
cd "$a"
export PYTHONPATH="$PWD/t:$PWD/checks:$PWD/shared"
python3.11 -B t/selection.py --seal
python3.11 -B t/selection.py > "$tmp/selection.json"
python3.11 -B t/provenance.py > "$tmp/provenance.json"
python3.11 -B t/layer_report.py > "$tmp/layers.json"
python3.11 -B t/profile_summary.py > "$tmp/layer-summary.json"
for report in selection provenance layers layer-summary
do
  cmp "$tmp/$report.json" "reports/$report.json"
done
```

## Decisions and numerical controls

The [training plan](../../plans/training.md) digest matches the [draws](../../plans/draws.json). The five development, 26 audit and 26 final subjects are disjoint. All saved permutations, 16-pair lists and panel indices have the required form. All audit file digests and the four decisions recomputed from those files match the seal. Every final receipt references that seal and the same decisions. These checks establish the dependencies. Uniform independent randomness, wall-clock precedence, absence of earlier inspection and the complete execution history require additional trust in the capture process. The [execution schedule](../../plans/execution.md) and [secondary tests](../../plans/selection-supplement.md) leave the primary gates fixed. The [controls](../../plans/diagnostics.md), [reuse plan](../../plans/reuse.md) and [layer study](../../plans/layer-profile.md) serve explanatory purposes.

I inspected the [builder](../../t/make_panels.py), [input code](../../t/night_data.py), [scorer](../../t/night_score.py) and [direction code](../../t/night_direction.py). The pinned implementation computes the next-token residual over the vocabulary. It contracts linear-weight gradients across token pairs and includes biases, normalization scales and both cross terms of the tied embedding. The inexpensive order uses the isolated output copy. The five development linear combinations give 15 checks against [explicit squared norms](../../t/development-gradient.json), with maximum relative error 4.70 × 10⁻⁶ rounded up. The [eight-row control](../../t/development-slabs.json) reproduces 234 group Gram entries within 1.66 × 10⁻¹⁴ on its scaled measure. Neither control gives a uniform error bound on the bank.

I checked all saved score triples, sorted by decreasing numerical score and increasing candidate position, and compared the full order with the head and query-label-first controls. The update calculation uses full-gradient means of both selections. I recomputed their raw cosine and their cosine after subtracting the candidate pool mean. All symmetrized 3 × 3 group and total Gram matrices have nonnegative principal minors as exact dyadics. Both centered norms are positive throughout. The exact centered test on squared norms $a,b$ and inner product $c$ requires $c\ge0$ and $25c^2\ge16ab$. All decisions match. The lowest centered cosine is 0.87357 on audit and 0.85465 on final. The lowest final raw cosine is 0.80107. All 57 panels are present. The policy counts undefined directions as misses. The scorer stops on invalid score operands.

| Comparison to full | Recall ≥12/16 | Kendall ≥0.5 | Exact set | Exact order |
| --- | ---: | ---: | ---: | ---: |
| Audit head | 25 | 26 | 7 | 0 |
| Audit label only | 19 | 2 | 5 | 0 |
| Final head | 25 | 26 | 9 | 0 |
| Final label only | 19 | 3 | 3 | 0 |

[High school physics](../../t/panels/audit-14.json) blocked recall authorization with 11 hits. [College chemistry](../../t/panels/final-08.json) also has 11 hits, despite only 132 of 2,016 discordances and centered cosine 0.96125. The rectangle tests abstained with 12 and 10 crossings respectively. Both head misses count against the joint endpoint.

**Label dependence.** On each of the 57 panels, both top sets include as many query-label matches as possible. For $m\le16$ matches, both include all $m$. For $m>16$, both draw 16 from the same $m$, so their intersection has at least $32-m$ members. These observed quotas force at least 12 hits on 16 audit and 18 final panels. They force identical sets when $m=16$, on five audit and three final panels. Among the remaining eight final panels, head and label-only reach 12 hits on seven and one respectively. The full quota is observed after scoring. Full ranks every match ahead of every nonmatch on only 23 audit and 24 final panels.

The cap truncates 945 of 1,690 audit and 1,026 of 1,690 final inputs. On [moral scenarios](../../t/panels/final-14.json), every input was truncated. Both methods have four distinct score triples, one per label, with 487 tied pairs and 16 query-label matches. A constructed change of at most $1.78\times10^{-15}$ to the head scores reverses the within-tie orders, leaving the exact set unchanged and moving Kendall from 0.792 to 0.309. This sensitivity example illustrates the need for the registered priority. It is a hypothetical perturbation. The other observed ties are in college physics and formal logic. No tie straddles position 16.

## Risk and work

For 52 fixed outcomes and a uniform 26-subject audit, the probability of missing six specified failures equals $\binom{26}{6}/\binom{52}{6}=253/22372$. A union bound over the four frozen endpoints gives an upper bound of $253/5593$ for authorizing any endpoint with six or more failures left in the final bank. This is an unconditional randomization guarantee. It presumes fixed outcomes under reassignment, including numerical stability across stage, run order and restart handling. It gives no per-task guarantee or extrapolation to other distributions.

I recomputed the [rectangle tail](../../t/theory/pilot-rank-revised.md) from independent hypergeometric counts of missed insiders and winning outsiders. The 16 independent pairs sampled with replacement have bad-panel pass probability at most $(1511/2016)^{16}$. For [the further Kendall bounds](../../t/theory/pilot_kendall.md), I checked the graph shift argument and independently tabulated the two hinge sums over edge counts. The shift preserves the sum and weakly increases the spread of paired induced counts, so the convex hinge sum cannot decrease. The terminal graph has an isolated or universal vertex. Splitting on inclusion gives the two branches. The 29-subset weights for the stratified test are bounded above by the registered coefficients divided by 1,000. A pass forces conditional mean discordances at most 26 and mean hinge at radius 40 at least 14.

The counts below are separate simulations on the fixed receipts. Each row uses 26 final full queries. Rectangle and weighted also use 26 head queries. Full candidate counts include completion on abstention. Physical counts include padding. Head candidates exclude folded readout results.

| Test | Bad-panel pass bound rounded up | Audit passes | Final passes | Final fallback | Final full logical / physical | Final physical head |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rectangle recall | 0.046334 | 13 | 14 | 12 | 1,216 / 1,216 | 1,664 |
| 16 pairs | 0.009918 | 5 | 1 | 25 | 1,627 / 1,692 | 40 |
| Uniform 32 | 0.049743 | 13 | 19 | 7 | 1,056 / 1,056 | 608 |
| Weighted | 0.049535 | 3 | 5 | 21 | 1,504 / 1,504 | 1,664 |

All four rules had zero wrong assurances on audit and final, both per attempt and among passes. Neither stratum contains a Kendall miss, so it provides no empirical estimate of behavior on bad Kendall panels. The probability bounds concern a single draw on a fixed bad panel. They give no conditional error rate among passes and no joint guarantee for choosing between rules. The pilot scorers must reproduce restrictions of the fixed orders. The [deployment code](../../t/night_deploy.py) checks regrouped restrictions and decisions on the timing subset. Its executions, the four-query control and the mixture trial are outside this review.

The [selection report](../../reports/selection.json) charges 4,910.050 seconds for the multi-endpoint audit including carried work and 612.254 for final head scoring with encoding. Full scoring and encoding over all 52 totals 3,179.048 seconds. The resulting trace ratio is 1.737094. The full fallback route gives 2.043668. The audit includes direction recovery, tape and journal work. Scoring times exclude the recorded tape and folded-head intervals, and can retain instrumentation and memory effects. Separately, adding both audit scoring times, final head time and both encoding times yields 2,816.901 seconds or 0.886083 for a ranking-only arithmetic comparison before gate checks and overheads. A folded head might reduce this further. Its standalone cost is unmeasured in these traces. The audit and final setup groups represented in receipts sum to 31.221 and 31.605 seconds. None of these ratios establishes standalone elapsed time or the full cost of interruptions, checking, offline processing or applying an update.

## Resumption and layer diagnostics

The [provenance report](../../reports/provenance.json) agrees with the saved parts. Audit 06 restores a full pair. Audit 10–12 carry 53, 34 and 53 pieces. Final 01, 02, 03 and 22 carry 43, 43, 15 and 54. Final 03 repeats a full singleton with the [factor digest check](../../t/night_exact.py). The [legacy wrapper](../../t/night_current.py) compares just the norm after a partial-pass restart. Its repeat list is local to each invocation. The legacy audit completions show no partial score passes on their final invocations. An earlier interrupted invocation could finish a pass after repeating its query, then stop during direction work. The completing invocation would show an entirely saved pass and no repeat. Whole-job logs would be needed to exclude this history and charge all stops. Two accepted development replays agree exactly with their original scores, orders, update matrices and decisions. The rejected development attempts on [anatomy](../../t/rejected-01.json) and [machine learning](../../t/rejected-03.json) show numerical score changes up to 0.00001324 with unchanged orders and failed folded-head agreement.

I checked [the per-panel layers](../../reports/layers.json) and [their summary](../../reports/layer-summary.json) on all 26 final tasks. Exact sums of the recorded dyadic parts reproduce both original orders. The maximum scaled reduction difference is $8.09\times10^{-15}$ rounded up. The tied embedding contributes 68.21% and 68.67% of summed centered squared norms for the head and full selections and 23.93% of summed squared differences.

For the [metric-family result](../../t/theory/layer-metrics.md), fixing one squared norm and the norm ratio leaves a linear comparison with at most two active vertices needed at a minimum. After filtering edges by endpoint signs and norm ratios, I split the remaining segments where either dot changes sign and checked the signed cubic by discriminant. I also enumerated all insider subsets for the displacement bound. All 104,832 pair-family checks reproduce the reported counts. Of the possible reversals, 249 unrestricted and 82 under the half-mean lower bound require a mixture. The sufficient recall and Kendall tests cover 1 and 0 unrestricted panels, then 18 and 7 with the lower bound. The exact-set counts are 1 and 2 respectively. Neither family preserves a complete order. Moral scenarios is the sole unrestricted recall certificate. A failed sufficient test can reflect incompatible witnesses across edges.

For the 156 fixed-set update tests I checked a failing vertex or exhibited one positive rational scale $t$ with $2(at^2+b)\le5ct$ at every vertex, sufficient by summing and applying arithmetic-geometric mean. The centered and raw counts are 26 and 26 unweighted, 19 and 19 unrestricted, and 25 and 24 with the lower bound. These tests hold the selected sets fixed and require full evidence. The reported observer copies took 0.013602 seconds within acquisition. The layer study depends on the full probes and update contractions already paid for by the primary panels. Recomputing reweighted selections, acquiring gradients and performing offline analysis are separate costs.

This was a local numerical and source review. I did not access weights, raw prompts, private tapes, worker logs or the remote machine. File digests bind the supplied inputs. They cannot independently validate the external data, all gradients, capture chronology or resource history.


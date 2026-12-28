# Which key gradients track the full order?

**Supported on the stored requests.** Adding every key weight and bias of the last two blocks to the untied readout met the first-query Kendall target on 15 of 16 [70M](../../selection/results/keys-transfer-70.json) panels and 4 of the same 16 [160M](../../selection/results/keys-transfer-160.json) panels. Centered-direction successes fell from 14 to 3. The [plan](../../plans/keys.md) distinguishes this metric from taking two individual heads. The latter chose heads by query energy and gave 10 then 1 Kendall successes and 3 then 2 direction successes.

| Readout plus both key projections | Requests | Kendall ≥ ½ | Centered ≥ .8 | ≥12 hits | Exact set | Kendall releases |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Original index 0](../../selection/results/keys-old-training.json), first | 8 | 8 | 8 | 8 | 3 | 8 |
| Original index 0, mean | 8 | 8 | 8 | 8 | 4 | 8 |
| [Original indices 2–3](../../selection/results/keys-old-held.json), first | 16 | 16 | 16 | 16 | 10 | 16 |
| Original indices 2–3, mean | 16 | 16 | 16 | 16 | 9 | 16 |
| Transfer 70M, first | 16 | 15 | 14 | 14 | 5 | 12 |
| Transfer 70M, mean | 16 | 15 | 14 | 14 | 3 | 13 |
| Transfer 160M, first | 16 | 4 | 3 | 3 | 0 | 0 |
| Transfer 160M, mean | 16 | 2 | 1 | 0 | 0 | 0 |

Each original panel supplies two losses. Its outcomes were already known for other proxies. The optional original indices 4–7 are absent. Both models use the same transfer panel IDs, tasks and pilot draws. Mean queries reuse all four validation gradients. These paired measurements give no isolated effect of changing depth. On transfer the readout alone reached zero Kendall successes. The readout with the last two complete attention groups and the key proxy made identical pilot decisions, yet their first-query top sets differed on six 70M panels and seven 160M panels. Seven of the twelve 70M key releases missed the exact set. [All controls and means](check.txt)

## Intact metric and changed derivatives

[Key collection](../../selection/keys.py) detaches the input to the last two blocks and runs their actual reverse pass. For one head let $x_t$ be the input to the fused projection and $d_t$ the loss cotangent on its key output. The parameter gradient including bias is $D=\sum_t d_t[x_t^\top,1]$. Disjoint output rows make the heads' Grams additive. The original index-zero records report maximum scaled discrepancy $2.27\times10^{-15}$ rounded up against the separately assembled intact key Grams. The [report](../../selection/key_report.py) checks that removing each layer's summed key Gram leaves a positive semidefinite remainder within tolerance. That check alone cannot identify which coordinates were removed.

The earlier [intervention](../../selection/contrasts.py) zeroed key cotangents at **every** block, altering upstream derivatives while preserving losses and readout gradients. Its [saved summary](../../selection/results/effects.json) gives 8/8 first-query readout successes on both endpoints against this changed reference, up from 0/8 intact. That intervention addresses backward dependence. The table above uses intact derivatives throughout. Neither experiment identifies a forward causal effect, training benefit or universal layer rule.

Position contributions share parameter rows. Writing $D=F+R$ for the first and remaining terms gives $\|F\|^2+\|R\|^2+2\langle F,R\rangle$. In `openbook0-letter`, layer 5 head 5, the three candidate trace ratios are $7.078333+3.777951-9.856284=1$. A first-term metric can therefore exceed the intact energy. Shared first tokens give common $x_0$ and a first-term Gram proportional to the cotangent Gram with factor $1+\|x_0\|^2$. The four Wiki panels have 43, 42, 41 and 37 distinct initial groups among 68 rows. A single shared factor is unjustified there.

In 70M transfer blocks 4 and 5 the mean first-position cotangent squared shares are .053 and .051, against .189 and .093 in 160M blocks 10 and 11. The first-term parameter trace ratios are .089, .048, .075 and .026 respectively. These are distinct from activation lengths. Reported median input ratios compare first length to later RMS length **including right padding**. In `160-common2` block 11 the ratio changes from .355 to .264 excluding padding. Only 1,424 of 3,712 later candidate slots are real. Padded cotangents were zero in the samples, so padding affects later per-token averages but contributes zero to $D$. Across transfer layer totals the first 16 rotary coordinates accounted for at most .132% of squared key length and bias at most $1.31\times10^{-8}$ of it. These overlapping coordinates give no separate ablation result.

## Normalization, payment and limits

The proxy uses its own candidate and query norms. The four gradients are averaged before normalization. Full updates use unnormalized gradients with coefficients $4\mathbf1_S-1$ for centered comparison or $\mathbf1_S$ for raw. First-query key-only energy averages 66.78% then 27.69% of full query squared length, reaching 90.06% then 37.27% with readout. In `70-common2` the combined share is .751 yet 553 of 2,016 pairs disagree, giving $\tau=1-553/1008=.45139$, six hits and centered cosine .198. In `160-common2` raw cosine .808 becomes .552 centered. Substituting full candidate norms removes IDs 12 and 28 and adds 34 and 52. This would also require extra information.

A fixed rule pays for the full query, both scores on 32 uniform full rows, and 32 more proxy rows on release or 32 more full rows on refusal. Selecting heads requires all relevant query head lengths. The pilot releases the ranking at 48 sampled inversions or fewer. With reuse this gives 640 full and 384 proxy-only candidate evaluations on 70M first queries, then 1,024 full on 160M. Each released proxy row still needs the forward and suffix backward computations. The [fixed-rule risk argument](../transfer/review.md) requires invariant restrictions of the fixed orders and covers Kendall alone. Choosing across pilots, errors conditional on release and deployment runtime need separate evidence. Acquisition already bought every full row and the additional key capture. The attention clocks time another method.

For the [local LESSER §6 question](../../../tc-overnight/reports/selection.md) these observations localize a useful metric in one checkpoint and expose its transfer limit. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still needs deterministic individual cutoff guarantees and savings. A useful follow-up is to test whether the larger model's successful suffix rankings survive retaining only its key coordinates and readout.

## Replay

This internal Codex review checked all four summaries against their per-request rows and compared controls with the original and transfer results. No undefined directions, candidate score ties or top-set gaps at most $10^{-8}$ were reported. Increasing candidate ID breaks score ties. Layer then head index breaks query energy ties. Transfer control cosines differed by less than $3.34\times10^{-16}$ with identical decisions. The [checker](check.py) also runs `key_report.file` on the three named samples, one at a time. An independent integer replay of their binary64 Gram entries checks top sets, pilot and population inversions, head choices and direction thresholds under both queries. Floating outputs use tolerance. Other raw receipts, model execution, acquisition chronology, draw independence, near-zero conditioning and exact real gradients remain unchecked.

Run from the repository root with Python 3.11.15 and NumPy 2.3.5 available.

~~~sh
set -e
set -o pipefail
r=artifacts/tc-followup/reviews/keys
export PYTHONPATH="artifacts/tc-followup/selection:$PYTHONPATH"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

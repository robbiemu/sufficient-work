# Independent replay of the four-query controls

**Reproduced for the saved numerical scores and updates.** On all 26 scheduled final subjects, the output head reached the recall and centered direction thresholds together 25 times when scoring against the mean of four query gradients. It passed Kendall 26 times. The [supplement](../../plans/diagnostics.md) makes these explanatory comparisons. The [authorization](../../t/authorization.json) applies to the original single query only.

The [report](../../reports/four.json) has SHA-256 `a921fae58c7ead61c3f79fc66760b10e3b873200b22f8bfbad2674ece105c612`. I replayed its [driver](../../t/four_report.py) byte for byte and ran a separate [standard-library check](check.py) importing no study code. The [input manifest](inputs.sha256) pins both sets of 26 receipts, their [draw order](../../plans/draws.json) and the relevant code and plans. Each completed subject has its scheduled index, matching canonical digest and matching model and data pins. The first label of every four-query request agrees with the singleton label.

## What changed with four queries

Each row compares a proposal to full-gradient scoring for that request on the same 64 candidates. The [training plan](../../plans/training.md) fixes top-16 overlap at 12 or more, Kendall at 0.5 or more, and cosine at 0.8 or more after subtracting the full pool mean from both selected full-gradient means. Joint success requires overlap and centered direction. Every column counts subjects out of 26.

| Proposal | Overlap | Kendall | Centered | Joint | Exact set | Exact order |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One query, head | 25 | 26 | 26 | 25 | 9 | 0 |
| One query, matching label first | 19 | 3 | 24 | 19 | 3 | 0 |
| Four queries, head | 25 | 26 | 25 | 25 | 6 | 1 |
| Four queries, label frequency | 18 | 20 | 21 | 18 | 3 | 0 |

[Computer security](../../t/four/four-16.json) explains the four-query miss. Using zero-based numbering, the 10 shared indices are `1 10 19 21 41 45 47 51 54 58`. The head alone takes `17 37 44 48 55 61` and full alone takes `9 13 18 25 32 56`. The 326 discordances in 2,016 pairs give Kendall 0.67659. The centered cosine is 0.642831 and raw cosine 0.609254. Each label occurs once among the queries, so the frequency rule selects positions 0–15, giving four hits and centered cosine −0.44336. The [single request](../../t/panels/final-16.json) had 13 head hits and centered cosine 0.94731. The single-query head missed recall only in [college chemistry](../../t/panels/final-08.json). This illustrates why the request matters even on a fixed candidate bank.

## Orders, directions and checks

* I checked the [panel builder](../../t/make_panels.py), [request driver](../../t/night_four.py), [factor replay](../../t/four_stream.py) and [decision code](../../t/four_logic.py) against the [schedule](../../plans/execution.md) and [reuse plan](../../plans/reuse.md). For candidate squared norm $n$, four dots $d_j$ and query Gram $Q$, the score is $\sum_j d_j/\sqrt{n\sum_{ij}Q_{ij}}$. Ranking by the exact signed square $s|s|/n$, with $s=\sum_j d_j$, agrees with every stored gradient order. Increasing candidate position resolves ties. Averaging individual cosines instead changed 12 head and 18 full top sets in a diagnostic calculation.
* All 3,328 fresh singleton scores match the original scores exactly. The first row of the batch of four is a distinct numerical calculation. Its head cosines match and its full cosines differ by at most $1.537\times10^{-5}$, with all original orders preserved. The [primary replay](../final-panels/review.md) and the earlier [synthetic checks](../four/review.md) cover complementary questions.
* All 6,318 common Gram entries agree exactly for the pool and the two original selections across 26 components and their totals. I verified raw and centered cosines with symmetrized binary64 cells as exact dyadics. For squared norms $a,b>0$ and dot $c$, the test is $c\ge0$ and $25c^2\ge16ab$. It agrees using both the totals and the exact sums of components. Across all controls the smallest centered squared norm divided by the larger raw selection or pool squared norm was 0.52375. For the four-query head comparison, the nearest cosine was 0.10407 from the threshold.
* For the [fixed-set metric tests](../../plans/layer-profile.md), I checked a rational $t>0$ satisfying $2(at^2+b)\le5ct$ simultaneously at every passing family’s vertices. This inequality survives nonnegative mixing and implies the cosine test by arithmetic-geometric mean. I checked failures at the indicated vertex or a rational mixture on the indicated edge. The four-query head selections passed the centered test 18 times for arbitrary nonnegative weights of mean one, and 25 times when each weight had to be at least one half. I also checked the [two-group support conditions](../trace/review.md) using exact Bernstein subdivision for polynomial signs. For the four-query head, the trace test succeeded in three cases with intersections specified and one using quotas alone. The groups are defined by the original query label. These diagnostics require full evidence.

## Boundary of an exact interpretation

The sole exact order was [moral scenarios](../../t/four/four-14.json). Both methods had one distinct score per label, with groups of 14, 15, 16 and 19 and 487 tied pairs. All 65 [primary rows](../../t/panels/final-14.json) and all four queries were truncated. Across subjects 73 of 104 query rows were truncated. Only [formal logic](../../t/four/four-11.json) also had a tied pair. No score tie crossed rank 16.

All 702 symmetrized eight-mean Gram matrices were positive semidefinite in exact dyadic arithmetic. So were all 52 matrices obtained by adjoining the full singleton or the **sum** of the four full queries to the total means, using the mean of the corresponding candidate dots for each cross term. The stored score for the four-query request uses only the norm of the query sum, the candidate norm and the sum of the dots. Direction comparisons use the selected means and the pool mean.

The individual entries can be inconsistent with a single exact collection of Euclidean vectors. Adjoin one candidate’s squared norm and four dots to the Gram matrix of the four individual queries. Of 3,328 such matrices, 35 failed exact positive semidefiniteness, all for the full method on moral scenarios. Here is a three-row witness from the two linked receipts. Convert each binary64 entry to a rational **before** averaging the two orientations. Let $Q$ be `query_grams.full.four`, $d$ be `dots.full[2]`, and $n$ be `full.rows[2][0]` from the primary panel. Indices start at zero and column 0 of $d$ is the singleton. With rows ordered candidate 2, query 2, query 0, multiply every entry by $2^{40}$.

$$
2^{40}
\begin{pmatrix}
 n&d_3&d_1\\
 d_3&Q_{22}&(Q_{20}+Q_{02})/2\\
 d_1&(Q_{20}+Q_{02})/2&Q_{00}
\end{pmatrix}
=
\begin{pmatrix}
 A&A&B\\
 A&A&B-1\\
 B&B-1&C
\end{pmatrix}.
$$

Here $A=86627275867621312$, $B=-9638592384160028$ and $C=71300137124362376$. The scaled determinant is $-A$. Exact vectors with the first two norms and dot would coincide, forcing equal dots against the third vector. In a sensitivity check all failed matrices became positive semidefinite after multiplying their diagonals by $1+2^{-40}$. The reported decisions use the original numbers. This check provides no error bound on the network derivatives.

## Charges and restarts

The [output](check.txt) reconciles every journal’s saved prefix and current pieces against the calls in the [restart driver](../../t/night_chunks.py). The [earlier restart review](../chunks/review.md) explains which costs survive. Times below are seconds. Setup is separate, grouped once per distinct start, stop and setup time in completed receipts.

| Evidence | Elapsed in completing invocations | Earlier saved pieces | Combined | Setups | Setup seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary final panels | 4,483.290 | 459.402 | 4,942.692 | 8 | 31.605 |
| Added comparison | 3,662.384 | 1,257.050 | 4,919.435 | 19 | 75.299 |

The [retained candidates](../../t/night_keep.py) depend on the primary acquisition. The original score receipts include head and full forward intervals of 610.944 and 599.137 seconds. The separate retention review took 0.319 seconds and the reported retained files totaled 59,460,481,365 bytes. Four primary panels carried 155 pieces. Final 03 recorded one repeated full query of 1.122 seconds inside the completing invocation. Charge the acquisition dependency once in a standalone account.

The supplement added 26 full singleton calls and 26 batches of four, or 130 query examples in the saved pieces. Query evaluation, Gram and write intervals totaled 151.180 seconds, including 13.955 and 36.403 seconds of forward computation. Candidate checks in completing invocations took 47.421 seconds. Reading, recovering and computing the dots and means took 1,501.116 and 3,174.055 seconds respectively. These subtotals are inside the combined time.

Two arithmetic passes over each candidate factor file account for 115,158,810,624 logical bytes. All 17 resumed comparisons had already saved at least one dot block among their 460 carried pieces. Each therefore completed candidate verification at least once earlier. File hashing in `read_candidates` via `Journal.piece` requires at least $(26+17)\times2{,}214{,}592{,}512=95{,}227{,}478{,}016$ additional logical factor bytes. Physical disk traffic depends on caching. Earlier verification outside saved pieces, lost work, publication, additional setup and stopped workers require separate job accounting. Whole-job times already contain the carried work.

## Scope and reproduction

This review checks the numerical Qwen2.5-0.5B MMLU diagnostic at the pinned revision. It leaves [T’s settlement criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open. These comparisons establish neither certified per-example cutoff decisions nor savings in exact evaluations. They supply no training outcome or wall-time advantage. A follow-up could test whether a subset of full probes certifies the cutoff under a change of query while charging for the original factors. I used local receipts and source only. I did not inspect raw prompts, model weights, private tapes or worker logs, or independently verify the history of execution.

From the repository root with CPython 3.11.15 and assertions enabled, run the following. Both byte comparisons should be silent.

```sh
set -e -o pipefail
a=artifacts/tc-overnight
r="$a/reviews/four-data"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
(cd "$a" && python3.11 -B t/four_report.py | cmp - reports/four.json)
```

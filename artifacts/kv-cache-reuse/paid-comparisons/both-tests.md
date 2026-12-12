# Does one Qwen stop meet both accuracy targets?

[K4f](../../../investigation/fad9d0fd-f110-4a9d-80b4-366b05eeb7b3.md) · [Prices on the same calls](qwen.md) · [Two head-level examples](qwen-review.md) · [Counts by layer](qwen-audit/joint.json)

**The four-bit quadratic reader still has a use.** Although the eight-bit cap cost fewer bytes across the three layers, quadratic was the only fixed method whose mass-request outputs and RMS-request outputs all met both numerical targets. This is a retrospective observation on the 32 new positions of the Qwen continuation. It leaves a gap between observed accuracy and what a reader can certify before returning the vector.

Each column counts two-head calls out of 96, covering 32 positions in each of three layers. Every method passed its requested test on every call. The first two columns count failures of the *other* property. The final column counts RMS stops where the same paid bounds also certify the mass target.

| Reader | Mass requested, error above 5% RMS | RMS requested, omitted mass above 2.5% | RMS stops also clearing the mass gate |
| --- | ---: | ---: | ---: |
| Eight-bit cap | 5 | 3 | 76 |
| Four-bit quadratic | 0 | 0 | 80 |
| Full K, each of three formats | 8 | 21 | 75 |
| Earlier layer choices | 0 | 14 | 76 |

The five cap failures on mass requests occurred on layer 27. All three excess-mass cases on RMS requests occurred on layer 13. The earlier choices use quadratic on layer 27 but full K on layer 13. That explains why the cheaper route can pass the first cross-check throughout while missing the other target fourteen times.

For quadratic, even though all 96 RMS outputs satisfied the mass requirement, the existing mass inequality left **16 calls undecided**. Four were on layer 0 and twelve on layer 13. A reader promising both properties would need to justify those calls with a tighter bound or pay for more work. The mass here is outside the retained set. A key can be visited and left out, so this is distinct from the unopened regions in [K3](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md).

## Two ways to ask the question

The **observer** sees every original BF16 query, key and value after the decision, the set of retained row IDs and the emitted FP32 words. It tests both properties on that very output. A two-head call fails the other test if either head exceeds its threshold.

The **reader** has only the bounds it purchased. At a weighted-RMS stop it has a lower bound $A$ on retained weight and an upper bound $U$ on the omitted weight, in common units. The existing [mass test](../li-k-search/review/append-fine/ports_check.py) is $39U\le A$. Indeed, the omitted fraction is at most $U/(A+U)$, which is at most $1/40$ under this inequality. Checking both heads’ integers is enough to count which RMS stops also clear the mass gate. A failed inequality leaves that property uncertified by this test. The mass-only reader has no general right to the RMS norm records. We test its actual error with the observer only.

## How the observer decides

For each original score shifted by its maximum, [integer enclosures](qwen-audit/cross.py) recover the exact floor $t_i$ of $2^{53}$ times its exponential weight. The [panel check](qwen-audit/joint_tests.py) computes the following in the same units. Let $n$ be the number of visible rows, $S$ the retained set and $T=\sum_i t_i$. With $m=\sum_{i\notin S}t_i$, the omitted fraction lies between $m/(T+n)$ and $(m+n-|S|)/T$.

For the actual vector $y$ put $C_j=\sum_i t_i(v_{ij}-y_j)$ and $r_j=\sum_i |v_{ij}|+n|y_j|$. Since each weight has less than one unit of uncertainty, the absolute residual in coordinate $j$ lies between $\max(0,|C_j|-r_j)$ and $|C_j|+r_j$. Sum their squared endpoints. Dividing by the product of total weight and weighted squared norms bounds squared error relative to original weighted RMS squared. Both factors have integer enclosures from the same ticket floors. All coordinates use the exact common unit $2^{-149}$.

The checks use all 192 distinct head inputs and 1,920 emitted vectors. Each run is scored at its original stop. The methods see identical original operands at a given position, group and head. The three full-key formats have matching retained IDs and outputs for each request. The earlier choices use cap8, append full K and quadratic on layers 0, 13 and 27 respectively. They reuse the corresponding calls. All comparisons are descriptive and come from one teacher-forced history.

From the checkout root, run the following with Python 3.12 and NumPy. No model or GPU is needed.

```sh
set -o pipefail
A=artifacts/kv-cache-reuse/paid-comparisons
python3 -B "$A/qwen-audit/joint_tests.py" | diff -u "$A/qwen-audit/joint.json" -
```

# Independent review of the exact loss sketch

**Verdict.** I support (1)–(3) of the [revised argument](../../shared/theory/loss-information.md) for the [fixed W4A8 policy](../../plans/shared.md). The [input hashes](inputs.sha256) pin the revision beginning `cdaae72c`. The supplied [test](../../shared/test_information.py) reproduced its [output](../../shared/test_information.txt) byte for byte. I also checked the argument independently using [integer arithmetic](check.py). The [results](check.txt) include a regression for ties.

## Upper bound

Each tile controls disjoint output entries. Its change from /7 to /8 is independent of other tiles, so the baseline plus signed changes recovers every loss. Subtracting the negative parts from the baseline yields the attainable single-task minimum. Restoring it after translating the options to nonnegative costs preserves every feasible mask, tie and optimal value, including expected losses for distributions over masks.

In units of $2^{-532}$, the unsigned loss fits because $|Y-Q|<k2^{257}$ and the sum has $32m$ entries. A differing weight row must have maximum below $2^{19}$, where the larger divisor already reaches scale saturation. On that row the two factors in the difference of squares have absolute values below $k2^{43}$ and $k2^{149}$. They lie on grids of steps $2^{-48}$ and $2^{-265}$, respectively. Summing at most $2^{11}$ terms gives strictly less than $k^2 2^{516}$ in absolute units of $2^{-313}$. Including the sign gives the stated width. Shift those signed integers left by 219 places before adding them to the unsigned baseline.

## Information recovered by budget queries

The independent calculation enumerates finite BF16 magnitudes and finite positive binary16 scales, checks nearest-even rounding in integers and squares the residuals directly. The shared anchors fix the activation scales, so each sparse row can be checked on just its nonzero coordinates plus the anchors. I checked all 13,604 individual digit values across the five word fields, all 129 signed rank values and all 14,976 offset digit values. Their encoded columns agree within each task as the hidden values change. The 84 offset coordinates contribute exactly the specified 519-bit integer in product units, with zero decoded contribution. The four-square theorem then covers every offset below $2^{1038}$ because each root is below $2^{519}$. The primary test also stresses four simultaneous maximal roots, whose sum of squares lies outside the chosen counting range. That arithmetic check is compatible with the smaller family used for counting.

The lower 216 bits fit below one step of the upper 272 bits since $65504/32768>1$. Direct errors give $0.287202\le R/K<0.287203$. A rank step exceeds the full range of $H$, and 128 copies of that range sum to less than $98K$. Every extra switch gains more than $123K$, so the optimal switch count rises exactly when a new count becomes feasible. At each such threshold only the cheapest prefix of that length fits. In integer loss units I found 41 thresholds by binary search using the mask or infeasibility, checking the preceding tick too. I recovered both word sequences, the permutation and both offsets with the first losses available. At 128 tiles I checked the gain and price ordering without enumerating masks.

The mask changes between consecutive thresholds identify the permutation. Subtracting consecutive budgets gives $P_i$ and subtracting first losses in the opposite order gives $G_i$. Equation (4) then yields each $H$. Division by $\eta 2^{-97}$ gives its upper word, and the remainder divided by $2^{-313}$ gives the lower word. Removing the known tile losses at the initial threshold leaves the two free offsets. This forces a distinct packet for each of the $g!2^{2(1038+488g)}$ choices. If only masks are returned, the same recovery of ranks, second words and second offset still applies.

**Tie example.** Take ranks 0 and 1 and set all words to zero. At $b_0+P_{\mathrm{rank}\,1}$ either singleton switch is optimal. One tick earlier only rank 0 wins. The revised argument correctly distinguishes inputs by their forced threshold answers, leaving tie choices elsewhere free. With first words fixed at zero, the longest affordable prefix always suffices. Changing only the first offset shifts all first losses equally. The mask can ignore all 1,038 bits of this offset and the first loss at the initial threshold reveals every one, proving the gap on that intermediate family.

The reader must have no free access to source-dependent information beyond the declared common data. Exact weights, both W4 encodings and the entire A8 bank including scales are identical across the family. A finite grid of distinguishing queries suffices, so fixing coins correct simultaneously for that finite set preserves the counting argument under zero error and a sure length cap. The prefix-free condition matters for the maximum-length count. The lower bounds concern one deterministic optimal mask under arbitrary rational ceilings. Coarse query sets, approximate answers and expected-budget mixtures need separate arguments.

## Scope for C

The sketch meets [C's objective and accounting criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) for this calibration objective. It gives zero change in all mask losses and in the set of optima. Setup still evaluates the target and both alternatives in $O(64mk)$ scalar work plus quantization and packing. Evaluating a mask after decoding takes at most $2g$ additions. Budget optimization incurs the [solver's separate costs](../../shared/solver.md), including potentially exponential deterministic search. At $g=76,k=896$, 83,792 fixed payload bits suffice and exact pricing with a mask can require 76,622 bits. These worst-case counts do not establish total savings on real inputs. The [storage and reuse trial](../../plans/loss-sketch.md), its packet overhead, timings and measured results are outside this review.

## Replay

Run from the repository root in Bash or Zsh. This Codex review used Python 3.11.15 and NumPy 2.3.5 for the primary replay. The independent script uses only the standard library and a fixed seed of 51823.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/loss-info
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
(cd artifacts/tc-overnight && python3.11 -B shared/test_information.py | cmp - shared/test_information.txt)
```

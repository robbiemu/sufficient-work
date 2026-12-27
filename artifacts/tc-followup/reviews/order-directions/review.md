# Centered directions after full reselection

**Both services guarantee the centered angle on 106 of 130 requests.** The other 24 each admit opposite decisions at identical full scores. This internal Codex check reproduced the outputs of [rerank.py](../../span/rerank.py) and [order_measure.py](../../span/order_measure.py) byte for byte at the [pinned revisions](inputs.sha256). The [independent checker](check.py) uses the [registered contract](../../plans/rerank.md) and the [listed masks](../../span/order-range.json). A [separate audit](../order-attainment/review.md) covers their exhaustiveness and inversion ranges.

| Service or observation | Kendall ≥ 1/2 | ≥ 12 hits | Exact set | Centered cosine ≥ 4/5 |
| --- | ---: | ---: | ---: | ---: |
| Box guarantees | 127 | 125 | 39 | 106 |
| Box with identities | 130 | 125 | 41 | 106 |
| Numerical reference | 130 | 126 | 42 | 128 |

## Positive certificates

For true candidate and query columns $G,Q$, write $c_i=4\mathbf1_A(i)-1$ for the fixed readout selection and $f_i=4\mathbf1_B(i)-1$ for a possible full top set. On every listed mask, including failures, some query dot of each centered update excludes zero throughout the box. All five query mixtures have positive squared length throughout.

Put $s=c+f$, $z=c-f$. Fit $w_i$ to the recorded dots using $H+\operatorname{diag}(H)/1024$, rounding to 52 fractional bits. Expand each $\|g_i-Qw_i\|^2$ and maximize its linear terms over the measurement intervals to bound the length by $r_i$. With $u=\sum s_iw_i$ and $v=\sum z_iw_i$, discard $\|Gs-Qu\|^2$ and bound $\|Gz-Qv\|$ by the triangle inequality. This gives

$$
\|Gs\|^2-9\|Gz\|^2 \ge
2\langle Gs,Qu\rangle-18\langle Gz,Qv\rangle
-\|Qu\|^2+9\|Qv\|^2-9\Big(\sum |z_i|r_i\Big)^2.
$$

Collect the true dot and Gram coefficients before subtracting absolute coefficients times their radii. The lower bound is strictly positive on **1,097 of 1,141** masks and **111 of 155** with identities. Expansion and AM–GM give cosine above $4/5$.

## Paired witnesses

All 44 remaining masks occur in both services. At the 24 original and 20 perturbed points, the checker verifies box membership and reselects the winners. Exact elimination gives each residual length squared $n_i-D_i^\top H^{-1}D_i\ge0$ at that point. Only residual orientations change between the two realizations.

For failure, switched residuals point along a line with sign $z_i$. Common rows contribute the saved shift times four, matching the coefficient scale. Sum coefficients within each identical class. Their weighted residual lengths and the target length close a planar polygon since twice the largest upper bound is at most the sum of the lower bounds. For success, point rows in $A\cup B$ along the line and all others against it. Outward root intervals certify strict failure and companion cosine at least 0.960968. Eleven adverse displays clip a negative numerator to zero.

On `formal_logic` Q4, rows 2 and 18 are common losers sharing one residual. Row 8 equals query row 67 and has zero residual. The adverse display is 0.432409615 and the companion bound is 0.995624. The measured cosine is 0.9112480359.

## Numerical crosscheck and limits

After the proof checks, sum all 52 [acquired groups](../../selection/qwen.py) in order, including the tied cross term. All 312 total controls agree within the normalized $10^{-9}$ threshold. Each numerical Gram lies inside its box and respects the identities. On distinct rows, subtracting integer outer products from the scaled matrix leaves a strictly diagonally dominant remainder with positive diagonal.

Rebuilding binary64 readout keys, comparing full scores by signed cross multiplication and expanding the centered moments from submatrix sums reproduces [every decision](../../span/order-measured.json). Ten full orders contain ties, resolved by lower ID. Every guarantee holds. The minimum measured cosine among direction guarantees is 0.9172894183. Only the `computer_security` mixture and `high_school_european_history` Q2 miss the measured direction target.

As an extra check, the measured mask on each of the 24 ambiguous requests matches its original-point witness. Replacing the visible entries by the numerical bank's **exact** $n,D,H$ still permits both constructions on each request separately. The service uses 330 entries plus fixed readout keys. The reference adds 2,016 candidate cross terms. Which additional measurements distinguish the two directions?

This checks numerical receipts under arbitrary PSD completion. Model realizability, ideal-gradient errors, acquisition times and the cutoff and savings criterion of [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain open.

## Replay

Run from the repository root with Python 3.11.15 and the standard library. [Independent transcript](check.txt)

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/order-directions"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/span/rerank.py" --compare "$x/span/order-range.json" | cmp - "$x/span/order-range.txt"
python3.11 -B "$x/span/order_measure.py" | cmp - "$x/span/order-measured.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

# Independent review of shared activation banks

**Verdict.** I support the 96 bank solutions and both global expected curves under the [frozen two-batch design](../../plans/fused.md). For the summed calibration loss, sharing saves 4,137,984 fixed payload bytes. It also raises the optimal first loss at **every** jointly feasible second budget, even for deterministic encodings. Neither capped search establishes a complete global deterministic curve.

I reviewed the plan at SHA-256 `dc25d967de07c8cbfdb9eadceb080823e9ecabd90ff9ce2ec3605f475f5ec6ec` and [stack](../../shared/fused/stack.json) at `dc8ffa6976749970e12b2495ad783a89987b0daaef47b4eaec1125e8ac2b9fc9`. The [checker](check.py) separately compares the 96 rows, expected answers, stack caps and 368 bounds in the [report](../../reports/fusion.json) at `a476c3d89ba2c9e20108ff0f48d260f838a46ee236760a4a178ae6dcc6006f9a`. The later deterministic point certificates and their costs are outside this review. The [input hashes](inputs.sha256) identify the exact sources and receipts.

## One transform per bank

I checked the [stacked test](../../shared/fused_rank.py) against the [rank routines](../../shared/shear_rank.py) and the [joint nearest proof](../../shared/theory/private-words.md). Stack the weight rows as $A$, with $H_i$ the second word minus the first on tile $i$, extended by zeros. Let $B$ contain both original input batches. Pick $v$ on the last 65 coordinates with $v^\top B=0$. The response of comparison $i$ along $e_jv^\top$ is $\langle Ae_j,H_iv\rangle$. The implementation sums exactly these products over the tile. All $g$ left coordinates lie outside the right support. The 24 triples have $g=18$ and the 24 pairs have $g=152$.

A nonzero pivot minor modulo 65521 lifts the chosen direction with its prescribed free coordinates to the rationals, since the inputs are dyadic. A nonzero determinant of the resulting response then certifies joint surjectivity on perturbations annihilating $B$. The products forming a residue entry sum at most 65 terms below $65521^2$. The checked inverse uses at most 152 such terms per dot product. This relies on ordinary binary64 arithmetic for the integer products and sums. Each saved block reports a nonzero determinant and a residue digest. All 48 suffix frames match every constituent record, and the logs record 4,080 weight code checks. Individual surjectivity alone would leave a gap. Repeating one consumer twice with identical weights and words forces identical decisions, which the [synthetic test](../../shared/test_fusion.py) detects.

The full-width activation minors and [counts](../../shared/theory/activation-counts.md) give one active class with multiplicities 32 and 32 on `b00_qkv`, then 64 independent active classes on each other bank. In the first case the two comparisons coincide, including priority at equality. Only `00` and `11` are possible. Elsewhere the two batch scores can be varied independently. Each admissible choice has a strict preimage. Interpolate it toward the original distinct columns. The combined map imposing those column constraints and all weight comparisons has a full minor at the original endpoint, hence also somewhere inside the strict activation region. Matching the selected weight inner products gives strict weight choices. Perturb toward an invertible completion within the column constraints to avoid the finitely many determinant zeros. The transform may depend on the entire chosen encoding and has no norm bound.

The [original private study](../private-data/review.md) used a numerical Gram certificate at position 87, the unshared `b11_o`. For this post hoc interpretation, the [later basis test](../../shared/deficiency.py) checks exact elimination of all 64 suffix columns against ten independent representatives. A direction annihilating those representatives annihilates every suffix column. The [linked receipt](../../shared/shears/deficiency.json) gives basis and 14-tile response determinants 50370 and 5928 modulo 65521, matching the [support diagnosis](../../reports/support.json) on the response. Full-width input rank remains 64. This supplies an exact alternative for the sole earlier exception.

## Local coverage and delivery

I rescaled both cost tables directly to units of $2^{-160}$, checked the 2,241 saved witnesses on 666 permitted arms and examined all 14,928 combinations left after dropping strictly dominated tile choices within each arm. Every omitted combination has a retained witness weakly better in both costs. Then I inspected 36,414 bank combinations before pruning the individual arm unions. Separate policies allow all such products. Fused policies require one common batch pair. Dominance within a fixed arm survives every extension. Pruning across arms before matching can remove the only good witness for an admissible shared choice.

For example, the separate optimum on `b00_qkv` uses `00`, `00` and `11` with equal batch losses about 68.193056. The fused point uses `00` for all three with losses about 68.193201. Both retain the same tile masks. Below the latter threshold a small budget interval admits only the separate policy.

The 48 singleton curves agree. Of the other 48, ten agree throughout, 25 have higher fused feasibility thresholds and 37 have a strict loss somewhere with both feasible. The counts overlap. Each deterministic answer is constant from its breakpoint up to the next. Each expected answer is affine between its hull vertices. Checking the union of corresponding breakpoints and the final constant tail therefore suffices.

| Shared-bank comparison | Only separate feasible | Fused higher | Equal |
| --- | ---: | ---: | ---: |
| Deterministic breakpoints | 117 | 581 | 292 |
| Expected breakpoints | 65 | 198 | 106 |
| Deterministic at each separate midpoint | 17 | 15 | 16 |
| Expected at each separate midpoint | 17 | 19 | 12 |

Both policies retain 179,521,536 weight bytes. The 64 activation columns cost $64(k+2)$ bytes for width $k$. Eliminating 72 duplicate fields of width 896 reduces activation bytes from 15,750,144 to 11,612,160. The total falls from 195,271,680 to 191,133,696 bytes. The comparator pays for one activation pair per projection even when some coincide.

For [packed delivery](../../plans/low-bits.md) I charged 50, 54, 57 or 66 bits per group of 16, final byte rounding, direct fallback, the format byte and row scales. Every saved arm witness fits its own 3.50-bit ceiling plus scales. The smallest slack is 547 bytes at position 15. Position 1 with every tile using divisor 8 needs 50,657 bytes against 50,432. Thus the sufficient check preserves every frontier value, including ties in value, without establishing that every possible encoding fits. The activation charges remain different between policies.

## Global curves and deterministic bounds

Every decoded global vertex selects one attainable point in each bank. The two 222-vertex curves start and end at the sums of the respective efficient endpoints. For each adjacent pair $(b,a),(d,c)$ in second, first order, let $u=a-c$ and $v=d-b$. I checked directly that
$$
ub+va=ud+vc=\sum_i\min_{(x,y)\in P_i}(ux+vy)
$$
over all local deterministic curves $P_i$. Both coefficients are positive. This gives a lower bound for every distribution over full encodings, with equality throughout the segment by mixing those two vertices. Such mixing constrains the second loss in expectation. Each draw separately satisfies the delivery ceilings. At the separate midpoint near 102703.370479 the expected first costs are about 102668.073081 and 102703.109224, a difference of 35.036143.

Write $H_p$ for the optimal expected first loss and $U_p$ for the first loss at the last affordable hull vertex. The deterministic optimum obeys $H_p\le D_p\le U_p$. Between consecutive union marks $b,e$ in the common feasible domain, monotonicity gives
$$
H_f(e)-U_s(b)\ \le\ D_f(t)-D_s(t)\ \le\ U_f(b)-H_s(e)
\qquad (b\le t<e).
$$
Weak inequalities include exact ties, and the next interval includes its left endpoint. Past the last mark each bound equals the difference of the two minimum first losses. I checked every cell and independently recovered the extrema using only the vertices of the policy supplying each deterministic upper bound. Together, the 367 finite cells and the tail yield the outward-rounded bounds
$$
20.964459 \ \le\ D_f(t)-D_s(t)\ \le\ 178.826084.
$$
The lower bound before rounding is attained on the tail. The upper bound need only be an enclosure. See the [exact fractions](check.txt). The argument needs only one admissible witness per vertex. Extra ties and alternative optimal encodings cannot weaken the certificate. Below the fused threshold near 102620.553495 only the separate policy can be feasible, starting near 102594.338454.

## Limits and reproduction

The [stack driver](../../shared/measure_fusion.py) reserves one run per policy. The [solver](../../shared/fusion.py) budgets $n+2nk$ list entries for a current size $n$ and next bank size $k$. Both runs complete 90 of 96 stages. I checked the logs in order and the projected stops without repeating either search.

| Policy | Charged pairs | Largest reservation | Next reservation |
| --- | ---: | ---: | ---: |
| Separate | 2,354,807 | 799,810 | 1,070,680 |
| Fused | 2,648,508 | 975,118 | 1,371,755 |

Both next steps exceed one million entries while staying under 50 million cumulative pairs. Ordinary inputs, witness data and verifier scratch are separate. The rank receipts record 17.963820 seconds including setup and 1,147,228 KiB peak. The stack reports 2.684634 seconds before publication and 151,036 KiB peak. Earlier calibration, replay and constructing actual transforms cost extra. Hashes and code inspection support the recorded links, conditional on the worker inputs and arithmetic. I did not recompute raw determinants or losses, access model data, verify host activity or independently time the worker.

This supports a restricted [finite-rate comparison](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) for fixed menus and sums of isolated squared losses. It leaves the full criterion and the [sketch question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) open. The study uses full calibration data and gives no bound on propagated model error. A follow-up could ask which smaller retained statistics suffice to preserve a positive gap after charging construction and query work.

I ran the standard-library checker under CPython 3.11.15. A separate comparison exercised 1,784 production queries at vertices, between consecutive vertices, at the registered midpoint and outside the endpoint range. It found 1,336 optimal, 444 unresolved and four infeasible replies, all consistent with the stack alone. The synthetic tests passed 200 curve and 400 cap checks. Run from the project root with assertions enabled. The last command additionally requires NumPy.

~~~sh
set -eo pipefail
a=artifacts/tc-overnight
r="$a/reviews/fusion"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
PYTHONPATH="$a/shared" python3.11 -B - "$r/check.py" <<'PY' | tail -n 1
import runpy
import sys
import fusion
runpy.run_path(sys.argv[1])["verify_queries"](fusion.query)
PY
python3.11 -B "$a/shared/test_fusion.py" | diff -u "$a/shared/test_fusion.txt" -
~~~

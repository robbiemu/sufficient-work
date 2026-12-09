# Independent review of the two native omission controls

The 2⁻¹⁸ cap plus 2,048 audits and the 1%-target ranked-row policy both issued four FP32 words at each frozen endpoint. Each word here is a 128-coordinate FP32 vector. Independent arithmetic on the original BF16 archive reproduced their output hashes and enclosed their errors in intervals at most 10⁻¹⁰ wide in units of original weighted V RMS. Both controls still obtain query-specific information by reading the complete sealed K pool. Its native raw size is 16,646,144 B cold and 16,744,448 B at seal.

| Policy under its external grant | Offset | Sealed K rows bought | K bytes | V bytes | Worst observed error in original RMS | Additional production/delivery bytes to K+V tie |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2⁻¹⁸ cap and audit | 0 | 8,027 high + 2,007 more | 2,585,344 | 188,160 | 0.575064% | 984,704 |
| 2⁻¹⁸ cap and audit | 383 | 5,234 high + 2,012 more | 1,871,360 | 111,616 | 0.592683% | 1,532,800 |
| Ranked individual rows, 1% target | 0 | 5,005 | 1,297,920 | 197,888 | 0.550322% | 2,262,272 |
| Ranked individual rows, 1% target | 383 | 1,888 | 499,712 | 151,808 | 0.618485% | 2,864,128 |

The split comparators bought 3,609,984/3,418,240 K bytes and 148,224/97,536 V bytes. The ranked rows pay an additional 128 B for the root, already deducted from their available margin. All arms use the same 128-B published norm record. The 2⁻¹⁶ audit policy exhausted one head's grid on each call. The four-head replacement buys 16,662,784/16,760,832 B of each of K and V, plus the norm. These totals grant in-call reuse of earlier raw reads. Any paid index probes or high-list delivery remain additional. The 2⁻¹⁸ uint16 high IDs alone take 16,128/10,496 aligned bytes if supplied contiguously.

## Sampling and word transfer

Fix q, K, V, a valid pivot, a candidate set, and nonnegative caps covering the exact remaining weights in a common pivot-relative scale. All precede the audit and original Li marks. Write S for the sum of the caps and D for the remaining true ordinary mass. When S>0, a fresh draw chooses row i with probability cᵢ/S. An independent uniform is accepted with probability wᵢ/cᵢ, so each independent trial succeeds with probability D/S. A row drawn twice uses two independent uniforms. A zero cap can exclude a row only if its weight is known zero. When S=0 the bound is immediate.

The recorded 2,048 trials use a uniform complement and a common power-of-two cap. Comparing a downward-rounded 32-bit uniform with an upward weight endpoint can only add successes. The one-sided binomial upper endpoint is monotone in their count. For all 16 endpoints across heads, cap policies and calls, independent exact integer CDF checks verified that the submitted dyadic is the first 2⁻²⁰-grid value with lower-tail CDF at most 1/400. Deducting a certified lower sum of the distinct audited rows preserves the upper mass statement. Reusing audited rows as retained K is consistent with the bill. Shared audit bits between heads require per-head confidence accounting.

A known lower pivot witness suffices to specify the grant. An exhaustive list of every sealed row whose unshifted weight reaches c times that witness in any head is bought together with the witness and exact tail. For c<1 every omitted weight is below that head's witness, proving that the maximum occurs among paid rows. Division by the resulting paid maximum preserves the omitted cap. On these native rows the row-0/tail witnesses already attain the exact integer-dot maxima. A proposed list supplies no evidence for exhaustiveness. If a cap is too small then PPS thinning measures the clipped mass Σ min(wᵢ,cᵢ). Statistical list or cap construction requires a valid extra failure budget, independence of the subsequent audit and independence of the original mark tape, or a new joint proof.

Condition on the independent audit transcript. On its good event, both the retained mask and the residual mass cap are fixed for the original marks. At an original threshold τ, missed HT divided by τ is a sum of deterministic heavy weights wᵢ/τ and independent light Bernoulli hits with probabilities wᵢ/τ. For a positive tilt λ its log-MGF is bounded by (e^λ−1)B/τ, where B is the ordinary mass upper. Missed count is at most HT/τ. The full-grid allocation of .0075 covers adaptive original stopping. Retained-word risk .04 plus audit risk .0025 gives total risk .05 per head for the combined issuance. Coverage is unconditional for each fixed policy and fixed original input. Conditioning on a favorable final audit, treating a fixed pseudorandom seed as an iid theorem, or selecting between policies from their realized success requires a separate argument. These figures give no confidence level of .95 for a four-head group or for an entire sequence of calls.

For retained mass d and energy Q, the gate bounds the numerator residual of the actual emitted FP32 vector x by R(d). The guarantee includes the FP32 arithmetic residual, a vector concentration term, and uncertainty in the normalizer. Its clipped energy lower bound never exceeds the deterministic upper d_hi times the square of the maximum retained value norm, including the exact tail. The tolerance √(d Q_lo) is concave in d and R(d) is convex. Checking both paid retained-mass endpoints therefore suffices. The direct transfer adds at most B(V_pool+‖x‖) and uses the lower bound √(d Q) on the full energy denominator. Alternatively, if the retained relative error is at most e, Cauchy gives a full squared relative error at most e²+(B/d)(1+e)². To see this, the omitted numerator norm is at most √(B Q_omit) and ‖x‖≤(1+e)√(Q/d). Apply Cauchy to the two energy components and simplify. Both inequalities concern the actual words versus the full original weighted target.

## A single granted root

Four whole-input upper sums in a common unshifted scale can be delivered in one line. Deduct the purchased lower weight with outward subtraction. Divide the nonnegative residual by a lower bound on the purchased pivot's weight. A resulting residual below one proves that every omitted row is lighter than the purchased pivot. This aggregate route uses positivity and requires no separate unopened-row cap. The original script takes the tighter of a live omitted sum and this root subtraction.

I disabled every live omitted-sum input to that cap, recomputed the lower side from only the actually purchased native keys, and inflated the whole upper root outward by 270 ppm cold and 112 ppm at seal. The rank grants stayed fixed. All eight heads issued at the same levels and every FP32 hash matched. The cold levels were 43, 41, 32, 41 and the seal levels were 33, 39, 33, 53. These tested inflations apply to the whole root. They differ from bounds on each unseen weight and from percentage inflation of a small residual. The published exact-root slack floors at the tightest head were about 270.173 and 112.211 ppm. The issued HT/count ceilings may increase with a looser root.

For a residual region whose true logit distribution has upper support b, mean μ and population variance σ², put d=b−μ. When d>0 the sharp exponential-moment relaxation uses atoms at a=μ−σ²/d and b with mass p=σ²/(σ²+d²) at b. The quadratic through exp at a and b, tangent at a, has interpolation remainder exp(ξ)(x−a)²(x−b)/6 ≤0 for x≤b. Its expectation is fixed by the two moments and agrees with (1−p)exp(a)+p exp(b). For d=0 the distribution is constant. The physical implementation would need outward enclosures for its moments and upper support on the correct residual set. The sweep uses actual omitted logits to compute those inputs. An independent sum of all 160 binary64 diagnostic ratios on the two ranked masks agreed within 4.5×10⁻¹⁴ relative. Mean and variance alone admit arbitrarily large exp moments, as the two-point family in the fixture verifies.

## Blind-complement boundary

Suppose all stored summaries and responses outside a probed subset are compatible with changing any k distinct unopened rows on an all-small null to a bad completion. Couple the coins until the first distinguished row. If the common null transcript issues the proposed cap and avoids all k, the same issuance is wrong on this completion. Averaging its probability over all k-sets gives

```text
E_null[1_issue C(N − number_of_distinct_probes, k) / C(N, k)] ≤ δ.
```

For k=1 and null sparse-issuance probability s, the expected number of distinct probes times the issuance indicator is at least N(s−δ). A uniform fixed-size sample has exactly this hypergeometric no-hit factor. The proof uses the compatibility condition for each fixed bad completion.

The width-128 BF16 fixture chooses q=128 e₂. All N=65,024 unopened keys are −e₂ except for a potential hidden +e₂. A tail key (17/16)e₂ sets the same maximum in both worlds, with 63 other tail keys −e₂. Only the special tail has value +e₁. Every other value is −e₁. Per-row norms, key projections on e₁ and all values coincide. The unopened ordinary mass is 0.0000047755 on the null and 0.493073467 with the hidden key. With an unsupported 2⁻¹⁸ cap the clipped mass is 0.00000859012. On the bad input, 2,048 independent uniform row draws and 32-bit audit clocks yield zero positives with probability 0.93153. The corresponding 1/400 upper is 0.000724807, below the actual omitted mass.

The same example witnesses a failure for direct word certification. Original weighted RMS is exactly one in each world, and the respective dense means are 0.99999044 e₁ and 0.33951881 e₁. Their 5% balls are disjoint. If G is a correct sparse issuance on the null, then for each possible hidden j, Pr_null(G and j unprobed)≤δ by the same coupling. Hence E_null[|probes|]≥N(Pr_null(G)−δ)≥N(s−2δ), where null sparse issuance has probability s and error probability at most δ. The lower concerns summaries that keep all these completions indistinguishable. An index revealing the sign along e₂ separates them.

## Scope and reproduction

The audit component can be sublinear under an already supplied, cheaply sampleable cap envelope. With S≤a, true D≤B−g, and 0<g<B≤a, binomial tails at (B−g/2)/S give O(a B g⁻² log(1/δ)) trials for both error probabilities of order δ when S>B. S≤B proves the target directly. Constructing and delivering the caps and selected addresses, establishing the pivot, making the retained gate pass, and charging failures remain required. The current code materializes m-length masks and full complement arrays. A supplied sorted high list admits a rank-to-complement addressing algorithm, with its own storage and lookup bill. The two matched K/V receipts time no deployed end-to-end operation. A Θ(N) fallback with nonvanishing frequency also prevents an expected o(N) total bill even if every successful call has o(N) work.

The checkout revision was `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`, supplemented by the pinned worktree helpers. The archive SHA-256 is `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. The original PPS manifest is `d57cfcbd2e4abafda1bfa72b5d97ab3fa2d9640d4382e663a5751ab14e36e12e`. The aggregate script and receipt are `7ce7cb31cc0e7123fed95c4b50ba8cc3d69967b5605d20dc52f1d244d30649b7` and `a881b53d91662cb4c2db2b245f89675ede3d1a3df176cd3b7c3f0b730b9af6f9`. Both full PPS receipts reproduced byte for byte. The independent checks use exact integer native dots and 160-bit MPFR exp enclosures. They regenerate the addressed tape, enclose each sampled/omitted original decision and bound the original normalized FP32 error with integer numerator, denominator and energy intervals.

Run from the evidence checkout with assertion-enabled Python 3.12.10, NumPy 2.5.5, one BLAS thread, and an empty output directory. Set REVIEW to this directory, PPS and AGG to the two producer packets, RAW to the authenticated NPZ, and PY to the native interpreter.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
STAGED_REVIEW="$OUT/review"
rtk proxy mkdir -p "$STAGED_REVIEW"
rtk proxy cp "$REVIEW/"*.py "$REVIEW/signed_weight.c" "$STAGED_REVIEW/"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$STAGED_REVIEW/signed_weight.c" -lmpfr -lgmp -o "$STAGED_REVIEW/weights.dylib"
rtk proxy "$PY" -B "$PPS/audit_mass.py" "$PWD" "$RAW" "$OUT/replay-0.json" --offset 0
rtk proxy "$PY" -B "$PPS/audit_mass.py" "$PWD" "$RAW" "$OUT/replay-383.json" --offset 383
rtk proxy cmp "$PPS/audit-0.json" "$OUT/replay-0.json"
rtk proxy cmp "$PPS/audit-383.json" "$OUT/replay-383.json"
rtk proxy "$PY" -B "$STAGED_REVIEW/check.py" "$PWD" "$RAW" "$PPS" "$AGG/aggregate.json" "$OUT/independent.json"
rtk proxy "$PY" -B "$STAGED_REVIEW/root_only.py" "$AGG/aggregate_screen.py" "$AGG/aggregate.json" "$PWD" "$RAW" "$OUT/root-only.json"
rtk proxy "$PY" -B "$STAGED_REVIEW/boundary.py" > "$OUT/boundary.json"
```

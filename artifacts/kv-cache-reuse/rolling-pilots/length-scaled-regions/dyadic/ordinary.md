# A separate 2.5% ordinary-mass certificate

The main reader has already frozen its FP32 outputs, address hashes and bill. At the two 64K interior seals, the largest observed fractions of a head’s weight on rows whose original keys are unopened were approximately 5.7648% and 3.8684%. Neither initial pass certifies [K3’s ordinary mass](../../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md). This is compatible with a good sampled output.

The optional [continuation](ordinary.py) consumes the same paid lines and buys more prefixes and original keys. It certifies the mass of **all rows with no original K purchase**, even when their prefix or a neighbor on the same line has been fetched. This includes, as a subset, every wholly unopened sealed region. It uses no new value lines, randomness or precomputed scores and never updates the four output vectors. A request for a renormalized output over this different retained set would require another V bill and its own numerical proof.

| PG-19 64K | Original K bill | Extra K | Cumulative K | Full K scan | Rows left without raw K | Whole regions skipped | Largest cap | Full-score observation |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [127](evidence/mass/pg19-65536-65536-127-mass.json) | 2,633,600 | 2,489,472 | 5,123,072 | 16,695,296 | 60,221 | 410 | 2.380% | 0.880% |
| [255](evidence/mass/pg19-65536-65536-255-mass.json) | 2,954,496 | 1,974,272 | 4,928,768 | 16,728,064 | 61,997 | 2 | 2.422% | 0.739% |

Percentages round up. Each original key is 256 B. Cumulative K includes the entire main K bill, all extra 128 B prefix lines and any extra native rows. The table excludes the separately recorded 128 B norm line. See the [whole histories and p95](histories.md) for the norm and random-source sensitivities. The table concerns the two specific pilot queries. The optional mass policy was developed at 127 before opening 255 for this test.

## Construction and proof

Fix the actual set of original keys already purchased by the shared four-head query. For each head \(h\), let \(A_h>0\) be the sum of lower weight endpoints over those original keys. Recompute these endpoints with the same integer dots and retained origin. Sum the binary64 endpoints exactly in units of \(2^{-1074}\). The lower endpoints are available on paid data for every head, including rows bought on another head's behalf. The score and exponent enclosures are those of [the primary proof](proof.md).

We need upper and lower totals satisfying \(39U_h\le Z_h^-\), since that implies
\[
  \frac{\sum_{i\ \mathrm{unopened}}w_{hi}}{\sum_iw_{hi}}
       \le \frac{U_h}{Z_h^-+U_h}\le \frac1{40}.
\]
No probabilistic assumption enters this step. It holds on adaptive sets because every pointwise bound holds for every address before selection.

Set \(T=2^{40}\). Compute \(p_h\) by rounding \(39T/A_h\) up to binary64. For an upper weight bound \(b_{hi}\ge w_{hi}\), round the product \(p_h b_{hi}\) upwards, then take its integer ceiling. The result is a cost in units of the head’s omission budget. Saturate every value above \(T\) to a sentinel \(T+1\). Such a sentinel cannot be accepted. A later, sharper finite bound can replace it. For every accepted finite cost \(c_{hi}\),
\[
 w_{hi}\le b_{hi}\le c_{hi} A_h/(39T).
\]
The same implication holds when taking the minimum of several costs, since an accepted minimum comes from a valid finite bound. The code uses the next larger binary64 number after multiplication, including underflow at the bottom of the format. A zero product can pay an extra tick. An unusable range routes to a full original-key purchase. No sentinel serves as an upper bound.

For \(N\) currently unopened raw keys set \(s=\lfloor(T-1)/N\rfloor\).

1. Apply the purchased regional caps. Retire addresses costing at most \(s\) in every head. A cold region meeting this condition remains untouched.
2. Buy the first string of every survivor, intersect its bound, and use the same retirement rule. Charge the union with all prefix lines already bought. Every retired address is removed exactly once. Their sum costs at most \(Ns\le T-1\) per head.
3. For the remaining addresses buy the second string and intersect again. Sort by the maximum cost over heads, breaking ties by chronological address. Omit the longest prefix whose four separate sums fit the four remaining budgets. Every cost is nonnegative. Even the sum of \(2^{20}\) sentinels is below \(2^{61}\), so signed 64-bit cumulative sums and the four binary searches are exact in the supported range. The ordering is a heuristic. Soundness only requires the four inequalities.
4. Purchase the rest at original precision. If their additional lower mass is \(B_h\), report the upward-rounded ratio with \(Z_h^-=A_h+B_h\) and \(U_h=A_h\sum_{\rm omitted}c_{hi}/(39T)\). The last computation uses rationals and tests the returned binary64 number against exact \(1/40\). A guard failure buys all remaining raw keys.

For example, with two heads, remaining budgets \((2,2)\) and stable costs \((2,0),(0,2),(0,1)\), the order is the third, first, second. The first two fit. Adding the second row would spend 3 in the second head, so that row is opened. [The fixture](check_ordinary.py) includes the four-head version, an infeasible sentinel, endpoint cases, empty pools and a full measured refinement on identical logits. The latter leaves 515 of 4,160 raw keys unopened. Spending 1,125,376 extra K bytes there shows the rule has no universal savings guarantee.

## Separation and checks

* `Run.k3` only tests the existing disjoint node bounds. `K3_completion_K_B` in the primary ledger is a counterfactual price for opening all remaining native keys after a failed initial cap. It includes sunk lines.
* `mass_walk.py` executes the selective extra reads above from the same seed, checks that output hashes and source receipts survive, and then consults the full 192-bit MPFR population. For each head the observer divides an upper sum on missing rows by that sum plus a lower sum on opened rows, using exact dyadic addition. The observer must lie below the returned certificate.
* [The independent aggregator](aggregate_mass.py) binds all rows to their original calls, checks cumulative line charges, and verifies that every reported upper endpoint is at most \(1/40\). Region zero contains a paid raw key. A whole skip requires no original key and no prefix on any row in that region. Widths are multiples of four, so a 128 B prefix line never straddles a node.
* Before the first seal the writer has zero width and zero regions. An early reporter divided zero by zero there. The corrected reporter uses the primary region count. [Regression](evidence/ordinary-checks.json) covers 1, 64, 191 and 192 visible rows. On the measured nonempty histories the two formulas are identical. All four original 64K PG-19 receipts reproduced byte for byte after the change.

There is no extra published index or changed append policy. The additional work includes per-row upper bounds, local arrays, stable sorting, exact dots and may require all remaining raw keys. It need not be sublinear. The K3 bill is never substituted for the main split comparison, and the main growth proof does not include this optional pass.

[Independent reference](review/mass/review.md) checks both interiors with integer BF16 dots and directed Decimal exponentials. An equal-weight example with 1,088 rows leaves 26 keys unopened and costs 381,568 B against 278,528 B dense. A forced late exit preserves both prefix bills. The population observer inherits the archived integer-lattice restrictions, including nonzero scales, signed-range checks and no nonzero BF16 subnormals. It is a check on the named captures. The pointwise mass inequality above applies whenever the issuing path has valid outward endpoints.

### A necessary loss on a diffuse head

If one head is uniform, the group must open \(R\ge39n/40\) original keys. In this format a successful selective pass has paid both 32 B strings for every raw sealed, non-sink address. Whole-line rounding cannot reduce that amount. With \(m\) sealed keys and \(n-m+1\) retained keys, the key bill obeys

\[
  256R+64(R-(n-m+1))\ \ge\ 248n+64(m-1).
\]

On a nonempty pool \(m\ge P\ge128\) and \(n<m+P+64\le2m+64\). Thus \(m-1>n/8\), making the lower bound strictly larger than \(256n\) even with free node records. A full recovery already buys \(256n\) B. This obstruction concerns the two-string acquisition rule and a uniform head. It does not apply to arbitrary indexes.

## Exact cost of extra keys with free discovery

How much of this extra bill is forced by the 2.5% requirement itself? Freeze the primary raw set \(B\) and all already staged lines. Give an oracle all true weights and the proof of its selection for free. Let \(P\) be the remaining addresses. For any nonnegative head weights \(\alpha\), form \(v_i=\sum_h\alpha_h w_{hi}\) using the already fixed per-head shifts. A successful additional set \(S\subseteq P\) satisfies

\[
  40\sum_{i\in B\cup S}v_i\ \ge\ 39\sum_i v_i .
\]

Grant upper endpoints to the left, lower endpoints to the right and take the largest \(k-1\) individual upper bounds in \(P\). If even this fails, every admissible selection buys at least \(k\) keys. This relaxes both the selection and access problem.

| Offset | Per-head row floors | Joint multiplier | Sharp extra rows | Extra raw K B | Paid extra K B |
| ---: | --- | --- | ---: | ---: | ---: |
| 127 | 723, 44, 0, 50 | 16, 1, 0, 0 | 724 | 185,344 | 2,489,472 |
| 255 | 187, 0, 0, 0 | 1, 0, 0, 0 | 187 | 47,872 | 1,974,272 |

To attain each floor, restrict choices to the 10,866 and 12,116 eligible addresses whose **two** prefix lines are already staged, including neighbors. Sort by \(4u_{0i}+u_{1i}\) at 127 or \(u_{0i}\) at 255, where \(u\) are upper endpoints. Break ties by increasing address. At the indicated count, the sum of opened lower endpoints is at least 39 times the unread upper sum for every head. The largest omission bounds are 2.49857% and 2.49693%. The [MPFR replay](check_optimum.py) uses exact integer comparisons, checks that neither prefix needs another line and records the [witness hashes](evidence/optimum.json). The [independent Decimal calculation](review/mass/review.md) gives the same sets. This extends the [exact-mass control](../../../../../records/ddb1f54f-727b-45f8-b067-38d6df3c8813.md) with a joint dual and a matching physical witness.

Most of the measured additional cost at these two seals is therefore above the oracle floor. A useful next test is whether a small set of nonnegative combinations can guide an adaptive reader using only the paid prefix cells, with a computable residual mass bound for all four heads. Access to all weights in this oracle calculation cannot be credited to that reader.

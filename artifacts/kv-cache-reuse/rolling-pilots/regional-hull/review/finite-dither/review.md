# Independent review of the 48-byte polynomial dither

Both PG-19 64K endpoint replays reproduce the predeclared seed's emitted FP32 words, original Li sample omissions, and paid K/V transfers. The finite-seed law supplies the required two rounding tails on fixed operands. Each native query still decodes 59,024 packed complement rows. Through the two measured queries and three appends, even an optimistic publication account costs 5,681,664 B more than split after the query savings. [Native reconstruction and all eight FP32 vectors](verified.json) · [Publication and fallback reconciliation](cost.json)

| Quantity | Cold | Final seal |
| --- | ---: | ---: |
| Stops, heads 0–3 | 57, 45, 32, 43 | 33, 41, 33, 47 |
| Original missed sample count | 624, 21, 3, 24 | 3, 20, 1, 21 |
| Certified count ceilings | 1,109, 74, 16, 67 | 16, 68, 8, 62 |
| Original missed heavy count | 5, 0, 0, 0 | 0, 0, 0, 0 |
| Heads with certified zero heavy omissions | 2 | 0 and 2 |
| Maximum independent original weighted RMS | <0.410731% | <0.574526% |
| Paid K / V, bytes | 3,038,848 / 614,144 | 3,137,280 / 117,760 |
| Split K / V, bytes | 3,609,984 / 148,224 | 3,418,240 / 97,536 |
| Joint query saving, bytes | 105,216 | 260,736 |
| Distinct V rows including exact suffix | 2,399 | 460 |
| Digits generated / used | 8,290,304 / 7,555,072 | 8,323,072 / 7,555,072 |
| Horner GF(2³²) multiplications | 91,193,344 | 91,553,792 |

Cold head 0 omitted heavy row IDs 41,201, 46,064, 47,843, 63,257 and 63,258. Its missed sample HT weight in paid-pivot units is at most 0.032088178011 against a 0.056951102191 ceiling. Independent reconstruction of the four stopped sampled words from the original BF16 keys, values and archived mark tape reproduced each head hash and both group hashes. The resulting vectors, original per-head RMS upper bounds and all missed heavy IDs are in the [independent receipt](verified.json).

## Finite randomness and the two mass bounds

For any reducible monic polynomial of degree 32 over GF(2), a proper irreducible divisor has degree at most 16. For every integer d from 1 through 16 the independent polynomial Euclidean algorithm gives gcd(X^(2^d)−X, X³²+X⁷+X³+X²+1)=1. The 32nd Frobenius iterate returns X. Over this field, evaluation on twelve distinct addresses has determinant equal to the nonzero product of their pairwise differences. Twelve independent uniform coefficient words therefore give uniform independent field values on any twelve addresses. Projection to the low sixteen bits preserves this property. The check also reconstructs the exact seed by Lagrange interpolation on twelve addresses including 0 and 2³²−1. [Field checks](finite-field.json)

For fixed coordinate residue r, integer digit u, grid size N=65,536 and step Δ, the error about the snapped point is Δ(N−1−2((r+u) mod N))/(2N). These are the midpoint conditional means of a uniform variable on [−Δ/2, Δ/2]. Odd moments vanish. Each even moment of order 2j, divided by (Δ²/12)^j, is at most 3^j/(2j+1), which is at most (2j−1)!! for j≤6. The verifier also sums all N midpoints directly with integers. For any real linear combination normalized by its proxy standard deviation, every monomial through degree 12 uses at most twelve coordinates. A term with an odd coordinate exponent vanishes, and every surviving term has a nonnegative coefficient. The corresponding Gaussian expansion bounds each even moment. The zero-proxy case is exact.

For a normalized sum W and a=2/5, the event W≤−z implies (a−W)¹²≥(a+z)¹². At z=73/20 the Gaussian shifted twelfth moment gives the exact probability upper 89139243855785230336/79766443076872509863361, or 0.001117503056 rounded up. This is below 1/800. Rational Taylor bounds put √(2 log 800) between 3.65 and 3.66. [Independent moment and radius computation](finite_field_review.py)

Write D for the true ordinary complement mass in paid-pivot units, λᵢ for its normalized true weights and σᵢ² for each logit error proxy. On the weighted lower-tail event, adding zσᵢuᵢ to each observed logit covers the weighted deficit, with uᵢ=λᵢσᵢ/‖λσ‖₂. Jensen then lower-bounds the displaced exponential sum by D. Here 0≤uᵢ≤1 and Σuᵢ²=1. The bound exp(tu)≤1+tu+(exp(t)−1−t)u² for t≥0 gives the sum term, a Cauchy–Schwarz spread term and the maximum quadratic remainder. A second fixed projection at a deterministic true maximizing omitted row gives the individual cap. A B<1 ordinary cap on the good event also verifies the paid pivot against the complete population.

The cache, calibration, phase, selected IDs, query, and paid pivot must be fixed independently of the dither coefficients. Ranking uses the original keys and fixed anchors before encoding. Condition on the dither while applying the independent original ideal Li-mark retained-word and omitted-HT/count tests. For threshold τ an omitted heavy contributes its deterministic w/τ to HT/τ and a light contributes a Bernoulli indicator of mean w/τ. Their product MGF is at most exp((B/τ)(exp(t)−1)) for t≥0. The count is bounded by HT/τ. The 161-threshold union covers a data-dependent stop. Adding 1/800 for each rounding test, 1/25 for the retained word and 3/400 for the missed sample yields a 1/20 false-issuance upper per fixed head, input and policy. The Li delivery model assumes the available adjacent words enclose the intended marks. The digest seed and archived mark generator give pointwise native replays. A reused seed with feedback-selected new queries requires a conditional or simultaneous bound.

## Native and field checks

The independent evaluator uses the four Frobenius powers of an address. Every exponent from 0 to 11 has at most three set bits, so each output digit has Boolean degree at most three in the 32 address bits. Evaluation on all address subsets of size at most three determines this Boolean polynomial. A subset transform evaluates it over the measured address cube. This implementation reproduced the digest of all 8,372,224 cold-plus-append digits. Four coefficient payloads were also checked at the first and last legal pages and four internal pages. The address limit applies to unique nonwrapping 128-coordinate row addresses in the seeded publication. [Independent evaluator](finite_field_review.py) · [Address boundaries](field-edges.json)

Reconstructing the external calibration, rank masks, persisted descriptors, and run-local packed streams checked every consumed 160-bit cold record and both phase streams on each append. Exact BF16 integer dots and directed 160-bit MPFR exponentials checked 236,096 row/head upper endpoints per call. Exact dyadic sums and high-precision exponent bounds checked the decoded mass, spread, maximum remainder and largest individual bound. A separately generated original Li tape checked the actual missed counts, heavy IDs, HT losses, fractions and purchased V union. The original weighted RMS proof uses integer outward numerator and energy bounds. Both producer receipts reproduce byte for byte with freshly compiled native arithmetic. [Verifier](verify.py) · [Native receipt](verified.json)

Each charged 128 B descriptor has a 72 B layout header and 48 B of seed. A zero seed is an admissible draw. In a 129-row native BF16 example, five query coordinates equal −1. The omitted row and a retained pivot have all-zero keys. One retained key sets a unit cell width in the five active directions. With zero low-sixteen digits at the five distinct addresses the true omitted weight is exactly 1, while the native ordinary and largest-individual caps are respectively 0.987728696728618 and 0.9877286967286143. The same five low-digit zeros occur with probability 2⁻⁸⁰ under the finite law. This example witnesses the need to average the certificate failure over the specified random draw. It tests the mass certificate alone. [BF16 fixture](seed_boundary.py) · [Boundary receipt](seed-boundary.json)

## Publication and dense completion

Cold metadata writes total 2,687,104 B. Each 128-row seal writes 6,272 B of metadata and reads the existing 512 B native rail and 128 B row-zero line. The static basis, widths and two-phase anchors total 41,088 B. Each append generates 16,384 digits and executes 180,224 field multiplications before packing the two phase streams. The direct K backing costs 256 B per native row. Both comparators buy the common 128 B norm per call. Native latency, seed generation, original ideal Li randomness and longer feedback-driven reuse require separate workload assumptions.

In the initial candidate the new descriptor persists the digest-derived seed and the query reads the stored bytes. The writer references its global replay seed on each append. For a truly sampled seed a restarted writer needs a persisted read or a resident copy. The existing row-zero line holds 64 B of anchor scores, leaving space to carry the 48 B seed on its already charged 128 B append read. Reading an earlier descriptor separately would cost one additional 128 B line per restart.

The joint query saving is 365,952 B across the two measured calls. At the final seal the fused public ledger with resident statics, shared input and reused active-tail backing yields 16,760,832 B of native K backing plus 2,707,840 B of metadata transfers. The split lifecycle on the same horizon is 13,421,056 B. Deducting both query savings leaves 5,681,664 B excess. Charging the second standalone cold pass adds 16,646,144 B and brings the excess to 22,327,808 B. The common norm work cancels and the calculation counts only the two measured queries. [Cost verifier](cost_review.py) · [Cost receipt](cost.json)

Doubling the cold ordinary caps forces dense original completion at 18,148,992/16,662,784 B K/V. Freezing the three recent seal runs forces completion at 18,256,640/16,760,832 B K/V. Each also uses the common 128 B norm. Both dense word hashes match the independently rounded full original outputs. Earlier acquired rows plus remaining rows account for exactly one direct K and V purchase per address, in addition to the already spent index lines.

## Reproduction

Use the reference Python 3.12.10 / NumPy 2.5.5 environment with assertions enabled. Set REVIEW to this directory, PACKET to the finite-seed packet, ROOT to the evidence worktree, RAW to the authenticated raw/smollm3 tree, OUT to an empty scratch directory and PYTHON to the reference interpreter. Set K_SMOLLM3_CONFIG to the authenticated config.json path. The commands below use the scalar C field path as a portable native option. On Linux use the shared-library flags appropriate to the compiler and leave the two output filenames as shown.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy mkdir "$OUT/candidate"
rtk proxy cp "$REVIEW/verify.py" "$REVIEW/finite_field_review.py" "$REVIEW/field_edges.py" "$REVIEW/seed_boundary.py" "$REVIEW/cost_review.py" "$OUT/"
HELPERS="$ROOT/artifacts/kv-cache-reuse/rolling-pilots/bound-slack/approximate/review"
rtk proxy cp "$HELPERS/dense_support.py" "$OUT/"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$HELPERS/signed_weight.c" -lmpfr -lgmp -o "$OUT/weights.dylib"
rtk proxy cp "$PACKET/dither_mass.py" "$PACKET/gf32.py" "$PACKET/field.json" "$PACKET/paid.json" "$PACKET/recent-boundary.json" "$OUT/candidate/"
rtk proxy cc -O3 -U__ARM_FEATURE_CRYPTO -dynamiclib "$PACKET/field32.c" -o "$OUT/candidate/field32.dylib"
rtk proxy "$PYTHON" -B "$OUT/finite_field_review.py" "$OUT/candidate" "$OUT/finite-field.json"
rtk proxy "$PYTHON" -B "$OUT/field_edges.py" "$OUT/candidate" "$OUT/field-edges.json"
rtk proxy "$PYTHON" -B "$OUT/verify.py" "$ROOT" "$RAW" "$OUT/candidate" "$OUT/verified.json"
rtk proxy "$PYTHON" -B "$OUT/seed_boundary.py" "$ROOT" "$OUT/candidate" "$OUT/seed-boundary.json"
rtk proxy "$PYTHON" -B "$OUT/cost_review.py" "$ROOT" "$OUT/candidate" "$OUT/cost.json"
rtk proxy "$PYTHON" -B "$OUT/candidate/dither_mass.py" "$ROOT" "$RAW" "$OUT/replayed-paid.json"
rtk proxy "$PYTHON" -B "$OUT/candidate/dither_mass.py" "$ROOT" "$RAW" "$OUT/replayed-boundary.json" --recent-runs 0
rtk proxy cmp "$OUT/replayed-paid.json" "$PACKET/paid.json"
rtk proxy cmp "$OUT/replayed-boundary.json" "$PACKET/recent-boundary.json"
~~~

Evidence worktree HEAD was 2e303809e9fbe9b1aa55c6bdba654558aacabc8d with the reviewed regional-hull helpers present. The original PG-19 layer archive SHA-256 is 539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495 and the model configuration SHA-256 is c72b1031274ff4626e434d0019e88e95a767460135db9ee492eb80652b786af1. The original split query and lifecycle receipts have hashes 5dd963eb6de7f1aa0e362df14479eb37b51e01acd143dc582732044024c4a918 and 1a92cea81083fa759df13e7c54605b0335db18d1e79a474ad7d306a1f74e10a9. The original mark archive hash is e45da1f6221e6c78824e82c610c99971ca31354e7424a846b5a8848905614ba6. [Review and receipt hashes](SHA256SUMS) · [Candidate revision pins](candidate-SHA256SUMS)

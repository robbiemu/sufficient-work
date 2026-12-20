# H1 continuation and practical follow-ups

The [original handoff](README.md) gives the scan theorem, H2 input class, K accounting, machine checks and reproduction commands. The four-hour continuation started at 23:33 UTC on 19 December. No further inference or model work was needed for these steps.

## Practical questions

* [The warm GQA engineering note](../../drafts/rekv-warm-gqa.note.md) links the [replay](k/README.md), original comparison, decision receipts and independent check. Layer 27 contributed 175.562 of 181.668 ms saved in aggregate after repeated installation and graph setup. The compact arm loses once observed priming is included. The note's Python snippet and `python3 -B artifacts/kh-sprint-2026-12-19/k/check_pairs.py` reproduced both layer sums and paired ratios. The [subsequent checks](k/check_telemetry.py) reject inconsistent telemetry. Split by order, only layer 27 had a setup-inclusive median below one in both orders.
* [H2c](../../investigation/79813252-b561-485c-bcbb-273c83140b4a.md) records a document-tail test on fresh attention data. This is an open follow-up. The frozen MLP pass and separate attention failure stand. No new mask was fitted. The [parent-use audit](h2/exposure.md) accounts for all 1,213 evaluation parents under the shared schedule and documents a post hoc p99 failure on 96 articles.

## New steps on H1

The [criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) still requires a deterministic selector for every raw table and every bank including $m=1$. A worst-case probe bound is meaningful with unrestricted computation, but only a time bound with all setup charged would establish a positive answer.

* A [positive product average](h1/single-product.md) on one partition would suffice for **all** bank sizes. The [proof](h1/product-reduction.md) uses a logarithmic cap and small steps to round a multilinear product. The input on a fourfold lift still costs only linear time to supply. The missing step is a near-linear scalar test. [Record](../../records/ba4c31fb-08d6-4a0a-901e-e4d93a4431d0.md) · [review](../../records/92a66862-8ba2-49a6-b650-17c7322c3ba2.md).
* [Column cycles](h1/identity.md) give leading constant $1/4$ on the identity path for the ramp at order $d=2^K$. It is one on [typical permutations](h1/permutations.md). The [separate score test](h1/scalar-adaptive.md) can require $\Omega(dK)$ probes even with full adaptivity. Both restricted families allow near-linear algorithms. [Record](../../records/42002f91-5953-48b1-9b9a-dda21eefa128.md) · [review](../../records/528c0719-e12b-4fec-8c19-d0a22bb86a1c.md).
* [Sparse row certificates](h1/spread.md) use small four-column sums to obstruct arbitrary real triangular witnesses on certain sign Hadamards. The joint Gram certificate and the unrestricted selector are different questions.

* [All-ones inputs](h1/flat.md) on a hidden Walsh column permutation need a typical leading cost of $dK/2$ probes. Partial bent signs attain that leading term. The [ramp proof for any known Hadamard basis](h1/all-bases.md) has leading cost $dK$. [Record](../../records/9664e572-82af-47ef-8bda-21dd90a9082a.md) · [review](../../records/bf00c1d4-9dfe-4544-a7fe-1779e0b5785b.md).
* [Explicit rank dispersers](h1/dispersers.md) give $d\,\mathrm{poly}(k+1)$ setup for **sign Hadamards** under either dephased rank at most $k+1$ or at most $ad$ changes from an unknown signed, permuted Walsh table, for fixed $a$. [TeX](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex) · [PDF](../../drafts/rank-dispersers-and-hadamard-signing-v2.pdf). The same integer list works over every field. The constants are impractical. The corrected paper charges the sample decoders separately from their construction panels. [Record](../../records/9fa0e15c-d1eb-4b81-9187-e75b64705321.md) · [review](../../records/267be07d-45c6-4506-bbff-863c1dada62d.md).
* The [half-table construction](h1/half.md) limits raw access while retaining the scan time exponent. The [quadratic score](h1/contrast.md) would suffice for general H1 if it could be estimated cheaply, and [the local count argument](h1/local_tree.md) concerns only probes. These are further investigations, with review status in the proof index.

## Position at the end of the continuation

**H is open.** The [quantization criterion](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) has positive evidence for the stated MLP class. The [flattening criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) still includes an arbitrary raw Hadamard with one input. The closest unconditional **time** bound on arbitrary entries in this work is the scan. At this checkpoint the [first edition](../../drafts/shared-signs-from-a-table-or-circuit.pdf) had a written proof, and the [Lean check](../../lean/WalshSigns/Research/README.md) covered the capped direction assuming rough signing. The [subsequent formalization](formalization.md) supplies the rough signer and the end-to-end selection proof for the [second edition](../../drafts/shared-signs-from-a-table-or-circuit-v2.pdf). The [third edition](../../drafts/shared-signs-from-a-table-or-circuit-v3.pdf) adds the numerical size of the outer schedule. See [which bounds require orthogonality](h1/scope.md).

| Working paper | Result and limit |
| --- | --- |
| [Shared signs from a table or circuit](../../drafts/shared-signs-from-a-table-or-circuit.pdf) | $\widetilde O(d^2+md)$ for a raw sign table. Given a linear circuit of size $S$ with preparation $P$, the bound becomes $P+\widetilde O(S+md)$. Exact arithmetic includes long integers. [Review](../../records/9681d6cb-c855-4d86-957a-3add561a2cdc.md) |
| [Rank dispersers](../../drafts/rank-dispersers-and-hadamard-signing-v2.pdf) | Explicit lists of maps with polynomial generation cost in the dimensions. [Review](../../records/267be07d-45c6-4506-bbff-863c1dada62d.md) |
| [Learning hidden structure](../../drafts/learning-hidden-hadamard-structure.pdf) | The target including discovery at dephased binary rank $\le k+2$, on hidden bounded-order tensor products and under the stated translation and stage promises. The [third stage](h1/three-walsh.md) is a later extension. [Review](../../records/92fced29-6390-4a12-820a-85132595379d.md) |
| [Reconstruction near Walsh](../../drafts/reconstructing-hadamards-near-walsh.pdf) | For $d=2^k$ at most $ad$ changes from a hidden signed, permuted Walsh table give $d\,\mathrm{poly}(a,k+1)$ reconstruction. The exact change has rank at most $6^{\mathrm{poly}(a)}$. The algorithm uses an approximate low-rank matrix followed by exact recovery. [Review](../../records/729f9523-dc36-41cd-b306-90d030664029.md) |
| [Rectangular trades](../../drafts/rectangular-trades-in-real-hadamard-matrices.pdf) | At a fixed base a three-cycle can escape the binary span. Even moving the base after each legal switch cannot connect all order-twenty inputs. [H1b](../../investigation/d059178c-2f64-42ed-b2c8-b2a1e282de47.md) includes the [order-four Lean theorem](../../lean/WalshSigns/Research/RectangularTrades.lean) and [audit](../../records/cec6cb30-8d9f-4b34-be52-0a31fb534399.md). |


### How the pieces fit

The [four-bit experiment](h2/README.md) measures weighted layer errors and their tails. A theorem on the largest coordinate alone does not control these errors. On H1, the scan avoids enumerating $md$ signed correlations **for each** coordinate, using low-degree terms and long exact registers. It still pays to encode the table. Learning the table's structure can remove that cost. The new list of rank-preserving maps helps locate structure without searching all subspaces. Some inputs then give a linear circuit, while others admit only a short formula for each sign. Both representations support [packed selection](h1/factor-codes.md). The latter need not return all exact transforms.

For a small example, start with the order-256 Walsh matrix and flip the rectangle with rows $0,\dots,15$ and columns $0,16,\dots,240$. Every original entry there is positive. The row set and column set are orthogonal binary spaces, so this is a legal switch. Give the [inverse step](h1/polynomial.md) just 255 of those 256 changes, omitting $(0,0)$. The inverse predicts the full half-difference within $1/254$ entrywise. Discard any dyadic product with total predicted square below $1/4$. At the missing cell that square alone exceeds $1/4$, so no ancestor is discarded. The [exact test](h1/poly_check.py) visits 2,575 products and recovers all 256 changes. It isolates the decoding step. The proof also has to find the approximation without scanning. The center matters. One diagonal flip set at a [skew Hadamard](h1/trade_rank.md) can already have full rank at distance $d$.

The [row decoder](h1/unanchored.md) takes another route. Suppose each changed row is described by a few parallel affine pieces, with small intersections between the corresponding translated frequency spaces. Orthogonality either bounds the row’s quotient or lets a sampled neighbor reveal its Fourier coefficient in reverse. The [order-64 example](h1/unanchored_check.py) has eight changes in every column. The smaller [agreeing-column argument](h1/anchored-rows.md) cannot start there. At scale eight the 56 sampled rows recover the other eight by reciprocity. This uses test-specific complements. [Proof review and independent 32-column check](../../records/8ac30293-b00c-4cc2-8cdd-3fb88a522cee.md)

One last check separates a **fixed** offending row from a completion chosen for **each** mask. The [order-256 repair](h1/panel-repair.md) leaves the disclosed rows fixed and scores 64. The [matching proof](h1/matching.md) is free to vary those rows. The original mask sums to 16, and its signs at 0 and 128 already agree with the required $+1,-1$ for target row 128. Flipping any eight other positive positions produces a balanced word with score $256-2\cdot8=240$. The matching embeds this word while preserving every matched probe. This also worked in a separate in-memory augmenting-path check at order 256, with smaller matching tests at 64 and 128. The general proof allows any imbalance compatible with the original peak test. [Result](../../records/d987fdeb-993d-4d44-90a5-f8baefd9e87d.md) · [Review](../../records/68688109-b03d-42a0-9d55-c1add92ddc9e.md)

### What remains worth testing

| Direction | Current gain and obstruction | First discriminating test |
| --- | --- | --- |
| Direct deterministic selection | A [quadratic contrast](h1/contrast.md) reduces all bank sizes to one bounded average of coshes with inverse-polylogarithmic additive accuracy. [Fixed batches](h1/hidden.md) cannot solve the whole problem. The same family yields to [adaptive decoding](h1/tree.md). | At $m=1$ try the [linear gap test](h1/score.md) with fully adaptive probes and charge the time to choose addresses. On success use a difference of two equal-rank projections. A fast test for the former alone would still leave the latter unproved. |
| Learn enough of the table | With $M$ allowed words per physical row, [local counting](h1/row-catalogues.md) gives $O(d\log^2(4dM))$ identification probes but permits exhaustive computation. $M$ can be exponential in $d$. [General cofactor counting](h1/cofactors.md) loses a factor in the radius. | Replace transmitted row choices by a message from both axes. Try to encode a ball of $rd$ differences in $O(r\,\mathrm{polylog}(d))$ bits or find a larger ball. Even a positive count needs an efficient way to select the next probe. A negative count would concern identification, which signing may avoid. |
| Obstruct an adaptive certificate | [Degree-four sum of squares](h1/degree_four.md) can require $\Omega(d^{25/24}/(\log d)^{1/6})$ probes, but need not describe an actual global table. The [panel repair](h1/panel-repair.md) meets all 256 probes for one mask. [Every mask has a bad completion](h1/matching.md) when the rows can vary and the probes form one permutation fixing zero. | Try several permutations on the same table. For each proposed offending row, test Hall’s condition on the joint row signatures. Give the verifier all observations before committing the row. Two columns chosen **after** disclosure can refute a changed Gram matrix. A general obstruction must allow every adaptive probe pattern and mask. |
| Extend a promised family | [Dephased rank $k+2$](h1/rank2.md) is covered, including tables quadratically far from every Walsh equivalent. At $k+3$, [even four coefficients at one shift](h1/frequency.md) can fail to force a period. Five suffice. All 128 supports have been classified. | Couple **different** shifts. Test whether a family of shifts with four or fewer nonzero coefficients forces an affine slice with a dense set of changes. Check the six order-64 support types before trying a general pivot. This direction alone remains restricted. |

**Subsequent decision.** The scan warranted a [full formalization](formalization.md) on its own. It achieves the time target on large banks and still reads the whole table for a single vector. The four tests above address the remaining access question from different directions. H2c remains parked.

### Scope of the literature check

The target comes from [Sao et al., Open Problem 2](https://arxiv.org/html/2609.05641v1#S10). The reconstruction argument uses [Gowers, Green, Manners and Tao, Theorem 1.2](https://arxiv.org/pdf/2311.05762v2#page=2). The known minimum trade size and the generation question appear in [Ó Catháin and Wanless](https://arxiv.org/pdf/1502.02353#page=8). Related work includes the [complex trade results of Crnković, Egan and Švob](https://link.springer.com/article/10.1007/s10801-026-01548-1) and [Orrick’s broader switching operations](https://arxiv.org/pdf/math/0507515#page=17). The limited independent search found no matching theorem on the Walsh rank bound, sharp rank eight or common-mask radius. This is insufficient to establish priority. The README reports the claims at their mathematical scope. No entry was added to Other Accomplishments.

### Presentation and verification

The [figure](../research-coverings/research-coverings.svg) retains all five H directions and previous readings. The three new regions in [the data](../research-coverings/coverings.json) use coarse editorial estimates. The table scan reaches 60 on the general pole because it covers arbitrary signs with a large bank while leaving the single-input access cost. Hidden structure reaches 48 there and 90 on Walsh. The layer and tail estimates of 80 and 75 reflect the MLP pass and the unresolved attention failures. These values express judgments about scope. They cannot measure completion rates. K retains its existing decision and gold outline. The local H `evidence_revision` is SHA-256 of the concatenation of its distinct `sources[].path` files in lexicographic path order. All files are relative to the repository root.

[Restart commands and limitations](README.md#checks-and-restart) include both interpreters, the research map and the inventory. At this stage five manuscripts compiled with cached Tectonic inputs. All pages were rendered and inspected. The [order-four Lean check](../../records/cec6cb30-8d9f-4b34-be52-0a31fb534399.md) used a separate core-only package under 4.36.0 and reported `propext` and `Quot.sound`. The later [scan build](formalization.md) includes this example.

## Coordination

The desktop thread used GPT-6.3 Astra with fixed Persistent effort. The Max coordination assignments were `h1_coord` and the earlier `research_coord`. I verified all 61 new assignments from their own thread metadata. Each used GPT-6.3 Astra, with 58 at Max and three implementation assignments at High. At most three ran concurrently. Fresh contexts reviewed substantive claims. These are same-model checks. No editorial decision or outside-author endorsement is implied.

| Assignment | Work and scope |
| --- | --- |
| `h1_coord` | Coordinated the affirmative search and proved the single-partition reduction and the linear-score bound. The two directions have different promises. |
| `adaptive_hard` | Found the identity constant and studied rank-one block families. A large count alone leaves open whether a common mask exists. |
| `entropy_global` | Developed a discrete Gaussian bound on transcript counts for inner-product tests. The proposed high-entropy tree lemma remains a hypothesis. |
| `product_review` | Checked cap and collision constants, the tensor lift, one-bit scaling and 180 extra rational examples. Clarified the row-wise affine-value promise. |
| `cycle_review` | Checked the two cycle arguments and the conditional probability. Tested 247 additional terminal products and 748 exceptional-set counts. |
| `direct_product` | Reduced signing to one bounded quadratic statistic by repeated rotations. Also derived the charged half-table reconstruction. |
| `charged_count` | Used nested sets and pairs with deadlines to turn a linear local count into a deterministic probe bound. A sparse binary family tests the limit of this argument. |
| `uniform_flat` | Found the binary construction by joint expansion and weighted repair. The coordinator extended it to all fields and shortened the bounded-rank proof. |
| `window_audit` | Checked the binary derivation and corrected the sufficient short-walk length for general fields. |
| `disperser_prior` | Compared the generation bounds with Goyal–Guruswami, Guo et al., Cohen–Doron–Goldgraber and Hoza–Lv. No priority determination. |
| `field_referee` | Verified the all-fields proof and independently enumerated 542,451 small updates and 70,515 binary systems. |
| `signing_referee` | Checked both promised applications, the finite-field corollary and the rank appendix. Identified a missing distinction between panel rows and decoding reads. |
| `prices_referee` | Checked both lower bounds and independently counted all 40,320 permutations in an augmented order-eight tree. |
| `final_fields` | Checked the revised paper and both applications. Confirmed the decoder correction, 1,696 weighted cases and tensor examples that evade both promises. |
| `beyond_rank` | Proved the two-bit residual needs a density test on a slice and found the four affine lists for a last switch. |
| `raw_selection` | Proposed a homogeneous quadratic product test, a sharper common-mask window for a list of possible rows and an obstruction for some linear statistics. No general scalar evaluator or small row list. These proposals were not used as premises. |
| `local_referee` | Checked the growing-set sampler and separate numerical barrier. Supplied the deadline example in which the decision changes. |
| `contrast_referee` | Verified the rotation and half-table proofs, including a singular-minor obstruction to a fixed triangle. |
| `rank2_referee` | Verified the density argument, distinguished the terminal example from an actual pivot, and supplied the live final pivot, the two-bit lift, the rank-three counterexample and the idea of a triple-product separation. |
| `separation_review` | Independently verified the four-row edit bound and full pivot examples. Confirmed the degree obstruction on redundant coordinates. |
| `product_implementation` (High) | Implemented finite reconstruction with hidden factors and signed permutations. Exercised the no-period branch with a rank-24 example. |
| `tensor_referee` | Checked the equation test, period quotient, assembly of the product and nonlinear Walsh grids. |
| `codes_spread_referee` | Checked the residue and spread proofs. Found the degree obstruction and verified the correction. |
| `panel_search` | Developed a single-orbit linearity test for arbitrary inner permutations after the singleton step. Checked the small cross of affine samples. |
| `groups_referee` | Verified both group proofs and supplied an order-512 case failing the initial replay cap. The revised replay retains the case and its transpose. |
| `group_regression` | Reproduced the asymmetric greedy cutoff error and checked the corrected bound and transpose. |
| `hidden_paper_review` | Audited the four promised results in the hidden-structure manuscript, including discovery. |
| `beyond_three` | Derived local entropy under a binary difference rank bound, weighted affine extraction and growing Walsh radii. |
| `rankplus_referee` | Checked the width estimate and flats. Caught the missing mean shift in the order-eight sampler. |
| `sampler_audit` | Checked the corrected sampler, the retained failing choice, absolute constants and rational comparisons. |
| `beyond_panels` | Extended hidden discovery to three independently wired stages and tested a proposed orbit on a tall tree. |
| `three_walsh_audit` | Checked the two sampling scales, odd multiplicities and orientation, including 2,259 additional orbits. |
| `arbitrary_access` | Found the joint Gram certificate obstruction and local sign distributions. |
| `gram_referee` | Confirmed asymptotic bounds and isolated a finite-example issue that needed a separate check. |
| `finite_gram_audit` | Checked the revised order-64 example and unequal strips. |
| `gram_higher` | Lifted the obstruction to degree four and laws conditioning on two signs. |
| `sos4_audit` | Verified the lift, error norms, positivity and limits of the lower bound. |
| `trade_referee` | Audited the two rectangle obstructions, the fixed span and the order-twenty argument. |
| `rectangles_final` | Checked the final paper, Lean statement and finite invariants. Confirmed the normalization needed for pure column permutations. |
| `global_signs` | Constructed one violating row surviving many panels, with genuine completions at each prefix. |
| `panel_verifier` | Checked all 65,536 ordered two-row challenges and separated candidate rows from original Walsh rows. |
| `pfr_rank` | Developed the dense rectangle, translated-grid tail and projection algorithm for a known center. |
| `pfr_decode` | Proposed recovery of dense affine graphs in a sparse frequency list by short hashes and conditional Walsh sums. That route still needs a fast way to obtain and validate the list. It is unused here. |
| `pfr_geometry_review` | Verified the covering exponent, partial-flat duality and the inverse tree, including a deliberate omitted cell. |
| `fibers_referee` | Checked the hidden-coordinate proof and its composition with the known-center argument. Supplied the order-512 example. |
| `poly_manuscript` | Wrote out the combined theorem, including the dimension-free rank corollary by singular-value truncation. |
| `poly_referee` | Verified the full manuscript, the exact rank estimate, setup, dependencies and both component replays. |
| `scan_manuscript` | Combined the capped walk, rough signer, Chinese remaindering and output enclosure in one paper. |
| `scan_paper_review` | Audited the complete proof. Coupled the transpose to the residue calculation independently on 9,942 outputs. |
| `raw_final` | Analyzed the overlap needed to hide row-dependent changes. Proved the two-point result without sparsity and supplied the sharp pair example. |
| `catalogue_final` | Checked the row sampling argument and common-column test. Strengthened the latter to bound every active quotient and reconstructed the anchored case. |
| `row_replay` (High) | Constructed the order-32 message requiring all three decoding filters. |
| `overlap_referee` | Checked the catalogue example independently and verified the two-point proof including the role of the diagonal in the sampled flats. |
| `unanchored_review` | Checked the charged row algorithms, projection and nonzero span steps, and tested the unanchored skew example. |
| `unanchored_replay` (High) | Exercised incoming edges, sparse decoding, cancellation and rejection of 127 false proposals. |
| `new_prior_review` | Compared the Walsh rank, common-mask radius and rectangle questions with the published results. No matching earlier theorem was found in this search. It does not establish priority. |
| `panel_repair` | Found a matching on the 15 bad rows and a shortest eight-swap realization. Independently reconstructed all 65,536 entries. |
| `rank_triples` | Classified simultaneous nonvanishing at one shift for every residual rank at least three. Produced the six exact support types on three bits. |
| `spectrum_referee` | Rebuilt all eight examples and checked all 168 invertible changes of basis on three bits, giving 92 admissible supports. |
| `panel_referee` | Independently checked the finite repair and the two-column test. Derived the matched-probe extension and showed sharpness of the 111 extra negatives in the example. |
| `hall_referee` | Audited the Hall extension for every stated order, including the last swap, the balancing budget and the strict violation at 64. |

# Three working papers on selection and quantization

[Sources and credit](#sources-and-credit) · [Criterion audit and proposed future work](tc-criteria.md) · [Lean inventory](../lean/Manuscripts.md) · [Edition checksums](../lean/TC-MANUSCRIPTS-SHA256SUMS) · [Research map](../investigation/README.md)

| Working paper | Question and result | Claim-to-proof guide |
| --- | --- | --- |
| [How many gradients does a selection diagnostic need?](../drafts/sharp-probe-limits-for-gradient-selection.pdf) · [TeX](../drafts/sharp-probe-limits-for-gradient-selection.tex) | [T1c2](../records/7328b7a0-341f-4db8-b2e8-e821f0497d46.md) · [Coverage extension](../records/9f9aa35a-b848-46c5-8769-7ccdaa01594c.md) · [Proof of the four caps](../records/a9af9efb-5253-47e9-9053-dc5706852cfa.md) | [ProbeLimits](../lean/ProbeLimits/README.md) |
| [What must an exact calibration service remember?](../drafts/information-cost-of-tiled-calibration.pdf) · [TeX](../drafts/information-cost-of-tiled-calibration.tex) | [C](../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [Partial answer on information cost](../records/9afbc65c-b984-40b1-8c1f-63b855b48a90.md) · [Measured cost](../records/04a0e1e0-1cea-455b-96b7-08251a0101ff.md) | [CalibrationInformation](../lean/CalibrationInformation/README.md) · [Decision rules](../artifacts/pr22-cost/lean/README.md) |
| [When two products share a quantized factor](../drafts/when-two-products-share-a-quantized-factor.pdf) · [TeX](../drafts/when-two-products-share-a-quantized-factor.tex) | [GF1](../records/8b7b8fb5-a9b5-46a6-b0b1-938dbf3b70b6.md) · [Proof of simultaneous attainment criterion](../records/e9c78104-76f1-4c8d-9702-1e87ac33faa6.md) | [SharedAxes](../lean/SharedAxes/README.md) |

T1c2 and GF1 record specific questions identified **after** the original research. The cost of calibration remains under C. The full questions in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) and [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) remain open. The [outside review queue](tc-criteria.md#resolution-queue) lists T1c2, GF1, C4 and C4a with their exact criteria and result records.

## Selection

With 64 candidates, a rule must approve every perfect set and approve each fixed failing panel with probability at most 5%. Under this promise 31 full rows suffice to certify at least 12 of the top 16. Exact membership and centered update cosine at least $4/5$ each need 62 in the worst case. The cosine requires two nonzero updates. Requiring approval on identical **orders** gives the 14-row optimum for Kendall correlation at least one half. One adjacent exchange can leave Kendall at $1007/1008$ and reverse the centered direction. Refusal after a complete sample of 14, 31 or 62 costs another 50, 33 or 2 rows respectively when probes are reused.

**Why the last two rows matter.** Requiring even 10% approval on every panel with centered cosine above 0.999 raises the direction minimum to **64**. The construction keeps all lengths equal and both orders fixed. Every panel has 15 hits and just one inversion. A single unread sign can change an excellent update to one with absolute cosine below 0.04. No panel in this family has identical sets, so the original 62-probe result remains intact.

| Claim | Derivation and replay | Internal check |
| --- | --- | --- |
| Membership and direction | [Lean proof](../lean/ProbeLimits/FullPanels.lean) · [Moving cutoff](../artifacts/tc-followup/probes/finite-keys.md) · [transcript coupling](../artifacts/tc-followup/probes/alphabet.md) · [one classifier](../artifacts/tc-followup/probes/same-function.md) · [opposite updates](../artifacts/tc-followup/probes/one-exchange.md) | [Finite levels](../artifacts/tc-followup/reviews/finite-keys/review.md) · [exchange](../artifacts/tc-followup/reviews/exchange/review.md) |
| Theorem 2, uniform coverage of excellent updates | [Lean minimum](../lean/ProbeLimits/Coverage.lean) · [Game](../lean/ProbeLimits/Coverage/Game.lean) · [The two angles](../lean/ProbeLimits/Coverage/Geometry/Angles.lean) · [Unread sign](../lean/ProbeLimits/Coverage/Flip.lean) · [Average approval](../lean/ProbeLimits/Coverage/Averaging.lean) | [Exact replay](../artifacts/pr22-review/direction/README.md) · [Internal review](#proof-revisions-reviewed) |
| Ranking | [Both certificates in Lean](../lean/ProbeLimits/Rank.lean) · [14-probe proof](../artifacts/tc-followup/probes/known-order/README.md) · [integer recursion](../artifacts/tc-followup/probes/known-order/check.py) · [13-probe converse](../artifacts/tc-followup/probes/known-lower/README.md) · [histogram enumeration](../artifacts/tc-followup/probes/known-lower/check.py) | [Upper](../artifacts/tc-followup/reviews/known-order/review.md) · [lower](../artifacts/tc-followup/reviews/known-lower/review.md) |
| Implementation and abstentions | [Expected work](../lean/ProbeLimits/Accounting.lean) · [Ticket sampler](../artifacts/tc-followup/probes/rank-policy/README.md) · [14-row coverage](../artifacts/tc-followup/probes/known-coverage/README.md) · [costs](../artifacts/tc-followup/reports/selection-cost.md) | [Sampling law](../artifacts/tc-followup/reviews/rank-policy/review.md) · [selection audit](../artifacts/tc-followup/reviews/selection-audit/review.md) |
| Separate 32-row pilot | [Lean risk bound](../lean/ProbeLimits/Pilot.lean) · [Counting proof](../artifacts/tc-overnight/t/theory/pilot_kendall.md) · [integer output](../artifacts/tc-overnight/t/theory/uniform32.txt) · [decisions](../artifacts/tc-followup/reports/measurements.md) · [timed driver](../artifacts/tc-followup/selection/fresh.py) | [Measurement check](../artifacts/tc-followup/reviews/measurements/review.md) · [fresh-panel check](../artifacts/tc-followup/reviews/fresh/review.md) |
| Saved orders and zero-norm handling | [Uniform approval counts and reverse ablation](../artifacts/pr22-review/pilot/README.md) · [Corrected path for reuse](../artifacts/pr22-review/selection/README.md) | [Integer histograms](../artifacts/pr22-review/pilot/check.py) · [Synthetic fallback tests](../artifacts/pr22-review/selection/check.py) |

The [four least caps](../lean/ProbeLimits/Limits.lean) count **distinct full candidate gradients through the decision**. The rule can depend on the public observations and all previous replies. An identity readout can recover the order without probes. The lower bound requires a rule that works across the entire readout class.

The 14-row test checks all 91 pairs across its two samples. It rarely released the archived readout orders. The measured 32-row policy can tolerate discordances. On Pythia-70M it refused all 63 failing primary readout rankings and the sole good one. On four fresh tasks paired across two sizes, the query selected a proxy before sampling. The pilot approved seven of eight rankings. All eight met the target, so this cohort cannot measure rejection of bad rankings. Resident CPU savings were 9.96% and 12.47%, including completion on refusal. The [earlier 19.04%](../artifacts/tc-overnight/reports/timing.md) uses eight Qwen audit tasks with two timing rotations. These clocks exclude loading and training updates. No rate among releases follows from the fixed-panel theorem.

The [paired audit](../artifacts/tc-followup/reviews/fresh/check.py) gives the C and T comparison a common lesson. Measure the quantity the caller will use. In selection a strong order alone need not preserve an update. In calibration a mask alone need not tell a caller its exact loss.

| Eight requests across four task panels | Readout alone | Depth chosen from the query |
| --- | ---: | ---: |
| Kendall target | 3 | 8 |
| At least twelve correct winners | 1 | 8 |
| All sixteen winners | 0 | 5 |
| Centered update target | 1 | 7 |
| Ranking approvals | 0 | 7 |

These are paired observations on the same gradients. Only the chosen-depth policy has a corresponding timing claim here. The paper now distinguishes [LESSER's](https://arxiv.org/html/2610.03702v1#S6) Spearman rankings and sampled batches from our Kendall score and exact population center.

**A correct ranking can authorize the wrong update.** The saved 70M GSM8K draw had 51 discordant pairs and failed the registered cutoff of 48. The proxy ranked well and shared 14 winners with the full method. Its raw update cosine of 0.915893 became 0.765907 after centering. On those same orders, [47.33% of all uniform 32-subsets](../artifacts/pr22-review/pilot/README.md) approve the ranking. Reusing that decision for direction would exceed the per-panel risk limit. Cutoff 51 is retrospective. The counts give no estimate of how often new tasks have this property.

## Calibration

When output supports are disjoint and the loss is additive, a baseline and signed changes for each tile recover both losses for every mask. The encoder still pays to evaluate both choices. To recover the table from priced optimal replies, the paper assumes positive second costs and strict separation of first gains by tile count. Successive first-affordable ceilings recover the paired changes, and the masks at the ends of equal-pair runs recover their labels, even with nonnested ties. The value-only reader uses an additional spread bound to infer counts and recovers the pairs up to a common permutation.

| Claim | Derivation and replay | Internal check |
| --- | --- | --- |
| Theorems 1 and 3 at $4864\times896$, 32 columns per task | [Signed table and extreme-exponent construction](../artifacts/tc-overnight/shared/theory/loss-information.md) · [BF16 payload](../lean/CalibrationInformation/Payload/Native.lean) · [separating family](../lean/CalibrationInformation/Necessary.lean) | [Information audit](../artifacts/tc-overnight/reviews/loss-info/review.md) |
| Lemma 2 and Theorem 4 on a *different*, fixed bank | [Physical domain and exact widths](../lean/CalibrationInformation/Normal.lean) · [Normal-scale bank](../artifacts/tc-followup/normal-bits/construction.md) · [construction code](../artifacts/tc-followup/normal-bits/construction.py) · [lower](../artifacts/tc-followup/reviews/price/lower.md) · [upper](../artifacts/tc-followup/reviews/price/upper.md) · [codec](../artifacts/tc-followup/codec/README.md) | [Tied masks](../artifacts/tc-followup/reviews/price-challenge/ties.md) · [counts](../artifacts/tc-followup/reviews/price-challenge/review.md) · [index](../artifacts/tc-followup/reviews/price-index/review.md) |
| Value alone | [Recovery up to permutation](../lean/CalibrationInformation/Value/SortedPairs.lean) · [Corrected interval count](../artifacts/tc-followup/interfaces/value-bit/README.md) · [integer output](../artifacts/tc-followup/reviews/value-bit-recheck/check.txt) | [Repeated high rows and the final bit](../artifacts/tc-followup/reviews/value-bit-recheck/review.md) |
| Storage and elapsed work | [Original bank](../artifacts/tc-overnight/reports/calibration.md) · [cost ledger](../artifacts/tc-followup/reports/calibration.md) · [service](../artifacts/tc-followup/serving/README.md) | [Calibration](../artifacts/tc-followup/reviews/calibration-audit/review.md) · [service](../artifacts/tc-followup/reviews/serving/review.md) |
| Trained-model comparison under C | [Decision rules and their scope](../artifacts/pr22-cost/lean/README.md) · [Arithmetic](../artifacts/pr22-cost/products.md) · [All methods and costs](../artifacts/pr22-cost/RESULTS.md) · [Reusing the old minimum](../artifacts/pr22-cost/reuse.md) · [Journal replay](../artifacts/pr22-cost/replay.py) · [Two 7B examples](../artifacts/pr22-cost/examples.py) · [Stronger 7B comparison](../artifacts/pr22-cost/wide/RESULTS.md) · [Digit check](../artifacts/pr22-cost/wide/lean/README.md) | [Independent checks](../artifacts/pr22-cost/REVIEW.md) · [Reproduction](../artifacts/pr22-cost/REPRODUCE.md) |
| When two ordered lists disagree | [Switch intervals and isolated probes](../artifacts/pr22-cost/thresholds/lean/README.md) · [Application to 824 tables](../artifacts/pr22-cost/thresholds/README.md) | [Full comparison](../artifacts/pr22-cost/thresholds/checked.txt) |
| Proposition 5, absolute budgets | [Possible winners, pruning, common order and forced replies](../artifacts/pr22-cost/rectangle/lean/README.md) · [Boundary example](../artifacts/pr22-cost/rectangle/README.md) | [Integer oracle](../artifacts/pr22-cost/rectangle/lean/verify.py) · [Observed bounds](../artifacts/pr22-cost/rectangle/checked.txt) |
| When an absolute budget fixes the price alone | [`quote_some_iff`, `quote_none_iff`, `uniform_quote_iff`, `no_constant_price`, `last_tile_varies`](../artifacts/pr22-cost/rectangle/lean/LossRectangles/Quote.lean) | [Fixed price with changing mask and the converse](../artifacts/pr22-cost/rectangle/lean/fixtures.json) · [Endpoint checks](../artifacts/pr22-cost/rectangle/lean/Challenge.lean) |
| Proposition 6, relative budgets | [Two corners and the whole menu](../artifacts/pr22-cost/menu/lean/README.md) · [Client request](../artifacts/pr22-cost/menu/plan.md) · [Matched controls](../artifacts/pr22-cost/menu/RESULTS.md) | [Mixed corners](../artifacts/pr22-cost/menu/lean/Challenge.lean) · [Position replay](../artifacts/pr22-cost/menu/replay_menu.py) |
| [One choice for every feasible ceiling](../records/e9aac4a6-6bd6-44ed-9d83-a4fb493733a1.md) · review supplement | [Written endpoint and interval proof](../artifacts/pr22-review/one-mask/README.md) · [Receipt replay](../artifacts/pr22-review/one-mask/check.py) · [Counts and timing sensitivity](../artifacts/pr22-review/one-mask/check.txt) | Independent checks of both populations, the order exception and per-projection costs. The approximate service has no timing or Lean claim. |

The universal 83,792-bit upper bound prices every mask. The 76,622-bit worst case needs only a mask and its price as output. These are different contracts. For the specified normal-scale bank, require every nonzero BF16 activation magnitude to lie in $[2^{-14},16)$. Under this additional promise the exact widths are 15,928 bits for either contract and 15,559 for value alone. The [proof](../lean/CalibrationInformation/README.md) verifies realizability, the mean site count including repeated high rows, and both packet capacities. It gives finite encoders. The executable codec and its timings have separate evidence.

A [separate written supplement](../artifacts/pr22-review/calibration/README.md) weakens the sufficient recovery condition. It also gives two 11-tile W4A8 sources with identical public data and value curves. At one ceiling every optimum switches one tile in the first source and two in the second. The [counterexample](../records/f3646430-c080-45a9-9ea0-312637f9f4b4.md) concerns a larger class than the fixed bank in Theorem 4. Lean verifies the fixed bank under its stronger hypotheses.

The trained projection study used the complementary mask convention, with a bit selecting divisor 8. All 96 banks across 168 projections passed a **retrospective** space check. A separate repair comparison on a wider menu saved 8.25% in one stage. The optimized direct baseline can use the same repair.

The [new study](../records/04a0e1e0-1cea-455b-96b7-08251a0101ff.md) gave both the direct methods and the screens the same arithmetic for the original fixed activation rule. There are two populations for each of three checkpoints. A check using dimensions alone predicts a storage saving on 256 of 256 banks. At 64 requests a common error allowance per task cut the cost of selecting masks by about 3.0%, 0.5% and 4.4% against eager direct on Qwen2.5-0.5B, Pythia-160M and Qwen2.5-7B. Computing exact prices erased the advantage on the two smaller models. On 7B the mean saving with exact first losses was 16.30 seconds through delivery initially and 2.77 seconds with [stronger controls](../artifacts/pr22-cost/wide/README.md). Orders and process history also changed. No single method beat all eligible alternatives on all three original refreshes. In the later [65-position comparison](../artifacts/pr22-cost/menu/README.md) with no prices and no previous tolerance, the interval method certified 374 of 376 menus from bounds and used exact second losses on two. Against the fastest direct mean it saved 3.08%, 1.01% and 4.78% including disposal. It beat every certified rival on 7B. Simpler screens were slightly faster on both smaller models. We chose this test after seeing the original data. The [remaining work under C](tc-criteria.md#total-calibration-cost-under-c) is to predict savings on new workloads with the requested outputs and reuse rights. The original criterion accepts exact weight choices without prices.

## Shared-factor geometry

To reach its individual floor, each product needs output axes that are left singular vectors. One basis serves both exactly when the two output Grams commute. Theorem 1 gives the joint design at the supplied inner width, including rank-deficient inputs. The joint sender has free real transformations, in-range adjacent ternary rounding, a common weight draw and product as well as scalar means **within each design**. The payload is $2k(m+n_1+n_2)$ bits. A choice among preinstalled designs requires separate addressing.

| Claim | Derivation and replay | Internal check |
| --- | --- | --- |
| Theorem 1 and budgets for commuting Grams | [Original proof](../artifacts/tc-overnight/shared/theory/nuclear-axes.md) · [attainment](../lean/SharedAxes/Attainment.lean) · [example](../lean/SharedAxes/Replay.lean) | [Axis audit](../artifacts/tc-overnight/reviews/axes/review.md) |
| Theorem 4, a lower bound with sharp constants | [Sharpness](../lean/SharedAxes/Gap.lean) · [price at a budget](../lean/SharedAxes/Gap/Price.lean) · [Commutator bound](../artifacts/tc-followup/axes/stability.md) | [Stability](../artifacts/tc-followup/reviews/stability/review.md) |
| Theorem 5, equality with the second task at its floor | [Equality](../lean/SharedAxes/Endpoint/Equality.lean) · [uniform gap](../lean/SharedAxes/Endpoint.lean) · [Private Gram test](../artifacts/tc-followup/reviews/all-ranks/spectral-endpoint.md) | [Endpoint review](../artifacts/tc-followup/reviews/rank-endpoint/review.md) |
| Theorem 6, every budget in a common plane | [Frontiers in Lean](../lean/SharedAxes/Plane.lean) · [Plane argument](../artifacts/tc-overnight/shared/theory/nuclear-axes.md) · [compression](../artifacts/tc-followup/axes/compression.md) · [earlier tradeoff](../artifacts/tc-followup/papers/shared.md#5-when-the-price-can-be-read-from-angles) | [Compression](../artifacts/tc-followup/reviews/compression/review.md) · [manuscript](../artifacts/tc-followup/reviews/shared-manuscript/review.md) |
| Higher rank, written extension | [Later weighted frontier](../artifacts/tc-followup/axes/weighted-global/README.md#conditional-randomized-frontier) · [Minimum fixed design table](../records/7d8e9530-9a2a-4d6c-ad8b-2efd14b36ea2.md) | [Support and construction](../artifacts/tc-followup/reviews/weighted-global/review.md) · [Exact example](../artifacts/pr22-review/designs/README.md) |
| Boundaries of the result | [Averaged means](../artifacts/tc-followup/axes/averaged.md) · [dependence](../artifacts/tc-followup/papers/dependence.md) · [paid axes](../artifacts/tc-followup/axes/paid.md) | [Means](../artifacts/tc-followup/reviews/average-floor/review.md) · [dependence](../artifacts/tc-followup/reviews/dependence-article/review.md) |

[Lean](../lean/SharedAxes/README.md) covers Theorems 1 and 4–6, the intervening lemmas, the scalar fields and the opening example. In a joint plane a deterministic design may change with the budget. Conditional mixing gives the segment between the two endpoint designs. For two unit lines at 45 degrees, the best common error falls from $\cos(\pi/8)+\sin(\pi/8)-1$ to $(\sqrt{2}-1)/2$ for one additional mode bit. The models in the discussion have their own evidence. In particular, requiring the product mean only after mixing can invalidate the commutation test.

The [later support result](../artifacts/tc-followup/axes/weighted-global/README.md#conditional-randomized-frontier) handles common reducing planes with one active line per task on each plane and a commuting remainder. For one fixed source, varying the mixing probabilities under per-design means gives the entire conditional mixed frontier. The minimum installed table has one entry plus one per distinct active amplitude ratio. The deterministic frontier between contacts in higher rank, general noncommuting spectra and hardware savings remain open.

## Sources and credit

The original [T](../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) and [C](../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) records credit [robbiemu](https://github.com/robbiemu) with selecting those directions. The [GaugeFloors record](../records/8d2dccc7-231e-44d5-8065-3aa7d1186a84.md) credits robbiemu with the scope and starting examples. Zhang, Wong, Goel and Xue pose the diagnostic problem in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). Sao et al. ask about the finite-rate invariant in [Open Problem 4](https://arxiv.org/html/2609.05641v1#S10).

### Where the AIRR papers enter

At robbiemu’s suggestion, the [reading plan](../artifacts/tc-followup/plans/extension.md) brought three papers by **Lluis Eriksson** into the project. One supplies a theorem used in the seven-bit example. Two prompted specific questions. The four worst-case probe counts, calibration storage bounds and commuting-Gram criterion have separate proofs.

**Direct use in the seven-bit decoder.** In [*The unique optimal covering of the sphere by 32 equal caps*](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/ARR-2026-18YK5FEZFS9CXAM0-v1.pdf), Theorem 1 gives the optimal height $c$ and characterizes all equality cases. The [local calculation](../artifacts/tc-followup/cover/thirty-two.md) uses the same weighted-angle argument as Eriksson’s §§2–7, down to the weight. Its opening note records the earlier stage of the reading. Use the later [source comparison](../artifacts/tc-followup/reviews/cap-prior/review.md) for attribution. We credit Eriksson for the optimum, the equality result and that proof method. The configuration itself is classical. Eriksson’s §2 traces the 12 icosahedron vertices and 20 normalized face centers to Tarnai and Wenninger (1990, Fig. 5 and Table 2) and the [Hardin–Sloane–Smith tables](https://neilsloane.com/coverings/index.html).

The [application](../artifacts/tc-followup/cover/decoder.md) sends one of 128 joint labels for arbitrary unit targets in orthogonal two- and three-dimensional spaces. A cap of height $c$ gives squared sphere loss $1-c^2=0.148805190622614\ldots$ with a reconstruction of length $c$. Pair the 32 directions with four circle words. Averaging over the circle and a [separate 58-face calculation](../artifacts/tc-followup/cover/angles.py) excluding 31 sites give optimal worst-case squared circle loss $1/2$ through sphere budget $0.1535$. The first budget is sharp. The last is a certified limit of the calculation. When one label is reserved at the first budget, Eriksson’s equality case forces each optimal window of 32 sites to have zero sum. This rules out equality in the averaging bound for 127 labels. [Cover check](../artifacts/tc-followup/reviews/cover/review.md) · [Window check](../artifacts/tc-followup/reviews/slots/review.md)

**Prompt for a rounding test.** Eriksson’s [*Exponential volume separation of local and quantum correlation matrices*](https://airr.science/papers/ARR-2026-2FE1G6SMGE8G9A1J/ARR-2026-2FE1G6SMGE8G9A1J-v1.pdf) suggested comparing sign correlations with unit-vector Grams. Section 1 credits the vector formulation to Tsirelson. Our [signed-cycle example](../artifacts/tc-followup/coupling/relaxation.md) applies the classical chained obstruction to two product budgets with [specified scalar marginals](../artifacts/tc-followup/coupling/README.md). See [Wehner’s chained CHSH bound](https://arxiv.org/abs/quant-ph/0510076) and the [cycle and cactus check](../artifacts/tc-followup/reviews/gram-relaxation/review.md). No conclusion about volumes after projection to two losses is used or claimed.

**Prompt for a direction test.** Eriksson’s [*The sharp Rosenthal constant between four and five*](https://airr.science/papers/ARR-2026-0HQ2R1SJVK82Q9XV/ARR-2026-0HQ2R1SJVK82Q9XV-v1.pdf) prompted the [simplex example](../artifacts/tc-followup/probes/sharp.md) and a fourth-moment question about [unseen directions](../artifacts/tc-followup/probes/orientation.md). Products sharing one residual can be dependent. The [corrected calculation](../artifacts/tc-followup/probes/tail-correction.md) counts those terms directly, conditional on the information used to select the sets. The independent-summand theorem does not transfer directly. [First check](../artifacts/tc-followup/reviews/orientation-tail/review.md) · [Correction check](../artifacts/tc-followup/reviews/tail-objections/review.md)

The links above identify the v1 texts consulted for attribution. The identifiers below allow comparison with the original PDFs. The review copy links to the AIRR originals and includes the project notes.

| AIRR record and date | SHA-256 of the v1 PDF |
| --- | --- |
| [ARR-2026-18YK5FEZFS9CXAM0](https://airr.science/papers/ARR-2026-18YK5FEZFS9CXAM0/) · 24 Dec 2026 | `cf7af9d80ebe39a8ce4051ac0e4bfa2840b1cf593f4e1eb5890c65d79486d135` |
| [ARR-2026-2FE1G6SMGE8G9A1J](https://airr.science/papers/ARR-2026-2FE1G6SMGE8G9A1J/) · 24 Dec 2026 | `b03f2c7dce9eda5445333767d7f8d2254a05af3ab64882d5eaa03da811bdd704` |
| [ARR-2026-0HQ2R1SJVK82Q9XV](https://airr.science/papers/ARR-2026-0HQ2R1SJVK82Q9XV/) · 25 Dec 2026 | `adfd31959dd88046f1f330fd8955a04181ebb46b9f4e47419e3e6617adca2aa5` |

### Ideas from the PR discussion and earlier work

The [first PR 22 review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428) was posted by robbiemu and attributed there to ChatGPT 6.3 Pro. The [response](../artifacts/tc-followup/reports/review-response.md) compares each proposal with what the project checked. These credits describe the origin of ideas. They carry no approval of these editions.

The [second PR 22 review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490), posted by robbiemu on 26 December, describes itself as AI-assisted and does not identify the model. It supplied the 64-probe construction and proof, the per-panel sample counts, the gain-deviation test, the two W4A8 sources and the design-table argument. It also prompted the reverse ablation discussion and identified the zero-norm failure. Our [independent replays](../artifacts/pr22-review/README.md) use the posted text. We did not have the companion ZIP.

The [readership review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8124246534), posted by robbiemu on 27 December, pointed out the paired readout comparison, the contrast with LESSER's aligned updates, the numerical two-angle example and the difference between retained space and total cost. It recommended discussing [Optimal Brain Compression](https://arxiv.org/abs/2208.11580) and [GPTQ](https://arxiv.org/abs/2210.17323), putting all three papers in the README and making the PDFs usable on their own. The research and presentation changes use the posted text. The accompanying document and image were unavailable. The project owner requested the additional cost comparison, larger checkpoint and revised memory allowance.

The [final review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8135116112), posted by robbiemu on 27 December, supplied the one-mask criterion, interval formula, coverage table, grid comparisons and a cost comparison that lets each projection pick a different rival. Our [replay and boundary cases](../artifacts/pr22-review/one-mask/README.md) use the post and saved receipts. The companion ZIP was unavailable. The extra check of the earlier 7B layer 6 menu arose during the independent replay.

* **Selection.** The first review prompted the [new checkpoint and multi-token losses](../artifacts/tc-followup/plans/heldout.md) after all [52 original Qwen readout rankings](../artifacts/tc-overnight/reports/selection.md) met the Kendall target. It also proposed the [four-query span test](../artifacts/tc-followup/span/README.md). The [fresh tasks](../artifacts/tc-followup/plans/fresh.md) used a separate policy. The [32-row pilot proof](../artifacts/tc-overnight/t/theory/pilot_kendall.md) uses the standard graph shift described in [Yufei Zhao’s Remark 5.1.6](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec17-18.pdf#page=7).
* **Calibration.** The first review proposed [blockwise activation clipping](../artifacts/tc-followup/plans/clipping.md), five packets retaining weight–activation interactions, and sparse repair of the **quantized** products. That repair declined all 308 comparison calls. The later [guarded repair of the original BF16 product](../artifacts/tc-followup/plans/repair.md) is a separate project comparison. The fixed-menu lower bound uses Lagrange’s four-square theorem, also formalized by [Roelof Oosterhuis](https://isa-afp.org/browser_info/current/AFP/SumSquares/outline.pdf). The [capture plan](../artifacts/tc-overnight/plans/shared.md) identifies the public model and inputs.
* **Shared factors.** [Glashoff and Bronstein](https://arxiv.org/abs/1305.2135) relate commutators to approximate joint diagonalization. The [stability note](../artifacts/tc-followup/axes/stability.md) also credits [Filonov and Kachkovskiy](https://arxiv.org/abs/1008.4002) for spectral partitioning. The first review’s [vector-book argument](../artifacts/tc-followup/reviews/vector/review.md) and [one-bit extension across columns](../artifacts/tc-followup/reviews/bit/review.md) concern different models from GF1.

## Edition history

1. **Original questions and proofs.** The [gradient-selection paper](../drafts/certifying-gradient-selection.tex) treats supplied Gram information. The [fixed-grid paper](../drafts/fixed-grid-contraction-quantization.tex) joins the scalar and matrix arguments. The [GaugeFloors draft](../drafts/gauge-floors.tex) describes the broader investigation. Those editions and their Lean targets are preserved. Cite the [C4 supplement](../records/07691b9e-45c7-4d84-a774-78454dcf3d62.md) for arbitrary nonempty finite scalar books.
2. **Draft PR 22.** The [23–24 December archive](../artifacts/tc-overnight/README.md) and results on the [prepared cutoff](../records/61acb62a-c45b-49d2-89b0-60123d6ac48a.md), [loss sketch](../records/631be862-18a4-407e-aa31-545b3c886c56.md) and [moment obstruction](../records/1a48d32c-1c2b-4bf6-a09b-3b5f8c299911.md) retain their own scope and attribution. The [cutoff correction](../records/0dfc1a71-53e4-4366-9a95-97ffe1251bf3.md) identifies the endpoint rounding convention behind the reported masks.
3. **25–26 December research archive.** The [selection note](../artifacts/tc-followup/papers/selection.md), [calibration report](../artifacts/tc-followup/reports/calibration.md) and [geometry note](../artifacts/tc-followup/papers/shared.md) accompany base [8e0069e](https://github.com/robbiemu/sufficient-work/tree/8e0069e1566e73d77940a5c363b619a09b0ceaa7). The [response to the PR comment](../artifacts/tc-followup/reports/review-response.md) records the proposals attributed there to ChatGPT 6.3 Pro and distinguishes them from the checks. The archived recommendations describe that stage of the work.
4. **First TeX editions, 26 December.** These papers organize the saved results around three criteria. The selection edition adds the labelled-panel argument used in Lean and distinguishes the different sampling laws. The calibration edition reconciles mask orientation, repeat rows, ties and finite budgets. The geometry edition leads with equality and distinguishes deterministic designs from mixing. The first review copy's manifest has SHA-256 `f6a7fcf28be48fa690f40b666480062cad33c32d9ccbfd0482ea6c2c6f2bb6e9`.
5. **Attribution check, 26 December.** Compared the three AIRR v1 texts with the archived plans and source audit. Fresh internal readers checked the covering theorem, the sign and fourth-moment leads, and the role of the PR proposals. This editorial pass added point-of-use citations, bibliography entries and the [source guide](#sources-and-credit). It preserves the archived notes and the proof statements. The credited copy's manifest has SHA-256 `7e683cff288a70ce13147522ef6ac7ee9ce00aef67c2b95f874be470622fa2cc`.
6. **Formal proof revision, 26 December (Eastern).** The preceding copies audited 659, 371 and 178 declarations respectively. The earlier `Rank.known_order_cap` took `LowerCensus` and `UpperCertificate` as hypotheses. Its successful compilation established the implication. The current [ranking argument](../lean/ProbeLimits/Rank.lean) supplies the [lower census](../lean/ProbeLimits/Rank/LowerProof.lean) and [upper certificate](../lean/ProbeLimits/Rank/Bound/Assembly.lean). The [main theorem](../lean/ProbeLimits/Limits.lean) proves all four least caps, including the gradient examples and adaptive rules. Calibration now starts at the quantizer and proves the two physical constructions, counts and encoders. The shared-factor package now covers the gap, endpoint and plane results as well as the equality theorem. The separate 32-row pilot now has a checked risk bound for a single uniform sample. The [current manifest](../lean/TC-MANUSCRIPTS-SHA256SUMS) identifies the papers, proof inputs, PDFs, guides and archive indexes. PDF rebuilds may differ in metadata. See the [record rules](../CONTRIBUTING.md#research-records).
7. **Second review, 26 December (Eastern).** [The reviewed head](https://github.com/robbiemu/sufficient-work/tree/3b75e7eddf18744b05c7fc6ce57867da94e1b33e) preserves the earlier [375-file manifest](https://github.com/robbiemu/sufficient-work/blob/3b75e7eddf18744b05c7fc6ce57867da94e1b33e/lean/TC-MANUSCRIPTS-SHA256SUMS) with SHA-256 `33e695466165d5e98d2a4c017b608aa48b381587c059567d15765b4da7914254` and [record pins](https://github.com/robbiemu/sufficient-work/tree/3b75e7eddf18744b05c7fc6ce57867da94e1b33e/records). This edition adds a second theorem and the fixed-order counts and reverse ablation to selection. It corrects the extra two digits in the calibration guide's report checksum. The calibration and geometry manuscripts and proofs are unchanged. The three draft manuscript records track the new edition's checksums. The three related findings have their own result IDs. No settlement criterion or catalog decision changed.
8. **Readership and calibration cost, 27 December (Eastern).** The [reviewed head](https://github.com/robbiemu/sufficient-work/tree/ce98b2a4efdf2a6db8337a831e96e82cb2c74908) preserves the [404-file manifest](https://github.com/robbiemu/sufficient-work/blob/ce98b2a4efdf2a6db8337a831e96e82cb2c74908/lean/TC-MANUSCRIPTS-SHA256SUMS) with SHA-256 `97d1d20fc16a5131aca5ba72eaac962ba006c8d47c09e38188b2ef15adbb862f` and the [record pins](https://github.com/robbiemu/sufficient-work/tree/ce98b2a4efdf2a6db8337a831e96e82cb2c74908/records). All three reading copies now identify the project and preparer. Their supporting-file links point to fixed revisions. The earlier theorem statements are unchanged. The calibration paper adds a signed tie example and two propositions about what can be decided from loss intervals at absolute and relative budgets. The [new study](../artifacts/pr22-cost/README.md) has its own control code, numerical evidence and [five separate Lean checks](#five-separate-calibration-checks).
9. **Final review, 27 December (Eastern).** [Revision 7bdf1953](https://github.com/robbiemu/sufficient-work/tree/7bdf19530c071c9074bd2321a31052c8b73d57b8) preserves the [405-file manifest](https://github.com/robbiemu/sufficient-work/blob/7bdf19530c071c9074bd2321a31052c8b73d57b8/lean/TC-MANUSCRIPTS-SHA256SUMS) with SHA-256 `bc2476fadb3d53bd8c30cb36bf688014e5b09952913df4a2364ec3a4773f550d` and the [earlier record pins](https://github.com/robbiemu/sufficient-work/tree/7bdf19530c071c9074bd2321a31052c8b73d57b8/records). The shared-factor bibliography now sends readers to the [18-page calibration edition](https://github.com/robbiemu/sufficient-work/blob/7bdf19530c071c9074bd2321a31052c8b73d57b8/drafts/information-cost-of-tiled-calibration.pdf). The [review supplement](../artifacts/pr22-review/one-mask/README.md) is separate from the papers and frozen study.

OpenAI Codex used GPT-6.3 Astra for manuscript preparation and integration and GPT-6.2 Astra for formalization and fresh-context review. GPT-6.2 Sol checked the fallback logic and compared the recorded driver and sample fingerprints. The previous editions and the sources of the research ideas retain their own attribution. Each current record distinguishes the checked statements from empirical evidence.

## Local review

The following three TeX identifiers describe the **earlier** source reviews before the formal proof revision. The table preserves the editorial history. The verdicts for the current proofs follow it.

| Paper | Earlier TeX SHA-256 | Changes before the credited reading copy |
| --- | --- | --- |
| Selection | `fa8cdd97cfbdd1495b06a8e5f2927fda81e4743930ee284cd4648f22c9b3d927` | Moved the verification section to Appendix B and added direct replay links and outcomes. Credited the graph shift, transfer suggestion and separate moment question. |
| Calibration | `a30fc121637e55f652023fd8d7c5349022f3ca9680b96b2b0b8e0f4341fcff15` | Clarified what successive differences identify, which fields determine deployed values and which finite-query argument Lean checks. Credited the review proposals and the four-square reference. |
| Shared factor | `530ec43c56fd5daaec9367d0e45a239f2499a98e1af45baf1c4790554cea70be` | Added commutator background and traced the signed-cycle and seven-bit examples to their sources in the discussion. |

### Proof revisions reviewed

Each fresh-context internal reviewer used GPT-6.2 Astra at maximum reasoning effort. The inputs below pin the exact paper, adjacent PDF, proof package, audit, guide, replay and toolchain configuration for the final checks. The [full manifest](../lean/TC-MANUSCRIPTS-SHA256SUMS) also pins imported project sources, the archive indexes and the current edition notes. The revision numbers refer to the inputs within this edition. Selection and calibration passed their mathematical reviews at revision 3. Revision 4 removes trailing blank lines in one and 33 Lean sources respectively. That cleanup left the manuscripts and Lean proofs unchanged. Selection revision 5 adds the 32-row proof, its independent replay and the corresponding manuscript passages. Revision 6 keeps the four private checkpoint tables in [the proof](../lean/ProbeLimits/Pilot/Computed.lean) and omits them from generated executable code. Lean verifies every checkpoint by kernel reduction. The executable computes the target entry afresh. Selection revision 7 includes the uniform direction coverage theorem. Calibration revision 5 changes only the guide. The shared-factor input list stayed at revision 1 for that review. The readership and sign checks brought the three manuscripts to revisions 9, 6 and 2. The companion citation alone advances the shared-factor copy to revision 3. Historical lists for revisions 7, 5 and 1 are reproducible from the [preceding manifest](https://github.com/robbiemu/sufficient-work/blob/ce98b2a4efdf2a6db8337a831e96e82cb2c74908/lean/TC-MANUSCRIPTS-SHA256SUMS) with the same commands below. The cost study is checked separately through its [own manifest](../artifacts/pr22-cost/SHA256SUMS).

| Previous input list at [ce98b2a4](https://github.com/robbiemu/sufficient-work/tree/ce98b2a4efdf2a6db8337a831e96e82cb2c74908) | Revision | Files | SHA-256 of the review input list |
| --- | ---: | ---: | --- |
| Selection | 7 | 132 | `18c60ec0389c748e3250559ca089ade93c744b2b4ea8f5dace75f82a05f13f2a` |
| Calibration | 5 | 157 | `1d9d10ad71e41574d6984113598fa36be4166b64ab433d933856c60772c5bd25` |
| Shared factor | 1 | 76 | `dfe522a8329152806b1fd61b6568a90a353560e77d1d81578235e279bd65afe4` |

| Current paper | Revision | Files | SHA-256 of the review input list |
| --- | ---: | ---: | --- |
| Selection | 8 | 132 | `bcda2a739ef0ac0258ba7cad46f9a72a8cd9ac77ee3dbcb9acc21e82be3a7913` |
| Selection | 9 | 132 | `70c9e077633d705d3a37179443d33efa3e41a1a4c2920ea29a19ebd157096f0d` |
| Calibration | 6 | 157 | `978d3cf2dc5d3714e16f191f2ceabc3e7a9aa3406747454bbf7cea2d4b784a9e` |
| Shared factor | 2 | 76 | `045273a6945568ecb199f74deb0ec45ff2b51e80c0e7c3bb4990d4a2faa19259` |
| Shared factor | 3 | 76 | `cb92ae9e5a0aa483422f4670d594ecaaccac58e5a6aeb6d14e47863fc09fc5ee` |

| Paper | Accuracy | Correctness | Elegance |
| --- | --- | --- | --- |
| Selection | Pass. The rule sees the actual projections and gradient replies. The perfect-order and perfect-set promises differ. | Pass. Both numerical certificates, the adaptive lower bounds, logistic derivatives and fixed-size accounting are checked. | Pass. A finite law of approval patterns suffices for the split argument. Ranking integrates approval indicators directly. |
| Calibration | Pass. The two banks, three services, activation promise and charged fields agree with the paper. | Pass. Recovery on the priced branch needs separation only in first gains. Physical inputs, the site average, both upper capacities and zero-error reductions are checked. | Pass. The shared reader uses one table. Sorting handles repeated pairs, and the representation lemmas connect the count to the BF16 inputs. |
| Shared factor | Pass. One sender and one rounded weight serve both supplied factorizations. Each mode preserves both means. | Pass. All six numbered statements, including the full spectrum in the gap bound, the uniform endpoint gap and plane attainment, agree with Lean. | Pass. One selector construction supplies attainment. One frontier argument handles the deterministic curve and mixed segment. |

**Challenges and rechecks.** For selection, the first review found that measurable approval need not make an adaptive probe split measurable. A second review identified the analogous issue for expected work. The [two-seed examples](../lean/ProbeLimits/Boundary.lean) and [accounting regression](../lean/ProbeLimits/Accounting.lean) preserve both failures. The revised proof reduces splits to finite approval patterns and states the measurability needed for the general work identity. Independent rechecks confirmed it for the four targets under their stated sampling rules. The exact membership and direction rules use the same sampling law. The saved [pilot replay](../artifacts/tc-followup/reviews/fresh/review.md) agreed on 2,560 timed keys. That study tested the 32-row policy. Its [separate guarantee](../lean/ProbeLimits/README.md#the-separate-uniform-pilot) assumes a proxy chosen before the sample and stable order restrictions.

A fresh reviewer of selection revision 5 confirmed all four caps and the additional pilot guarantee. The reviewer rebuilt the 16 pilot modules, compared the exact risk with the archived calculation and checked the [five-vertex example](../artifacts/tc-overnight/t/theory/pilot_kendall.py) on all 1,024 simple graphs. The proof charges 13 units of the hinge at 48 sampled inversions. It bounds approval on each fixed failing order by $1185067062696872321/23824113832253676942$, about 4.9742%. It does not justify selecting a proxy on the same draw.

An independent check of revision 6 verified all 122 inputs, found a single file changed since revision 5 and confirmed all three verdicts. The reviewer rebuilt the four affected modules against 106 unchanged prerequisites, compiled the generated C for the checkpoint file and verified the statement checks. All 47 selection replay lines matched Python. The proof still checks the layer transitions from zero. The four `noncomputable` declarations keep private proof data out of the executable.

**Selection revision 7.** A fresh reviewer supported all three pillars. For accuracy, the reviewer traced the actual orders, centered vectors and approval events for all four combinations of public ranking and perfect-set promises. For correctness, the reviewer rebuilt all ten new modules against source-matched prerequisites, checked the public statement and 2,106-declaration audit, matched all 47 original replay lines and reproduced the 13-page PDF. For elegance, the proof reuses the existing game, chooses the unread sign from the queried IDs and integrates only finite sums of approvals. The final recheck covered the four corrected section references and the guide's archive pointer.

Two independent calculations agreed on the [16 fixed-order counts](../artifacts/pr22-review/pilot/README.md) and all four ablation comparisons. The orders agreed across all 2,560 stored timing keys. Proxy keys beyond the saved GSM8K refusal and the alternative cutoff are reconstructions. The [fallback correction](../artifacts/pr22-review/selection/README.md) passed tests at every candidate position. An independent synthetic check covered 384 cases across six configurations and challenged the driver and draw fingerprints separately. Its findings prompted the final provenance check. The historical clocks apply only to the original path.

For calibration, an A8 match alone does not enforce the source promise. Review also corrected the boundary example's starting value. Coordinate 584 starts at $2^{-14}$. Replacing it by zero or $2^{-133}$ in two copies leaves all 896 codes and the scale unchanged. Only the zero replacement is allowed. The [exact change](../lean/CalibrationInformation/README.md#a-boundary-of-the-guarantee) breaks the gain lattice. A separate reviewer confirmed both versions of the column, the corrected capacities and the [cost comparison](../artifacts/tc-followup/reports/calibration.md). That comparison motivated the [matched controls](../artifacts/pr22-cost/controls.md) of the new cost study.

For shared axes, the reviewer checked that a single positive excess bound works across all admissible mixing laws if the private Gram test fails. The check also covered an arbitrary inclusive ceiling in the plane theorem, saturation, and the 16- and 17-bit examples. The AIRR results in the discussion have the narrower roles described [above](#sources-and-credit).

**Calibration revision 5 and shared axes revision 1.** A fresh reviewer checked the three pillars against the edition differences. Only the calibration guide changed among its 157 inputs. All 76 geometry inputs matched. Both earlier verdicts stand. The independent replays recovered the two optimal switch counts and the three exposed vertices in the tied-ratio example. The new arguments extend the written evidence. In particular, the earlier formal count-recovery interface requires separation in both components. The formal plane frontier assumes joint rank at most two.

**Selection revision 8.** The fresh reviewer checked the public promises, the actual classifiers, all four caps, the 64-probe strengthening, the five public statement assignments and the three review pillars. The kernel audit covered 2,106 declarations in 120 modules with only the permitted axioms. A first reading caught the two fresh 160M rows transposed. The corrected copy passed a new check of all twenty outcome counts against the saved gradients, all 47 Lean replay lines and the uniform-sampling calculation. The 70M GSM8K centered cosine is 0.765907. The observed 51 inversions exceeded the sample cutoff of 48. The readout comparison reuses stored observations. It does not measure a resumable backward pass.

**Shared factor revision 2.** The fresh reviewer asked that the abstract itself state the joint sender's information and the per-design mean restriction. The revised copy passed all three pillars, including the selector proof, attaining factors, the endpoint and the whole planar frontier. All 91 local transitive sources and nine pinned dependency revisions matched. The audit covered 622 declarations in 68 modules. All 135 named reports used only permitted axioms. The numerical comparison charges 16 bits for the fixed design and 17 for the mixture.

A separate sign review checked $H_1H_2-H_2H_1$. Its entries at $(1,3)$ and $(3,1)$ in the [three-coordinate example](../lean/SharedAxes/Replay.lean) are $15/256$ and $-15/256$. In the [45-degree example](../lean/SharedAxes/Gap/Sharp.lean) the entries at $(1,2)$ and $(2,1)$ are $-1/2$ and $1/2$. Four archived replays matched, including 420 derivative checks and the signed cycles. Independent arithmetic also recovered the [C4 losses](../artifacts/tc-overnight/c4/independent/review.md) of 1 and 4. Checking all 6,561 ordered ternary factor pairs in the [C4a example](../drafts/fixed-grid-contraction-quantization.tex) recovered the alphabet minimum $197/200$ and the attainable minimum $217/200$.

**Selection revision 9.** A fresh sign audit found that the previous abstract did not repeat the nonzero condition on the centered vectors. The revised first page now states it. The theorem, proof, replays and remaining 13 pages are unchanged. The reviewer verified both 132-file lists, the earlier one at [revision 8](https://github.com/robbiemu/sufficient-work/tree/0e2b501eaf5af7a6600cd04b4b14b4d95f923fab/drafts), and checked the revised source and rendered statement. Accuracy, correctness and elegance passed. The qualification agrees with the formal domain and keeps the order and set promises separate. The recheck used the existing clean build.

The sign review also reproduced the [normalized cutoff](../artifacts/tc-followup/affine/README.md#which-answers-differ). Mixing raw dots instead changed 1,165 of the 31,440 original masks, all at normalized roots. Separate integer comparisons reproduced all sixteen readout and chosen-depth rows of the [fresh study](../artifacts/tc-followup/reviews/fresh/review.md), including three negative readout cosines. Their signs must be retained when squaring to compare two ratios. The chosen 70M GSM8K cosine is positive. The [quarter-cutoff counts](../artifacts/tc-followup/reviews/cutoff-counts/counts.txt) matched as well.

**Calibration revision 6.** The [18-page reading copy](https://github.com/robbiemu/sufficient-work/tree/4e6afc72171cb53a17b33a6713dafc968a1b15bd/drafts) uses the [study revision](https://github.com/robbiemu/sufficient-work/tree/cfd18cf1234f0bfc7dac2b7716a04de7973b0a42/artifacts/pr22-cost) with a separate 549-entry [manifest](https://github.com/robbiemu/sufficient-work/blob/cfd18cf1234f0bfc7dac2b7716a04de7973b0a42/artifacts/pr22-cost/SHA256SUMS), SHA-256 `04afb43023a78b3e2447f335f17d32ccb7344ad3dae0e69b22b8e620a0b1fa96`. The [decision checks](#five-separate-calibration-checks) cover the release rules, arithmetic assumptions and the two interval propositions. The [sign check](../artifacts/pr22-cost/REVIEW.md#which-signs-can-be-checked) compared both mask conventions on 824 tables. The stored one selects divisor 8, the manuscript one selects 7. Complementing the mask reverses both increment signs and the priority of tied masks. The worked tie makes the difference observable.

The fresh reviewer supported all three pillars. For accuracy, the reviewer compared the physical banks, strict first-gain separation, reconstruction of labels at tied prices, value-only permutation and independent interval assumptions. For correctness, the reviewer independently reproduced the two field widths, factorial term, counting margins, one-tile tie and mixed-corner example. The strict statement and axiom checks and both core replays passed against the source-matched clean build. The reviewer inspected its log and used the pinned Lean executable directly for two checks after simultaneous Lake startup hit a local dependency lock. The reviewer also built the five standalone proof packages afresh and reproduced the recorded reports. For elegance, the same order argument accounts for both absolute switches and the relative positions once the common order is proved. The two criteria have different hypotheses. The [cost review](../artifacts/pr22-cost/REVIEW.md#three-menus-of-tradeoffs) includes an independent calculation of the two positions that needed exact work.

A further [read-through](https://github.com/robbiemu/sufficient-work/tree/cf63d5036255a3589f8963c223fedc196dc1a29b/artifacts/pr22-cost) aligned the [study introduction](../artifacts/pr22-cost/README.md) and [7B guide](../artifacts/pr22-cost/wide/README.md) with §6.5. Orders and process history changed between runs. The timing difference cannot be assigned to arithmetic alone. Only these two guides changed within the 549 entries. The [current list](../artifacts/pr22-cost/SHA256SUMS) has SHA-256 `f5ceb88f168ed02b09283d12c41795a67b9a17fa5361cf1c819c414c9464337d`.

**Shared factor revision 3.** A fresh reviewer checked the 76 inputs against revision 2. Only the TeX and PDF changed. For accuracy, the reviewer traced bibliography entry [12] to §1.2 of the 18-page calibration edition, which specifies the axes, paid scales, clipping and squared losses. The URL is the only source change. The nine pages rendered identically and only one of 60 PDF destinations changed. All 16 other repository links retain their original pins. Correctness and elegance carry over from revision 2. The proof sources, statement checks, dependencies and mathematical exposition are unchanged.

These are internal technical reviews. Outside-author review and maintainer adoption are still required for formal resolution. The new worker timings concern C only. No new training or deployment study was performed.

The revision 3 review lists had SHA-256 `d6f0c771fe69bf5bf6387f5cf63d569c88a16974f84661f721cf38f54d35dbd8` for selection and `92b0195bb0e4f7b4aec52baac1e4c050ffd386fb2bde28d06a3e2890fd4d837e` for calibration. The selection revision 5 list had SHA-256 `d591ddef07f620fa0b5d01176ea7c94fea28dd9f7ff9bd1d197d23c81f2eb8b2`. At [3b75e7ed](https://github.com/robbiemu/sufficient-work/tree/3b75e7eddf18744b05c7fc6ce57867da94e1b33e), the list for selection revision 6 had 122 files with digest `14e73efffb4a355b2d0e89b3ad9dc3125ae49f248fe34fc868c92e38e6e87b92`. Calibration revision 4 had 157 files with digest `9e71a61d16f1b13f12d09f9904f4e04f5cf57d06ef72815d76a26c9185b73a33`. The current input lists can be reproduced directly from the edition manifest.

<details>
<summary>Reproduce the three review input digests from the verified edition manifest</summary>

Run from the repository root. Each row is the original SHA-256 checksum line including its newline, in path order. The common file list identifies the shared audit and pinned configuration.

~~~sh
python3.11 -B - <<'PY'
from hashlib import sha256
from pathlib import Path
rows = Path('lean/TC-MANUSCRIPTS-SHA256SUMS').read_bytes().splitlines(keepends=True)
common = {'lean/ManuscriptAudit.lean', 'lean/tc-manuscripts.toml',
          'lean/lean-toolchain', 'lean/lake-manifest.json'}
for package, paper, extra in [
    ('ProbeLimits', 'sharp-probe-limits-for-gradient-selection',
     ['artifacts/tc-followup/reviews/known-order/check.py',
      'artifacts/tc-overnight/t/theory/pilot_kendall.py',
      'artifacts/tc-overnight/t/theory/uniform32.txt']),
    ('CalibrationInformation', 'information-cost-of-tiled-calibration',
     ['artifacts/tc-followup/normal-bits/construction.py']),
    ('SharedAxes', 'when-two-products-share-a-quantized-factor', [])
]:
    keep = common | {f'lean/{package}.lean', f'lean/Check{package}Axioms.lean',
                     f'drafts/{paper}.tex', f'drafts/{paper}.pdf', *extra}
    subset = []
    for row in rows:
        name = row[66:-1].decode()
        if name in keep or name.startswith(f'lean/{package}/'):
            subset.append(row)
    print(package, len(subset), sha256(b''.join(subset)).hexdigest())
PY
~~~

</details>

## Lean verification

The [manuscript Lake file](../lean/tc-manuscripts.toml) uses the existing [toolchain](../lean/lean-toolchain) and [dependency manifest](../lean/lake-manifest.json) without changing the Lake configuration pinned by older editions. The clean build used Lean 4.36.0, Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, Python 3.11.15 and a fresh local output directory with pinned dependency packages available. Run in a fresh copy from the repository root with a shell supporting `pipefail`. The local build and workflow use two Lean workers to limit memory during the ranking computations. The position scan can take several minutes without printing progress.

~~~sh
set -euo pipefail
cd lean
export LEAN_NUM_THREADS=2
lake -f tc-manuscripts.toml --no-cache --wfail build \
  ProbeLimits ProbeLimits.Replay CalibrationInformation SharedAxes ManuscriptAudit
for package in ProbeLimits CalibrationInformation SharedAxes
do
  lake -f tc-manuscripts.toml env lean -DwarningAsError=true "Check${package}Axioms.lean"
done
lake -f tc-manuscripts.toml env lean -DautoImplicit=false -DwarningAsError=true CheckTCStatements.lean
lake -f tc-manuscripts.toml env lean --run ProbeLimits/Replay.lean |
  python3.11 -B ProbeLimits/replay.py
printf '%s\n' 'import CalibrationInformation' '#eval CalibrationInformation.ExactReplay.emit' |
  lake -f tc-manuscripts.toml env lean --stdin |
  python3.11 -B CalibrationInformation/reference.py
printf '%s\n' 'import CalibrationInformation' '#eval CalibrationInformation.Normal.BankReplay.emit' |
  lake -f tc-manuscripts.toml env lean --stdin |
  python3.11 -B CalibrationInformation/reference.py --bank
~~~

The [Lean verification workflow](../.github/workflows/lean.yml) runs these checks. The [module audit](../lean/ManuscriptAudit.lean) requires every source module to be loaded and checks transitive dependencies of all declarations in each package. It permits only `propext`, `Classical.choice` and `Quot.sound`. The three packages account for 5,535 declarations in 335 source modules and 467 named `#print axioms` reports. Generated integers and choices of planes are proposals. Lean's kernel checks the required inequalities. The proofs rely on no native evaluation axiom, external solver or Python result. The independent replays test correspondence to the examples and saved computations.

The [statement checks](../lean/CheckTCStatements.lean) also apply the main theorems with just the paper hypotheses. A dependency audit alone will accept a proof of an implication from extra assumptions. For example, the four-cap check requires the least caps themselves and separately asks for both ranking certificates. The coverage check requires a least cap of 64 for arbitrary values of both switches. In local tests Lean rejected a version requiring the two certificates as inputs, a ranking cap of 13, a coverage cap of 63, a priced width of 15,927 and a restriction to positive inner width for simultaneous attainment. The definitions of the games, services and rounding model still require comparison with the text.

| Audit | Declarations | Modules | Outcome of exact checks |
| --- | ---: | ---: | --- |
| [ProbeLimits](../lean/CheckProbeLimitsAxioms.lean) | 2,106 | 120 | [Python](../lean/ProbeLimits/replay.py) matched 21 splits, four thresholds, four centered vectors, the five ranking classes, a minimizing histogram, the dyadic risk calculation and the uniform pilot bound from the [Lean fixture](../lean/ProbeLimits/Replay.lean). |
| [CalibrationInformation](../lean/CheckCalibrationInformationAxioms.lean) | 2,807 | 147 | [Python](../lean/CalibrationInformation/reference.py) matched all 11 [three-tile replies](../lean/CalibrationInformation/ExactReplay.lean) and 109,577 [bank records](../lean/CalibrationInformation/Normal/BankReplay.lean), including the endpoints of rounding cells. |
| [SharedAxes](../lean/CheckSharedAxesAxioms.lean) | 622 | 68 | The [rational replay](../lean/SharedAxes/Replay.lean) checks $15/256$ and $-15/256$, failure of joint attainment and zero width. [Exact checks](../lean/SharedAxes/Endpoint/Example.lean) also give the constrained optimum $3/8$ and [both equal-error values](../lean/SharedAxes/Plane/Example.lean). |

### Five separate calibration checks

The [new comparison](../artifacts/pr22-cost/README.md) has its own [manifest](../artifacts/pr22-cost/SHA256SUMS) and 51 standalone Lean files. Its mathematical checks run separately from the three packages above. The [combined check](../artifacts/pr22-cost/verify_proofs.py) ran fresh builds with warnings fatal. The 116 named axiom reports used only the three permitted dependencies. Counts here refer to the names queried in each audit. A proof about a decision rule cannot verify a native BLAS call or an elapsed time.

| Check | Reports | Cross-check |
| --- | ---: | --- |
| [Loss bounds and decision rules](../artifacts/pr22-cost/lean/README.md) | 55 | 12 global decisions, 21 priced decisions and nine radius examples compared with the service definitions. |
| [Digit products](../artifacts/pr22-cost/wide/lean/README.md) | 12 | Five signed products including cancellation and a nonzero decoded dot. |
| [Displaced switches](../artifacts/pr22-cost/thresholds/lean/README.md) | 4 | 55 budget entries and 30 boundary probes. |
| [Absolute allowances and prices](../artifacts/pr22-cost/rectangle/lean/README.md) | 27 | 263,669 realized decisions over 6,653 boxes, including 5,329 whose winning lists can change. |
| [Relative allowances](../artifacts/pr22-cost/menu/lean/README.md) | 18 | 627 positions plus a rejected order. |

## Archive and edition checks

The follow-up archive contains hashes of the **original** README, catalog and map pages. Run its index check against that version, even after adding the new questions. Keep generated outputs outside the archive. Return to the repository root. The following command uses a disposable snapshot, leaving the worktree and original archives in place.

~~~sh
set -euo pipefail
snapshot=$(mktemp -d)
git archive --format=tar 8e0069e1566e73d77940a5c363b619a09b0ceaa7 |
  tar -xf - -C "$snapshot"
cp -Rp artifacts/tc-followup "$snapshot/artifacts/"
(cd "$snapshot" && python3.11 -B -S artifacts/tc-followup/checks/verify.py --index-only)
~~~

The index check passed for 4,123 files totalling 584,327,048 bytes before the root index. It verified 630 nested manifests, 12,929 entries and 5,055 local link targets. The two older indexes cover 346 and 3,773 entries. The follow-up [root index](../artifacts/tc-followup/SHA256SUMS) has SHA-256 `115009078e68fa74de15557a195d1a99dcc7a460824778b84d89322be11d3a6c`. See the [original replay instructions](../artifacts/tc-followup/checks/README.md) for archived calculations. The new manuscripts use saved results from those archives. Only the [separate calibration study](../artifacts/pr22-cost/README.md) timed new requests. It used fixed checkpoints without training.

Check the current edition from the repository root. Use `--include-untracked` in a local review copy containing the new files. Omit it when all reviewed sources are tracked. The [PR 22 review checks](../artifacts/pr22-review/README.md) run independently of the historical index. Run the [calibration checks](../artifacts/pr22-cost/REPRODUCE.md) with a CPython environment containing NumPy and a C++17 compiler. Add `--receipts-only` to the first `pr22-cost` command to check the numerical record without compiling the kernels.

~~~sh
ruby scripts/build_map.rb --check
python3.11 -B scripts/check_manuscript_coverage.py --include-untracked
bash artifacts/pr22-review/replay.sh
PYTHON=python3 bash artifacts/pr22-cost/verify.sh
python3.11 -SB artifacts/pr22-cost/verify_proofs.py
shasum -a 256 -c lean/TC-MANUSCRIPTS-SHA256SUMS
~~~

Build reading copies with Tectonic 0.17.0 and a populated bundle cache. Each PDF accompanies its TeX file. The revised copies use the same source epoch. The printed evidence links remain usable apart from the checkout.

~~~sh
export SOURCE_DATE_EPOCH=1798387200
out=$(mktemp -d)
for name in sharp-probe-limits-for-gradient-selection information-cost-of-tiled-calibration when-two-products-share-a-quantized-factor
do
  tectonic -C --untrusted --keep-logs --outdir "$out" "drafts/$name.tex"
done
~~~

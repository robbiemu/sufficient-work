# How much of a Hadamard does a mask need?

**Research checkpoint · 29 December 2026 · [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.** Based on [873c15e](https://github.com/robbiemu/sufficient-work/commit/873c15e89354f1a8979b3246ce7308b26f70255c). The comparisons below charge the observations needed to give a guarantee.

**A mask can be strictly cheaper in probes than identification.** We can exhibit the gap on an unrestricted transcript and quantify it across an entire promised family. In the latter, changing only a vanishing fraction of each input magnitude can make the mask cost nearly as much as identification again. The hard part is learning what matters **after seeing this bank**. Several proposed measures of uncertainty already imply efficient identification if one can always acquire them cheaply.

Neither side yet settles the cost on arbitrary tables. The new lower bounds permit polylogarithmic overhead. The constructive results give tests for progress and sufficient conditions. They leave the cost of generating suitable candidates open. I would invest next in [one sign word and linear inequalities](#one-sign-word-and-linear-inequalities). A second target takes [only the table as an argument](#one-input-and-one-comparison). Either cheap primitive would suffice in probes for every real bank. Both transfers also need cheap forward integer products for the general charged result.

## Origin and scope

[robbiemu commissioned the independent assessment](../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) of draft PR 23 and selected finding 4 ahead of the assessment’s investment order. The research choice was to connect remaining uncertainty, sensitivity to the known input and the work of reducing consequential uncertainty. That gives unrestricted HS priority over more specialized Paley reconstruction.

ChatGPT 6.3 Pro supplied the strategic assessment, the explicit transcript objective, the known-template deduction, usable quartets and the four-column H2 criterion. The paired-column example and its elaboration came from the separate ChatGPT discussion. The linked start record identifies both supplied files by digest. The mathematical developments, implementations and independent checks in this round are recorded separately on the [HS research map](../investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

Use a raw sign Hadamard $A$ of dyadic order $d$ and $m\ge1$ real inputs. Write $u_i=x_i/\|x_i\|_2$ or zero. Let $\mathcal C_\tau$ contain **all** allowed tables agreeing with the observed scalar entries. Let $R_\tau$ be the union of their physical rows up to sign. A deterministic algorithm stopping at this leaf must supply signs witnessing
$$
    D_X(\tau)=\min_{s\in\{\pm1\}^d}
      \max_{i,r\in R_\tau}|\langle r,u_i\odot s\rangle|
       \le \lambda,\qquad \lambda=\sqrt{2\ln(4md)} .
$$
This condition exactly captures the information for a mask. Every survivor takes the same path. The **probe** model allows unlimited computation, including search over completions. **Charged work** includes setup, scalar reads and the [project’s exact-real arithmetic](../artifacts/kh-sprint-2026-12-19/h1/scan.md#statement), including its large registers where used. A probe upper bound alone cannot settle HS positively. When $m\ge d$ a scan already fits the target.

## A small example and the scale of the separation

In [Walsh with known prefix pairs](../artifacts/hs-transcripts/pairs.md), put $n=d/2$, write $W$ for raw Walsh of order $n$ and let each unobserved pair have a free internal swap. For one input and proposed mask let $p,h$ be pair sums and differences of the signed, normalized input. With resolved orientations $\omega$ on $R$ and unresolved set $U$, the exact peak over completions is
$$
     \max\{\|Wp\|_\infty,\ \|W(1_R\omega h)\|_\infty+\|1_Uh\|_1\}.
$$
A free difference can reinforce the resolved sum at any one odd row. If all pairs must reverse together, that argument fails. A simultaneous reversal merely negates those rows.

At $d=8$ duplicate the four signs $(+,+,+,-)$ within pairs. The flat input gives $h=0$, and $\|Wp\|_\infty=4/\sqrt8$. With just one active entry per pair, the odd row can instead achieve $4/\sqrt4=2$ for **every** mask. Both pass at this small width. At $d=1024$, after prefix identification, the flat mask has peak 2 with all $2^{512}$ orientations possible. For one active member per pair, the unpaid contribution alone gives the proposed 420-read lower bound. Parseval gives the stronger necessary inequality
$$
                  512-r+\sqrt r\le\sqrt{1024\ln(4096)}
$$
for $r$ resolved pairs. Integrality and the Walsh congruences in the proof raise the minimum to **at least 444**. One favorable transcript works at 448. A worst-case upper bound of 448 has not been shown. If the prefix labels are unknown, reading all prefix-coordinate rows costs $d\log_2 n$ probes. [Review](../records/668f7aa8-1d3a-4b2e-8811-a074215c7426.md)

For the asymptotic results write $F(t)=\log^2 t/\log\log t$ at large $t$. Fix $0<\gamma<1/2$.

| Setting | Mask already available or cost to obtain one | What can still cost more |
|---|---|---|
| [Unrestricted leaf](../artifacts/hs-transcripts/sensitivity.md) | Fewer than $5d$ reads certify one dense positive input. It has a linear-time algorithm on every table. | Even the equivalence class can need $\Omega(d\log^2 d)$ more reads. Another positive input within $O(d^{-1/2+\gamma})$ normalized Euclidean distance costs $\Omega_\gamma(dF(d))$ more on this leaf by the substitution below. |
| [Signed permutation layers with known layout](../artifacts/hs-transcripts/matched.md) | Flat signing costs $\Theta(d\log d)$ probes. One batch with near-linear arithmetic achieves it. | Identifying even the class needs $\Theta_\gamma(d\log^2 d)$ probes. For the specified half $S$, changing $\mathbf1$ to $\mathbf1+d^{-1/2+\gamma}1_S$ costs $\Omega_\gamma(dF(d))$ for any mask in the worst case even after the flat batch. |
| [One specified subspace action](../artifacts/hs-transcripts/cubic.md#an-example-with-both-product-spans-large), $d=q^4$ | On the norm-offset instance a flat mask needs zero reads given the promise. Peak at most $3-2/q$. | The possible tables are exactly $2^{q^3}$ independent choices of rectangle flips. Identification takes exactly $q^3$ probes. The promise itself is not acquired here. |

**Combining the two unrestricted bounds.** In [the cost calculation on the cheap leaf](../artifacts/hs-transcripts/sensitivity.md#cost-of-reaching-any-passing-transcript), keep the same $g=d^\gamma/\lambda$, $n=2T^4$ and prescribed half $S$. It forces at least $d\,q_n(S)/(4n)$ further probes, where $q_n(S)$ charges any signs and their exact half-product. Apply [the stronger signed-product bound](../artifacts/hs-transcripts/spine.md) with one table at this dyadic $n$. Then $q_n(S)=\Omega(nF(n))$ and $\log n=\Theta_\gamma(\log d)$, giving the displayed improvement. There is also a [high-probability version](../artifacts/hs-transcripts/binned.md) with a box of perturbations around any unit input.

The layered construction signs by using a few known blocks to account for all the available output energy. Orthogonality forces the other contributions to vanish. The changed magnitudes break this equality. In the last example $q=8$ gives worst peak $5/2$ over $2^{512}$ choices by maximizing each output over its own independent flips. In neither promised example do the reads alone justify excluding arbitrary other Hadamards. [Layer review](../records/73ce0f8f-d84b-48f5-800d-7141ec062304.md) · [Fixed-action review](../records/18d59467-7083-423b-a6d7-84597670ed65.md)

## What any universal algorithm must overcome

**One known input can force exact products.** The [previous half-support implication](../artifacts/h-geometry/amplification.md) and the new [quantile bound](../artifacts/hs-transcripts/levels.md) concern probes. Order one unit input's magnitudes as $v_1\ge\cdots\ge v_d$. Set $G=s(v_s-v_{d+1-s})/\Lambda$ at requested raw peak $\Lambda\ge1$ and $1\le s\le d/2$.
For $G\to\infty$, a mask takes $\Omega(sF(G))$ probes in the worst case. If one input per large width has $s=\Omega(d)$ and $G\ge d^\gamma$, cheap mask probes on those inputs imply cheap exact products on **all** polynomially bounded integer vectors across widths. This is a reduction between algorithms. It does not require a mask to specify its own output.

* The [two-wiring proof](../artifacts/hs-transcripts/spine.md) improves the prescribed-half mask lower bound to **$\Omega(dF(d))$** even with fully adaptive queries. The method compares two possible partial computations with a common output. Their difference must vanish, avoiding an information loss in conditioning one group at a time. A [different measurement model](../artifacts/hs-transcripts/two-logs.md) explains the limit of this entropy accounting. [Review](../records/796d55ca-76bb-4e51-814c-6a7bf9048417.md)
* A [list of $K$ masks](../artifacts/hs-transcripts/list.md) with a free choice on each completion replaces $G$ by $G/K$. Even $K\le d^{1/2-\delta}$ for constant $\delta>0$ leaves the prescribed-half lower bound intact. Small lists can be tested by bounded products on integer inputs. Checking real inputs by direct rounding needs a margin. [Unbalanced supports](../artifacts/hs-transcripts/single-defect.md) and [small random perturbations](../artifacts/hs-transcripts/binned.md) give further tests of proposed shortcuts.
* [A single known template](../artifacts/hs-transcripts/templates.md) under independent signed permutations of both axes has deterministic identification depth $O(d\log^2 d)$. This verifies Pro’s proposal and follows also from the earlier orbit encoding and local tree. Its computation can be prohibitive. At optimal mask depth $Q>0$ on any family, some active subfamily of Hamming diameter $rd$ retains depth above $Q/2$ and log size $\Omega(Qr/d)$. Super-near-linear depth would require many **inequivalent** tables there. [Review](../records/bd187d03-8ae5-4574-ab2d-97945a1f84c6.md)
* Even [after a common history of failed tests](../artifacts/hs-transcripts/failed-products.md), under cheap products some hard family would have to retain widely dispersed spaces of row and column differences. If the pairs can be grouped by shared subspaces with the stated weighted cover, a few bounded products halve their rank diameter. The [small hard promise](../artifacts/hs-transcripts/small-witness.md) keeps depth $Q$ with log size at most $d\ln2+2(Q-1)\ln d$. These arguments use enumeration.

**Choosing from a list can be harder than finding a mask.** Consider an [externally supplied pair](../artifacts/hs-transcripts/choice.md) promised to contain one passing word on the actual table. Even with one positive nearly constant input and two masks differing at just one position, a chooser can be forced to identify a hidden table. A public third mask works across that whole construction without any observations. For arbitrary real inputs, near-linear deterministic choice and near-linear labelled identification are equivalent in probes across dyadic widths. For integer inputs of polynomial magnitude the analogous choice is equivalent to bounded integer products. The real lower bound uses very high precision. Neither is a lower bound for choosing freely or for verifying lists made using a selector’s own observations. [Review](../records/2e0d1753-0860-4230-a5cc-1c6e0a4683a5.md)

**Acquiring broad protection can force identification.** For arbitrary dyadic widths, cheap deterministic probes for **any one** of the [four universal acquisition guarantees](../artifacts/hs-transcripts/learning-boundary.md) are equivalent to cheap exact identification in probes. The proofs mix independent smaller tables by an outer Walsh transform. Examples include cutting the flat-input robust mean or hereditary peak to $d^{1/2-\epsilon}$, covering rows at aggregate Hamming cost $d^{2-\epsilon}$ with a common list of size $\exp(d^{1-\delta})$, and preparing for the specified fraction of small binary perturbations before learning them. The fourth test permits fresh observations for each requested set of directions. Serving one known input does not imply those guarantees. [Review](../records/40c27227-0169-4c76-ae83-9413ca646670.md)

## What actually helps to construct a mask

**Spend information as the input requires it.** The [retirement rule](../artifacts/hs-transcripts/stopping.md) signs a coordinate and charges only the row tests still at risk. A known partial contribution $c$ and unseen absolute mass $R$ certify a row when $|c|+R\le\lambda$. A forecast $C$ calculated from the bank in that note gives at most $3C$ probes and $O((md+C)\log(2d))$ work. For a flat vector these independent intervals need almost a scan. [Minimum block rank](../artifacts/hs-transcripts/saturated.md) and even the observed row Gram matrices alone can also miss a large gap in $D_X$.

**Price a row by combinations.** The [improved rounding](../artifacts/h-geometry/rounding.md) allows an [atomic certificate](../artifacts/hs-transcripts/atoms.md). In a known system of $N$ normalized tests charge $\sqrt{2\ln N-\ln\ln N}$ per unit of absolute coefficient and the remaining error its $\ell_1$ norm. A total at most $\lambda$ per possible test suffices under the implementation hypotheses. [Approximate circuits](../artifacts/hs-transcripts/directions.md) can instead generate directions checked by bounded products. Under the [weighted error-space hypothesis](../artifacts/hs-transcripts/learned-errors.md) a hidden $k$-dimensional space costs fewer than $\lceil8k\ln(8d)\rceil$ failed checks for positive polylogarithmic $k$. Discovering a suitable initial circuit and controlling retries without one are separate problems.

**Pay for one comparison.** The [integer subtotal](../artifacts/hs-transcripts/restricted-energy.md) and [partial assignment](../artifacts/hs-transcripts/partial-energy.md) reductions ask for a loose peak plus one sum of squared outputs close to its fair-sign expectation. The subset can change with the walk. [One prescribed quarter](../artifacts/hs-transcripts/indicator.md) suffices using locally normalized pair differences and a nonnegative weighted sum of their squares at most its mean. Short lists are allowed. The proposals on the original integer vectors can be checked exactly, avoiding a margin assumption for the final real bank. Cheap solutions give sharp HS in probes. Charged time also needs cheap forward integer products. [Review](../records/ad1f7ac3-b146-4948-972a-70e85a675aa2.md)

**Learn from a failed comparison.** For current normalized affine tests $a_r$ and probabilities $w_r$ let $G=\sum w_r a_ra_r^\top$, $Q=G-\operatorname{diag}G$. The [gradient method](../artifacts/hs-transcripts/inertia.md) projects the next trial off learned vectors approximating $(Q-\theta I)v$ from earlier failures at this state. Failed trials span a positive space for $Q-\theta I$.
A small positive index caps retries. [Partition first](../artifacts/hs-transcripts/retry.md) to tolerate an additional zero-diagonal matrix of polylogarithmic total absolute mass, even without knowing its locations. Residue classes modulo a short list of primes separate each pair often enough. This gives charged work under the decomposition at reached states, an ordinary loose selector on adaptive inputs and bounded products in both orientations. None of those costs follows from a small $D_X$ alone.

At the **second** state, a single input can already force a large index for every first signing and still need no retry. In that example the partition criterion works. More fundamentally a [reachable first rotation](../artifacts/hs-transcripts/estimator.md) can require an extra $(1/4-o(1))d\log_2 d$ probes to nearly minimize on the identity run with publicly labelled Walsh rows and an unknown column permutation. Under this promise a common optimal mask of peak one is already known there. Even a bounded [final score](../artifacts/hs-transcripts/score-gap.md) can cost $\Omega(d)$ more on an unrestricted solved leaf. A negative result for an estimator does not by itself transfer to a mask.

**Keep enough of one direction.** The [two-filter argument](../artifacts/hs-transcripts/spread.md) replaces the subtotal by loose linear tests and a lower bound on surviving squared norm. A nonpositive trace gives either many small eigenvalues or enough negative ones. The latter permit slower progress at much smaller excess. [Partitioning](../artifacts/hs-transcripts/partition.md) removes the lower test with a local covering or mass hypothesis. [Evaluating](../artifacts/hs-transcripts/response-solver.md) a proposed response by products in the stated regimes and selecting a good one are distinct costs. A [fixed power saving on multiple responses](../artifacts/hs-transcripts/small-witness.md) would suffice in probes with no counting hypothesis.

**Credit small increments.** The [cumulative argument](../artifacts/hs-transcripts/motion.md) needs only one spectral filter. On a light live set of size $k$, seek a direction with all coordinates and projections bounded by one, squared norm at least $k/\mathrm{polylog}(d)$ and excess $v^\top Qv\le (2\nu/k)\|v\|^2$ for the prescribed inverse polylogarithm $\nu$. Retire position $j$ when its accumulated squared motion reaches one. Charging by exit order gives $\sum\|v\|^2/k\le4\sum_{h\le d}1/h$. This leaves enough slack for the relative walk. With the required products and efficient directions this works in both cost models. [Review](../records/2328c154-cf36-4c5e-8f69-777971e6453d.md)

Other constructive options include [clipping total overshoot](../artifacts/hs-transcripts/clip.md), [alternating corrections](../artifacts/hs-transcripts/alternating.md), and a [sparse solver](../artifacts/hs-transcripts/fractional.md) allowing a few nearly singular directions. These need a starter and additional geometry. A uniform spectral gap at the larger support scales already fails on Walsh.

**Change coordinates before estimating the cost.** For one input flat on $S$, write $H=A/\sqrt d$, let $P_S$ project onto the selected coordinates, and put $C=H P_S H^\top$. The [aggregate condition](../artifacts/hs-transcripts/source.md) solves the isolated direction request for any probability weights if $d/|S|$ and the maximum absolute row sum of $C$ are polylogarithmic, with a loose transpose selector and cheap products. A Walsh half has row sum one even in an example of large positive index and large off-diagonal mass in the original coordinates. Another dense Walsh restriction gives $(1+\sqrt d)/2$. The condition can fail. [Review](../records/c6ae45bc-58af-4b44-be20-97ffed1f17d2.md)

**A conditional bound without an initial loose selector.** For polylogarithmically many inputs with $\max|u_{ij}|\le \mathrm{polylog}(d)/\sqrt d$, form the system $T_{(i,p),j}=u_{ij}A_{pj}$. Assume log count at most $d^{1+o(1)}$ for whole systems up to signed permutations of tests. A [smooth maximum](../artifacts/hs-transcripts/soft.md) plus recursive rounding achieves the exact peak threshold in $d^{9/19+o(1)}$ bounded integer products through either orientation and no other reads after the promise. Low trace pays for rank-one corrections when the quadratic model fails. Grouping small supports balances the two costs at $d^{14/19}$ live coordinates. Without a way to get close starting points on the larger supports, this argument needs the count.

At $d^{1+o(1)}$ deterministic probes per product including setup, this gives $d^{28/19+o(1)}$ probes, with potentially prohibitive internal computation. Under the corresponding **labelled table** count, the prior general [identification bound](../artifacts/hs-transcripts/templates.md#consequences-for-the-mask-and-the-number-of-templates) gives $d^{3/2+o(1)}$ without products. These are conditional upper bounds. Whether the optimal exponents differ is open. [Reviews](../records/578dd1f1-3db2-472b-be3f-e8a15e5440ee.md)

## One sign word and linear inequalities

The most promising simplification is the [averaged response](../artifacts/hs-transcripts/average.md). It removes the table count and the lower bound on the length of a proposed direction. The task still involves hidden coefficients and a **discrete** sign word. For fixed entries of $A$, every inequality on the requested variables is linear, using auxiliary upper bounds for absolute values.

On $k$ positions let the ordinary output tests be $a_{ip}=A[p,:]\odot f_i$ for unit or shorter inputs. Use public subprobability weights and $G=\sum w_{ip}a_{ip}a_{ip}^\top$, with $D=\operatorname{diag}G$ satisfying $\max D_{jj}\le2/k$. Dyadic grouping ensures this. In the simplest version set $M=I+(k/8)(G-D)$. Use polylogarithmically many fixed diagonal sign changes $E_l$ including the identity, with the pair correlations bounded as in (1) of the proof. Seek a single word $z$ and responses $v_l$ with loose peaks and small linear residuals $Mv_l-E_l z$. After undoing the changes put $\bar v=\operatorname{avg}_l E_l v_l$. The key extra inequality is

$$
                         \|2z-\bar v\|_\infty\le1+\eta
$$

for the prescribed inverse polylogarithm $\eta$. It does two jobs. At each coordinate $b_j=z_j\bar v_j\ge1-\eta$, so the mean squared movement is at least $(1-\eta)^2$. In the exact equation, the mean excess times $k/8$ is at most $\sum_j(b_j-b_j^2)\le k\eta$. The proof budgets residuals too.

**Why it is feasible.** The diagonal of $M^{-1}$ lies in $[1,4/3]$. Averaging preserves that diagonal and damps every off-diagonal coefficient. With $v_l=M^{-1}E_l z$, on each fixed table all but an $\exp(-\Omega(B^2))$ fraction of fair words pass, where $B=100\lceil\ln(128d^2)\rceil^2$. Even a polylogarithmic alphabet for each response coordinate suffices with the stated residual tolerance. A high probability on each completion does not supply one efficient deterministic transcript.

**What it buys.** A near-linear deterministic probe solver for this request yields sharp HS in probes, including from short lists. In charged time the general transfer additionally needs cheap forward bounded integer products. The list verifier can check the quadratic consequences by products. When $d\max_j\sum_i u_{ij}^2$ is polylogarithmic, a version capping large weights needs only signs. Evaluating those responses uses both product orientations. This includes one flat input throughout its walk. [Proof reviews](../records/f6966c77-a57f-41fc-9cf3-a2f795f97691.md)

**Boundary.** The [exact fixture](../artifacts/hs-transcripts/average_check.py) at order eight uses all the Walsh changes except one, deliberately outside the pair-correlation guarantee. At zero tolerance all 256 words have negative mean excess, yet 16 fail the coordinate check. Restoring the eighth change makes all pass. At order two, undoing the changes before averaging gives $64/63$ at both coordinates. Keeping only the identity has positive excess $64/81$.

## One input and one comparison

The [fixed task](../artifacts/hs-transcripts/fixed.md) packages the walk’s changing requests into the entries of a larger sign Hadamard $H$. Use sufficiently large dyadic order $D$, let $b$ be the least power of two at least $16\log_2 D$ and take $M=D/(8b)$. The input $w$ indicates the first $M$ columns. On band $l=0,\ldots,b-1$ of $8M$ rows, put weight $c_p=2^l$ on the first half and zero on the rest. Seek signs with $z=H(w\odot s)$ such that
$$
 \sum_p c_p(z_p^2-M)\le0,\qquad
 |z_p-z_{p'}|\le B\|(H[p,:]-H[p',:])\odot w\|_2
$$
for each consecutive disjoint pair $(1,2),(3,4),\ldots$, with $B$ polylogarithmic. The row norms need not be supplied. A polylogarithmic list with one simultaneous success on each completion is enough. A different member can pass on each completion.

**Why this works.** For squared outputs $y_p$ of a subproblem the sum over rows is fixed by orthogonality. At order four,
$$
 3(y_0-y_1)+2(y_1-y_2)+(y_2-y_3)=4y_0-\sum_p y_p .
$$
Thus selecting a row or its shift by one, using the binary digits of $3,2,1,0$ in the weighted bands, encodes a comparison to the mean. A prefix sum does the same for arbitrary coefficients. Paired signs cancel the extra terms introduced to fit the specified support. Every new cell is public or a signed copy of one original cell. Exact products test the required consequences on the original integer data, avoiding exact comparisons at an arbitrary real peak.

A deterministic $\widetilde O(D)$ probe solution would give sharp HS in $\widetilde O(md)$ probes. In charged time the reduction also needs cheap forward bounded integer products. For a single input or $\sum_j\max_i|u_{ij}|^2$ polylogarithmic, one may instead use the fixed staircase $w_j=2^{-\lceil(\log_2 j)/2\rceil}$ on the same support, ordinary loose peak $B\|w\|_2$ and the same comparison centered at $\|w\|_2^2$. This ordinary peak argument loses a factor up to $\sqrt m$ on disjoint supports. The fixed tasks are sufficient. A fast general solution to them, or a reverse implication from HS, is unknown here. [Review](../records/fd6423f1-d2a6-4c93-b208-6f74b88bed00.md)

## How to resume

The five routes interact through the **same** feasible leaf. The following tests distinguish progress on HS from progress on a stronger auxiliary task.

| Route and starting point | Statement to pursue and value | Cheapest check and what would defeat it | Cost |
|---|---|---|---|
| A · [robust edits](../artifacts/h-geometry/robust.md) | Bound the cost still needed by the mass exposed to independent changes. This can retire a row without identifying it. | Compute pair differences on one input. Correlated reversals defeat equality for the independent formula. The rank twins defeat a rank-only bound. | Probes and work with the explicit representation |
| B · [adaptive batches](../artifacts/kh-sprint-2026-12-19/h1/rounds.md) | Pay for every failed mask test by a decrease in active rank diameter using a polylogarithmic number of products. This would give a depth bound after cheap products. | Group differences by sparse directions. A surviving family with no affordable cover after failure defeats this certificate. | Probes |
| C · [circuit rounding](../artifacts/kh-sprint-2026-12-19/h1/circuit.md) | Supply a loose direction with small aggregate excess on each new request. This avoids learning a whole dictionary. | Test the first unresolved support on the paired example. Equal pair signs solve the flat mask but put twice the fair energy in the even rows. | Both with charged generation and products |
| D · [quadratic estimator](../artifacts/kh-sprint-2026-12-19/h1/contrast.md) | Find a short list of partitions making the within-group remainder in (2) of [the retry theorem](../artifacts/hs-transcripts/retry.md) small. Then gradient learning pays for exceptions. | Try the prime list after a failed unpartitioned trial. A failing state excludes the specified bounded-index plus small absolute-mass decomposition. | Both with the two product orientations and loose selector |
| E · [integer products](../artifacts/h-geometry/amplification.md) | Exhibit a family with super-near-linear adaptive depth for an exact bounded product, or directly for masks. Either would rule out universal HS. | Check template count and [bilinear simulation](../artifacts/hs-transcripts/bilinear.md) first. One orbit or cheap ingredients under that simulation cannot give the required product hardness. | Probes |

Budget enough batches for the [hidden-child lower bound](../artifacts/kh-sprint-2026-12-19/h1/hidden.md) of at least $\log_2(\log d/\log\log d)-O(1)$ at fixed polylogarithmic overhead. Even polylogarithmically many [adaptive whole lines followed by one final unrestricted batch](../artifacts/h-geometry/lines.md) can require $d^{3/2}/\mathrm{polylog}(d)$ probes in that batch. robbiemu previously raised double-logarithmic growth for Paley identification. No link between the two scales has been established.

**Research judgment.** The evidence favors studying a bank-specific algorithm over broad preprocessing. It does not favor either answer to unrestricted HS strongly. One mask can be genuinely cheaper, yet it can also encode an entire product problem across widths. The specialized [Paley completion](../artifacts/h-paley/completion.md) and [H2 feasibility](hadamard-geometry.md) leads remain separate. Neither the new usable-quartet census nor the proposed W4A4 cutoff is a premise here. No editorial disposition follows.

### Exact next investigation

**Can ordinary loose signing and bounded products supply the extra linear tests?** Start with the uncapped averaged response on $k=d$, a single flat input and arbitrary public probabilities $w_p$. Write $H=A/\sqrt d$. Direct diagonalization gives
$$
 P=M^{-1}=H^\top\operatorname{diag}(8/(7+d w_p))H,\qquad
 c=P_{jj}=d^{-1}\sum_p 8/(7+d w_p).
$$
Let $F=\operatorname{avg}_l E_l P E_l-cI$. Its diagonal vanishes and all its row norms are at most $4\mu/3$ by (1) in the proof. Seek a common sign word satisfying
$$
 \max_l\|H E_l z\|_\infty\le B/2,\qquad
 \max_l\|P E_l z\|_\infty\le B,\qquad \|Fz\|_\infty\le\eta .
$$
These bounds would suffice on this request. Indeed $H P$ just scales the outputs of $H$ by factors at most $8/7$, and $1\le c\le4/3$. The first bound alone is an ordinary loose bank problem at factor $B/2$. Evaluating the other two to a fraction of the slack uses bounded products and public weights.

Two controls already work for **every** word meeting the first bound.

* If the maximum absolute row sum of $P$ is at most $B$, then $\|P E_l z\|_\infty\le B$ and $\|Fz\|_\infty\le\mu B$. For example, take Walsh and uniform weights on the half defined by one nonconstant character. The two values of $8/(7+d w_p)$ are $8/9,8/7$. Conjugating the character diagonal by Walsh gives a permutation, so $P$ is a linear combination of identity and this permutation with sum of absolute coefficients $8/7$.
* On arbitrary supplied tables, write $r_p=8/(7+d w_p)$. Suppose $r=t\mathbf1+e$ with $0\le t\le8/7$ and $\|e\|_1\le\eta\sqrt d/B$. This includes weights supported on at most $7\eta\sqrt d/(8B)$ rows. Every entry of $H$ has magnitude $1/\sqrt d$, so $\|(P-tI)E_l z\|_\infty\le B\|e\|_1/(2\sqrt d)\le\eta/2$. Also $|c-t|\le\|e\|_1/d\le\eta/2$. This gives both remaining bounds.

The open step is **simultaneous selection** outside these controls. Try weights uniform on an arbitrary half of the rows first. Then $P$ still has just two eigenvalues. Test whether a failure lets one change the word using just the measured response and polylogarithmically many additional calls. Pay for both orientations and every new input. A growing sequence of failures for a given repair rule would defeat that rule. Measure both probe depth and work, then extend to compressed live sets and the changing $f_i$. A solution for the full flat request alone would leave those steps and the costs of the assumed primitives open.

### Evidence and replay

Start from this isolated worktree at `873c15e` plus the local additions. The [research map](../investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) links results, artifact digests and individual review records. From the root run

```sh
for check in artifacts/hs-transcripts/*_check.py; do python3 -B "$check" || exit 1; done
ruby scripts/build_map.rb --check
```

The fixtures check finite examples and selected identities. The asymptotic statements rely on written proofs with independent model review. No end-to-end implementation of an unrestricted near-linear selector, timing claim or Lean formalization is supplied.

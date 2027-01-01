# How much must we read before one step is safe?

[HS criterion](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Previous investigation](hs-lift.md) · [Proposals and tests](../records/07987563-9450-40fa-8c74-992329f1aaf8.md) · [Replay and handoff](../records/147515ec-9eed-4a7b-9595-da30b2264503.md)

**Unrestricted HS remains open.** For a supplied raw sign Hadamard $A$ of dyadic order $d$ and $m$ normalized inputs $u_i$, the target is one common sign word $z$ with $\max_i\|A(u_i\odot z)\|_\infty\le\lambda=\sqrt{2\ln(4md)}$ in deterministic $\widetilde O(md)$ work, including setup. A probe bound counts scalar entries with free computation between reads. A charged bound includes arithmetic in the project's exact-real model.

robbiemu selected this follow-up to ChatGPT 6.3 Pro's assessment of d8480a8f. Pro proposed counting unresolved outputs, asking for 99% of exact sums, testing common acceptable moves, and revising the accuracy and sparse-input bounds. The [previous round](hs-lift.md) records robbiemu's Long and Zebra connections and ChatGPT 6.3 Astra's side-chat proposals. The results and fresh reviews below distinguish those inputs from the project derivations.

## How many sums must be right?

**The 99% relaxation has the same near-linear probe feasibility as exact row sums.** Even a reporter that gives one guess per row, with a fixed positive fraction within $n^{1/2-\epsilon}$ for fixed $0<\epsilon\le1/2$, would suffice. Here $n$ is its order and the guaranteed fraction is fixed independently of $n$. The reporter need not identify which guesses are right. The reporter can even choose the signs on a prescribed half, provided it returns that word and predicts its product. The equivalences are deterministic, across polynomially enlarged dyadic orders. Extracting the answers can require exhaustive computation.

The [one-call construction](../artifacts/hs-safe/scatter.md) mixes independent smaller tables. Each group of tables repeats its output positions according to a different public partition. If many private tables retain ambiguity, most output positions depend on many independent changes. A fixed collection of guesses then fails on some completion. As a small illustration, choose one pair from each of the partitions $12|34$ and $13|24$. They always cover three positions. With identical partitions they can cover just two. Crossing the partitions prevents hiding all the changes in the same erasures.

|Task|What follows **if** exact sums require $\Omega(t^{3/2})$ probes, up to logarithms|
|---|---:|
|Any constant positive fraction of exact sums, omissions named|$n^{4/3}$|
|Any constant positive fraction correct to constant error, hits unmarked|$n^{4/3}$|
|One sharp mask on a prescribed half, no product report|$d^{5/4}$|

The [mask argument](../artifacts/hs-safe/align.md) moves the unresolved rows of each private table into a common prefix before another pass on a fixed integer target. It transfers a lower exponent $1+\delta$ to $1+\delta/2$ without a separate erasure hypothesis. For $0<\delta\le1/2$, [partial reporting](../artifacts/hs-safe/scale.md#matching-the-named-transfer-through-exponent-three-halves) inherits $1+\delta/(2-\delta)$ at constant error. These transfers apply along corresponding hard widths. **We do not have the premise.** The [unconditional bound](../artifacts/hs-safe/report.md) for the stated power tolerance is $\Omega(n\log^2 n/\log\log n)$, still consistent with near-linear work.

## A charged algorithm from the lower-bound question

Suppose $y$ estimates $A\mathbf1$ and $v$ estimates $A^\top y$ on that very same $y$. Each has at most $K$ errors at unknown positions under the [integer conventions](../artifacts/hs-safe/repair.md). For known $K$ with $1\le K$ and $4K^2\le d$, [repair](../artifacts/hs-safe/path.md) costs $\widetilde O(dK)$ **including finding the errors**. A full column both advances a prediction and checks the second estimate. Testing against a logarithmic number of earlier weight distributions limits their motion. This pays for rejected columns over an entire stage. After a corrupt column the search must allow a change of magnitude level. Every candidate at the old level might be corrupt.

The two estimates still cost something to obtain. At $K=\sqrt d$, even the apparent agreement $y=\sqrt d\,\mathbf1$, $v=d\mathbf1$ leaves [exactly the regular versus square-switch ambiguity](../artifacts/hs-safe/square.md) at powers of four. This boundary concerns what the estimates alone imply.

**No estimates needed for sparse outputs.** For any real $w$, [compute $Aw$ exactly](../artifacts/hs-safe/output.md) in deterministic charged work
$$
                    \widetilde O\big(d(1+|\operatorname{supp}(Aw)|)\big).
$$
No locations or count are supplied. Initially $g=dw=A^\top(Aw)$. After finding a row coefficient, subtract that coefficient times its row. The observable $\|g\|_2/\sqrt d$ is exactly the norm of what remains. For Walsh order eight and $w=3r_2+r_5$ the two coefficients are 24 and 8. Removing 24 leaves $8r_5$, so the algorithm still knows it must search. The cost proof sums over scales even for arbitrarily small nonzero coefficients.

A [second algorithm](../artifacts/hs-safe/mixed.md) handles some dense outputs in near-linear charged work. Given $w$, it finds a decomposition $w=A^\top x+e$ and computes $Aw$ when $x,e$ each have polylogarithmic support, with both unknown. For row sums one row of ones apart from one minus suffices, although every row sum is nonzero at $d>2$. A counting argument excludes most column signings from this promise. And by Parseval, every successful signed unit input has **at least** $d/\lambda^2$ nonzero outputs. Pricing every nonzero does little to certify a typical winner.

## Find an acceptable move

Given survivors $\mathcal C$ and proposals $a$, use the **worst increase** $\min_a\max_{A\in\mathcal C}\Delta_A(a)$. Stop once it fits the public allowance. In the [order-16 promise game](../artifacts/hs-safe/steps.md), one input flat on twelve active sites and zero on four gives these worst-case additional probe costs.

|Decision or policy|Reads|
|---|---:|
|Any acceptable move|2|
|Any acceptable move with reads restricted to active sites|4|
|Within tolerance of each table's best move|4|
|A common final mask|6|
|Greedy minimization of the worse child's value with the specified ties|10|

The two optimal reads are outside the support. They reveal a six-site parity that certifies a third proposal even while the preferred sign at site zero remains uncertain. The game uses a singleton variant of the walk. For the [smooth walk itself](../artifacts/hs-safe/rechoose.md), with loose factor $B=L^2$ and the larger integer cap, one attainable three-input history after $6d-5$ paid entries takes **zero** further probes if we may choose the direction and orientation together. Orienting a particular legal direction, nearly optimizing, or finishing with a common mask each requires at least linear additional probes. This is a saving at a particular state. We have no bound forcing or repeating it.

Two sufficient problems now give different ways to pursue that saving.

* [One fixed smooth weight](../artifacts/hs-safe/offset.md) with loose peak factor $L=\lceil\ln(128d^2)\rceil$ can use relative slack $1/(L^6g^2)$ for $g=\lceil\log_2 L\rceil$ at the larger integer cap. The smaller rational-phase version uses $\sqrt{nd}\,L^{3000}$ and $1/(L^7g^3)$ for $n$ integer inputs. The [early quadratic proxy](../artifacts/hs-safe/assessment.md) needs legal directions and the original small steps.
* [One sum of positive parts](../artifacts/hs-safe/construct.md) can commit a block. On the stated integer packets with $n$ inputs and fair-sign expected cost at most $nd^4$, return any common word costing at most $(1+L^{-6})nd^4$. A charged near-linear solver would suffice for sharp HS. Even [one free sign](../artifacts/hs-safe/single.md) on **general promised instances** is equivalent in near-linear probes to exact row sums for any fixed factor in $[1,2)$. That construction need not occur in packets produced by the walk.

## Why two conflicting tables are too few

On the [first actual block](../artifacts/hs-safe/first.md) of one fully flat input, pay just the anchor column and fix $k$ more positions to sign. Write $k_*=\sqrt d\ln d/(2\lambda)$. Through $k+1\le k_*$ every word passes. For $k\ge(1+\gamma)k_*$ with fixed $\gamma>0$, up to the balanced size $\lfloor d/(8L^5)\rfloor$, the surviving tables collectively rule out every word. This can persist along an adaptive path through $d/2$ more reads.

**How many tables does it take to witness the conflict?** For the balanced block the smallest such family along that path has size
$$
                    \exp((1+o(1))L^6).
$$
A small family always shares some acceptable word. Almost every random word works on any one table, by concentration of the aggregate excess outside a box. The upper bound uses a common random column signing in untouched groups of rows. A rare large correlation then repeats across enough rows to break the budget. This count measures how many alternatives a witness requires. The query cost is a separate question.

Separately, any acceptable word on the prescribed balanced block must have raw peak at most $\lambda\sqrt d+1$ on its signed indicator. The [mass bound](../artifacts/hs-safe/mass.md) now applies to a **reached packet**. Even this first choice costs $\Omega(d\log^2d/\log\log d)$ worst-case deterministic probes. Near-linear probes for this choice at all sufficiently large dyadic widths would give near-linear probes for exact bounded integer products across dyadic orders.

If the selector may [choose the positions as well as the signs](../artifacts/hs-safe/free.md), the same leading list size persists on a path through $d/2$ additional reads. A pair of independently signed halves leaves one unobserved row with independent random entries except at the anchor and its partner. The proof gives a linear probe obstruction in this case. The stronger prescribed-set transfer has a gap when the selector chooses the sites.

## Boundaries and next investigation

* Two dense flat inputs differing on about $d^{3/4}$ signs inherit the [dimension-wide lower bound](../artifacts/hs-safe/mass.md) from their sparse difference. The [flat polynomial lower bound](../artifacts/hs-safe/flat.md) requires a restriction to polylogarithmically many adaptive whole lines followed by **one** simultaneous batch. Neither gives a super-near-linear lower bound with unrestricted adaptivity.
* The promising [nearly orthogonal adversary](../artifacts/hs-safe/barrier.md) fails the exact sign Hadamard equations. The [identification tree](../artifacts/hs-safe/assessment.md#fewer-batches-at-the-older-probe-budget) uses $O(\log\log d)$ batches at $O(d^2\log\log d/\log d)$ probes with free computation, conditional on the prior counting inputs including Blackthorn.
* The evidence favors neither resolution. On the negative side any partial reporter is already a strong target, but the lower bound stays within logarithmic overhead. On the positive side the cost now responds to the actual output, but the diffuse part can dominate.

**Next test.** Keep the balanced first block size. Let the selector choose its positions after seeing the transcript. Does cheap deterministic selection of both positions and signs still force cheap exact row sums in probes? In the [realignment construction](../artifacts/hs-safe/align.md), record which private columns each successful word touched. Try to cover the digits of a fixed product by successive public permutations while allowing the solver to change its support after each pass. A solver that can keep avoiding the required digits defeats that particular reduction. In parallel test whether the freedom to choose the block permits [charging the rows with large contributions](../artifacts/hs-safe/path.md) while certifying the diffuse remainder collectively. Any common certificate must work on the whole family. A pair of opposed preferences will miss the obstruction.

**Follow-up completed.** On the [visible layouts](../records/d4249795-c84e-4949-a690-5bff5799e305.md), copying one row per chosen block can avoid the intended product even without public padding. The [independent check](../records/fbf8d9c8-3f6b-4f84-9de2-5120b871b2aa.md) confirms the probe guarantee under the stated block-size and layout assumptions. The [hidden partition test](../records/d88ae8ed-f440-4a4f-8514-4027df8d075b.md) also gives a linear-work first step when row addresses stay aligned.

## Evidence by question

All results are partial relative to the HS criterion.

### Reporting and amplification

|Result and proof|Independent check|
|---|---|
|[Realigning unknown rows strengthens amplification, even for exact products](../records/8f30139a-1a95-45c9-85bd-102c85d3e8a1.md)|[Review](../records/3146c398-f5be-4a6c-b892-9b821d4fbd1a.md)|
|[Near-linear feasibility is the same for noisy partial reports and all exact row sums](../records/65788729-44ab-4b1e-a7ce-a27f3813570a.md)|[Review](../records/10761f80-218c-4120-86a3-2093f8308425.md)|
|[Signed reporting depends on the smaller of the active and missing supports](../records/1e9a08fd-84a5-4799-91fe-3b67d78a9364.md)|[Review](../records/57a38fd7-40c0-432b-bb17-479ce1fcfa25.md)|
|[Unmarked and named reporting have the same hardness transfer through exponent three halves](../records/51016f80-434c-49af-83f8-df9ee2801527.md)|[Review](../records/42e7e717-de40-47d4-bdc2-1c98a7a9b59b.md)|
|[The batch improvement and partial subset parity test have different assumptions](../records/db3f60d0-82a9-4b2f-99df-0c701969378a.md)|[Review](../records/348ad3a5-5686-44a7-b904-eafd4bbc0d03.md)|
|[Nearly orthogonal tables can be hard at a genuine center, but the same placements obstruct exact completion](../records/76cdc9d2-6065-412c-9db5-8a152cd5c0bc.md)|[Review](../records/65065f58-ab9e-4bb3-9a51-7faed1b9a805.md)|

### Computing the action

|Result and proof|Independent check|
|---|---|
|[Two imperfect replies suffice to locate and correct hidden row errors](../records/5d1aaf27-caae-4b81-8dd1-68f791b51a66.md)|[Review](../records/422b28f9-43b3-46f0-b606-76fabe854d0b.md)|
|[Reusing rejected columns brings repair down to near-linear work per error](../records/073863f9-cdfd-4599-b06a-6ce718f02e39.md)|[Review](../records/a52e8463-4fff-4c2b-a280-cecdda2df318.md)|
|[An exact real product in near-linear work per nonzero output, without its support](../records/344ea1ff-5439-4548-b09e-d75928b4f048.md)|[Review](../records/65952491-b57e-4add-8da6-0466fb999bb9.md)|
|[Short unknown combinations of rows with sparse errors allow even dense products](../records/23ae2fc5-1f36-45b4-b588-a226d87097ee.md)|[Review](../records/f2db565b-b92e-4fda-94d4-826296c753b0.md)|

### Choosing a step

|Result and proof|Independent check|
|---|---|
|[Two off-support reads can certify a common move](../records/b16eedc2-55f8-4e63-9cd2-76a63c5a1937.md)|[Review](../records/1aa2163c-c84a-4be3-81fb-a37538e152a6.md)|
|[A paid row weakens the smooth request and exposes the cost of fixing a direction](../records/afc66f39-05f3-44ca-a6c3-54b1e703e609.md)|[Review](../records/550479cb-7bcb-42f2-8f6c-32e956610eb2.md)|
|[One relative energy test can encode exact products arbitrarily close to its automatic threshold](../records/6ce36124-3ad1-4d1c-9bcc-1d5c64b5fcf3.md)|[Review](../records/e123bbec-bfb9-4c74-af4d-019495ab5512.md)|
|[One sum of positive parts suffices for a whole block, and one free sign can encode exact sums](../records/dbdca4ed-f081-4621-8abb-ba0d4f097ae1.md)|[Review](../records/4b3738ac-ea45-448e-89fa-91f8e8e22369.md)|
|[How many completions can rule out every signing of the first flat block?](../records/ffec1617-a3e4-419c-9292-061dcdd92742.md)|[Review](../records/2375203e-af7a-4a6b-8fc2-65be98ad08c2.md)|
|[Choosing the first sites as well as their signs leaves the same size conflict](../records/f1b01e0c-b638-4d4d-9a52-0473ab0cbde2.md)|[Review](../records/97a6472d-2367-45b4-a5f3-04903d7d9634.md)|

### Input dependence and restrictions on probes

|Result and proof|Independent check|
|---|---|
|[Large total mass and small filler energy force dimension-wide probe costs](../records/4a7fa9ba-6b32-4ebb-a871-49c386bd6144.md)|[Review](../records/ac027ec4-e4ab-4a87-bc95-cf19b05013cf.md)|
|[Per-input orderings pay for a shared mask and separate the cost of independent-entry certificates](../records/4ba9a27d-d7d4-4a2c-95f8-aef66cf85a03.md)|[Review](../records/51f05c0c-d784-4dcc-b897-134a2abe0726.md)|
|[No reads or over half a line, and a sharp five-row threshold for a dense tail](../records/65225ee9-e64e-4d64-893f-33dd9617b928.md)|[Review](../records/1e3e3f55-04ce-4fb3-89d7-9ac216eb77f9.md)|
|[A flat input costs a polynomial extra factor after whole lines and one batch](../records/6b7f21b1-dd6c-48be-bb26-afb40b06c9a0.md)|[Review](../records/c08f81f8-6706-45b2-b9b7-4905260c47ed.md)|

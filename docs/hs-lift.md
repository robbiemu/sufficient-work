# Which correlations suffice for a sign mask?

[HS criterion](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Prior flag question](hs-flags.md#what-to-ask-next) · [Proposals and attribution](../records/e7152c5a-4814-4775-b768-8817ad986dd6.md) · [Replay and handoff](../records/edbc78ed-bef3-41b2-a3ad-e49135f84ea4.md)

**Research direction.** robbiemu proposed connecting Long’s endomorphism approach to HS and adapting Zebra’s selective use of computation to signing. ChatGPT 6.3 Astra assessed both ideas in a side chat and wrote the proposals robbiemu shared, including the random-sign argument and the experiment comparing signing with reconstruction.

**Unrestricted HS is open.** At dyadic order $d$, let $A$ be a supplied raw sign Hadamard, $H=A/\sqrt d$, and $u_i$ each normalized nonzero input in a bank of size $m$. We must deterministically find one sign mask $s$ with
$$
                 \max_{i,p}|(A(u_i\odot s))_p|\le\sqrt{2\ln(4md)}
$$
in $\widetilde O(md)$ work including setup and access. Three results change the search.

1. **A sufficient task on the original table.** Loose peaks and one weighted energy bound on integer inputs suffice. The solver would only have to return signs.
2. **A structured supply of candidates.** For any fixed bank of at most $d$ arbitrary real inputs a random mask with a prescribed Walsh peak meets the sharp supplied-table peaks with probability tending to one. One prescribed quadratic score can simultaneously be at most its trace with constant probability.
3. **An obstruction to reading information back out.** On the actual first flat signing request, the two opposite group promises of the earlier identification test can have the very same complete, error-free answer under the encodings below. Ordering the flags can be much harder than selecting a mask.

## One weighted energy

In the [fixed-weight theorem](../artifacts/hs-lift/smooth.md) use at most $d$ integer vectors $x_i$ with entry magnitudes at most $d^{16}$. Put $Y_i=A(x_i\odot s)$. Use $B=L^b$, $L=\lceil\ln(128d^2)\rceil$, fixed integer $b\ge1$ and $\eta=L^{-300(b+1)}$. With $T$ the least power of two at least $d^2$, let $K(a)$ be the low bit of $\lfloor(|a|+T/4)/(T/2)\rfloor$. Ask for
$$
 \|Y_i\|_\infty\le B\|x_i\|_2,\qquad
 \sum_{i,p} K((Ax_i)_p)\big[Y_{ip}^2-(1+\eta)\|x_i\|_2^2\big]\le0 .
$$
The bit uses the product before signing. The square uses the **same input** after signing. A deterministic near-linear solver would give sharp real-bank HS at the same order without a separate product assumption. The integer's size encodes the proposed direction and its residue encodes the row weight. One use produces directions. A second compares two candidate steps using only $s_0s_1$. A fixed smooth function independent of order also works.

For raw Walsh of order four and $x=(19,-14,0,0)$ the unsigned magnitudes are 5 and 33. With $T=16$ the bit selects 5, precisely the rows with equal first two entries. The signed square minus $\|x\|_2^2$ on them, before slack, is $-532s_0s_1$. Changing $-14$ to $18$ leaves the bit selection intact but changes this excess to $684s_0s_1$. Ordinary parity cannot do it. All rows have the same parity so orthogonality makes the total condition automatic.

## What the correlation lift buys

For a raw row $r$, uniform independent signs $\varepsilon$, $S=r^\top\varepsilon$ and $j\ne k$, the [proposed identity and its extension](../records/48670a4d-1e1e-434e-9382-9ed524a2e13a.md) give
$$
 \mathbb E[\varepsilon_j\varepsilon_k F(S)]
   =r_jr_k\,\frac{\mathbb E[(S^2-d)F(S)]}{d(d-1)}.
$$
Taking $F(S)=S^2/d$ gives $2r_jr_k/d$. An absolute threshold can retain a signal under this sampling law. A first reply is the physical word of threshold bits for an initial trial. The solver may use **any** legal witness and flag choices, even with zero extra errors. That distinction changes the answer.

* On one [initial flat packet](../artifacts/hs-lift/marginals.md) even the marginals of every physical register can coincide with one extra wrong bit. With **zero** extra errors, table-dependent laws agree on [all moments](../artifacts/hs-lift/rate.md) through $c\sqrt{\ln d/\ln\ln d}$ for small $c>0$. Thus no single polynomial threshold through that degree can force opposite answers.
* Even a decoder of the whole word can fail. In the [two-group experiment](../artifacts/hs-lift/nested.md), at near-linear charge it needs $\Omega(\ln\ln t)$ batches for private order $t$, including access to bounded products. This covers the specified one-cell and sparse two-table encodings. The [two-slot version](../artifacts/hs-lift/combined.md) hides labelled equality through a growing number of batches on separately affine constructions even granting sharp masks, bounded integer products before and after signing, and one extra energy inequality with weights from unsigned products and inverse-polylogarithmic slack. These are limits on identification reductions. They give no super-near-linear bound for HS.
* On [one promised family](../artifacts/hs-lift/selection.md), four raw entries select the sharp mask and three cannot. Producing ordered test flags costs $(1-o(1))d\log_2 d$ probes. Decoding from an unordered reply is fast on this family. The [degree needed](../artifacts/hs-lift/rank.md) for permutation-invariant flag statistics there is $\Theta(\ln d/\ln\ln d)$ on the enlarged bank, with unrestricted computation.
* For a different observer making polylogarithmically many adaptive polynomial comparisons of **raw entries**, [degree $\Theta(\log d)$](../artifacts/hs-lift/adaptive.md) is needed and sufficient on one flat input. Granting [aggregate comparisons](../artifacts/hs-lift/depth.md) for free omits the central computational expense. Requesting row-product averages individually can cost [quadratically many](../artifacts/hs-lift/parity.md) even on a Walsh family.

There is no single degree threshold independent of the observation and its cost.

## Where the policies diverged

The [experiment](../artifacts/hs-lift/learning.md) trained two observation policies on the same hidden tables with different objectives. An exact certificate always decided when to stop. These are sums of worst-case depths over 96 held-out games at width 16, with exhaustive computation allowed. Smaller is better.

|Probe rule|Identify the table|Find a guaranteed mask|
|---|---:|---:|
|Optimal decision tree per objective|1,160|255|
|Trained for identification|1,163|362|
|Trained for signing|1,162|302|

Changing the stopping rule accounts for most of the saving. With the signing stop fixed, the signing policy won 43 games, tied 50 and lost three. Retraining without the hand-specified fourth-order feature gave 311. Both policies missed a game where the only optimal read had zero input weight.

That failure suggested an [unrestricted completion example](../artifacts/hs-lift/parallel.md). After a realizable $O(d\log d)$ transcript, **one** read outside the support selects a valid mask on all completions. Confining subsequent reads to the support costs at least $d/128$. This is a separation after the same transcript. We have no argument forcing a general algorithm to encounter it.

At width 1,024 with [512 public Walsh pairs](../artifacts/hs-lift/scale.md), the flat input needs zero further reads. For one active member per pair, 444 are necessary and 464 suffice with free computation. The [460-read examples](../records/ef7af823-9336-43d0-8398-cab972a5941a.md) cover two specific prefixes only. For $n$ pairs a power of four, the asymptotic worst-case saving relative to reading all orientations is now
$$
                 \sqrt{2n\ln(8n)}-\sqrt n+o(\sqrt n).
$$
Every assignment on the read set works, and we can fix the omitted set in advance. This is a deterministic probe statement with unrestricted search. Fast verified search here is randomized.

## From paired columns to general banks

The learned signing order filled affine flats. To test whether this geometry mattered, we randomized the binary coordinates $(x,y)$ of the labels and used a sign word
$$
                    q(x,y)=\epsilon_y(-1)^{x\cdot\pi(y)}
$$
with a balanced frequency map. A fixed split can fail for all seeds against suitable general tests, which need not form a Hadamard bank. The [random split](../artifacts/hs-lift/bent.md) controls large Fourier coefficients. For [arbitrary inputs](../artifacts/hs-lift/mixed.md), large original coordinates instead concentrate on rows of the same assignment array. Accounting for both together costs just the original squared norm.

For sufficiently large dyadic $d$, the [short generator](../artifacts/hs-lift/short.md) uses $O(\log^4 d)$ random bits and $\widetilde O(d)$ work. It never reads the supplied table. Every seed gives raw Walsh peak $2^{\lceil(\log_2 d)/2\rceil}$, optimal at powers of four. For each list of $d\le J\le d^2$ fixed real tests of norm at most one the probability that any absolute response exceeds $\sqrt{2\ln(4J)}$ tends to zero. With constant joint probability it also meets **one** fixed real score $q^\top Zq\le\operatorname{tr} Z$ at [even](../artifacts/hs-lift/score.md) and [odd](../artifacts/hs-lift/odd.md) binary widths. Two separate scores $2q_0q_1$ and $-2q_0q_1$ can already conflict.

For example set $J=md$ and use each normalized input times each raw row. Put $a_{ip}=x_i\odot A_{p,:}$ for the integer inputs and take
$$
              Z=\sum_{i,p} K((Ax_i)_p)\,a_{ip}a_{ip}^\top .
$$
The trace is exactly the fair-sign baseline $\sum_{i,p}K((Ax_i)_p)\|x_i\|^2\ge0$. Here $\sqrt{2\ln(4md)}\le B$ and a zero input gives zero tests. Thus this law hits the sufficient task with even sharper peaks and zero energy slack for large orders. The matrix $Z$ is used to prove the statement. Forming it would hide the cost we are trying to avoid. Independent signs also yield useful random directions. Here the new control is the combination of seed length, sharp tests, the prescribed Walsh peak and one score at most the independent fair-sign mean. The short shuffle need not preserve exact pairwise unbiasedness.

## What to ask next

Start with the two-coordinate comparison in the [fixed-weight walk](../artifacts/hs-lift/smooth.md#two-uses-in-the-walk). For the actual two candidate states, can scattered scalar observations certify **which proposal to keep** to the required additive tolerance, without determining either absolute potential? Give a bound on all completions of the transcript. Test first on the [paired private embeddings](../artifacts/hs-lift/combined.md). If the two permitted comparisons still disagree across surviving completions, retain those examples and charge the next reads. Require the states to share a reachable history and the opposing gaps to exceed the permitted tolerance. Arbitrary external scores can encode irrelevant distinctions.

In parallel try selecting the generator's split and shuffle from observations, keeping the freedom to discard all but one direction. The [conditional seed obstruction](../artifacts/hs-lift/seed.md#what-the-intermediate-guarantees-imply) is a reason to test any proposed intermediate invariant against identification early. It concerns a specific linear seed path. The present generator does not supply a cheap comparison or a proof of avoiding that difficulty.

The balance of evidence still does not favor either settlement. The positive route has a smaller target and a large supply of successful seeds. On the negative route, none of the identification obstructions is a super-near-linear lower bound for a mask or a necessary product.

## Evidence by question

Each result links the proof and pins its inputs. Its review records what the independent checks established. All results are partial relative to HS.

### Signing and the generator

|Result and evidence|Independent check|
|---|---|
|[One fixed weight on the original table can support both uses of the walk](../records/bd56bc22-8dad-4681-93b5-76af726f8157.md)|[Review](../records/21da087c-d849-454b-8694-d738d6e0affa.md)|
|[A loose mask with one unsigned magnitude-band energy bound suffices for charged HS](../records/cced2b3d-449d-48c6-9406-835d9eb2116c.md)|[Review](../records/7ba2a00b-e438-4d8a-9109-8dc36657470d.md)|
|[A polylogarithmic random seed for sharp tests, one score and a fixed Walsh peak](../records/051e5d80-8c5d-470b-8ae0-2db3d70a7504.md)|[Review](../records/a0050632-5025-4a07-911b-eed14c7b999c.md)|
|[A random split serves arbitrary real banks at the sharp threshold](../records/d20ab41b-7f78-4dcb-bc9c-bf436292c85c.md)|[Review](../records/227c5f28-59ff-4eb8-a422-f95eda4cb273.md)|
|[Optimal Walsh peak and one prescribed quadratic score at its trace](../records/4b4dd908-e2a8-4fbf-8694-a0de3e5a90d7.md)|[Review](../records/90798315-64ff-4fa6-99a4-228fc0141612.md)|
|[One quadratic score at every large dyadic order](../records/a1bb266f-fed1-4f02-b236-006df6e25a3b.md)|[Review](../records/5ac1b499-20b9-4f7c-b27f-f11bb3ba5a0e.md)|
|[Sharp diffuse peaks and the worst-case saving on paired Walsh columns](../records/ef7af823-9336-43d0-8398-cab972a5941a.md)|[Review](../records/554417c9-7318-4a5a-b348-158906ae24d3.md)|

### Policies and probe choices

|Result and evidence|Independent check|
|---|---|
|[Two learned observation orders tested against exact signing decisions](../records/6aea2a4f-6628-467a-9dbb-0d29498d9664.md)|[Review](../records/994e3ce3-f693-4f9a-a9e7-c4f841816e32.md)|
|[One off-support entry or linearly many on-support entries at the same transcript](../records/8979dab3-b9df-4605-b1f5-0cb87b5373a2.md)|[Review](../records/338da4c6-31cd-4a5f-8c8b-cb87a0af2013.md)|
|[Four scalar probes select the mask when ordering the same flags costs almost d log d](../records/92dd546b-c0cd-4b22-9078-d6d2274dc4c6.md)|[Review](../records/9fd263ad-f34a-4a7b-99dd-300731d46825.md)|
|[The least invariant observation degree for selection can be log d divided by log log d](../records/ee509376-d9b4-450b-aa5e-9361fc3020de.md)|[Review](../records/5de58bb5-34f4-4596-9d10-e93051952e74.md)|
|[The first flags can require almost all row labels even when HS needs none](../records/ba61ad30-84ed-465a-b00f-a051db573674.md)|[Review](../records/40c8bf07-5cb4-498f-aa28-6e8399dffcd9.md)|
|[A fixed mask’s eligibility can be decoded without the order of the rows](../records/fc800aab-9606-4a80-a948-cd2e69c140b3.md)|[Review](../records/f7ed93f6-92e9-4639-ad0d-193fe2158dda.md)|
|[How many orders of invariant flag statistics can agree?](../records/51e495dc-31dc-4a0b-af01-2df6fe853698.md)|[Review](../records/8d0c396d-244c-4771-9b9e-6bdc25ae8240.md)|
|[A linked bank forces a quadratic flag decision invisible to affine comparisons](../records/079e6f38-d0c1-41aa-9097-6837927d0376.md)|[Review](../records/5a84eae0-0271-4621-aaa8-245414843492.md)|

### Information in the first trial

|Result and evidence|Independent check|
|---|---|
|[The first flat call can hide population counts and cubic correlations](../records/48670a4d-1e1e-434e-9382-9ed524a2e13a.md)|[Review](../records/d29bfc1b-3572-4e5e-a0a8-ced6a5799979.md)|
|[A growing order of matching moments without any wrong bits](../records/7bac5faa-83b7-451a-a62b-6020f8c4ed2d.md)|[Review](../records/726a90d2-b956-4e2e-bbca-0c168a4d5f8f.md)|
|[Many adaptive linear comparisons on a noisy first reply can be eliminated](../records/982f1f5e-2644-4ce3-93cd-bcb46b041d37.md)|[Review](../records/49c8291b-1b7e-40c3-94e0-19a2dcd8c6a3.md)|
|[Choosing new low-degree flag products after earlier comparisons](../records/f129cef7-d210-428b-a4b3-3af6517bd031.md)|[Review](../records/ad79af5a-c33b-44e5-a7dd-cb699d3c366f.md)|
|[A first flag reply constrains a direction and reveals a sublinear share of hidden signs](../records/1ca1c64a-d7b3-4270-91cb-7864ec131f2e.md)|[Review](../records/1933b2ee-8ee1-46e9-be6d-288d2524ebe4.md)|
|[A common answer after omitting any prescribed small group of test rows](../records/3e731f43-d644-47e5-b70e-3eb1d753a731.md)|[Review](../records/72977daa-530e-4bbc-a26d-a00a6a22c0bf.md)|
|[Whole first replies shared by two supplied transforms without bit errors](../records/1c0df071-7713-4dac-8c61-37adf90a443e.md)|[Review](../records/4bb99390-f123-42f6-a46e-904c5a325954.md)|
|[A determinant sign law controls the inverse action on flat directions](../records/90eab569-f39a-471d-82fd-205d9511b115.md)|[Review](../records/fbb90a71-1a69-4760-8c27-d2562a25d4d3.md)|
|[A spectral test for a common response using a skew-symmetric transform](../records/36a836db-6fa2-4eb2-9335-21f3d609740d.md)|[Review](../records/96f98beb-d33c-42e0-a8e5-f93119e6083e.md)|

### Adaptive encodings and equality

|Result and evidence|Independent check|
|---|---|
|[Opposite private groups can give the same complete first reply](../records/adf87f72-207d-496c-9362-92fe21697729.md)|[Review](../records/73b04ec0-7047-4a65-afb7-7d8d213510a7.md)|
|[The group comparison still fails with interacting private reads](../records/a0695379-9ae3-434b-9b7c-d8f0b2aafde0.md)|[Review](../records/9bc4e402-c432-4c90-a7b9-2eb014712f7b.md)|
|[Hiding which group differs through adaptive encodings and complete first replies](../records/00a07aef-5e61-4ef3-8585-c5a79a3fda96.md)|[Review](../records/f0cb1c76-01f7-4bbd-bd0a-3b8b0a9d19cf.md)|
|[One switch hides equality even with band masks and both product lists](../records/ae8c48a8-5de5-45b6-90cf-0e8e2813d75c.md)|[Review](../records/b0b5a73b-5473-4067-af87-0855070ace32.md)|
|[Even sharp masks with products can leave a smaller private table hidden](../records/ecfe785b-16b4-42ab-b70f-6c7314f5e0f4.md)|[Review](../records/d697bfbb-4f15-4e07-8549-4da1e7fa3efe.md)|
|[Combining sharp masks, unsigned weights, bounded products and first replies](../records/fc8128c7-576c-496c-8d83-550cdad7cdce.md)|[Review](../records/50c09f06-cb68-4dac-b57e-ecc95644263e.md)|

### Observing correlations

|Result and evidence|Independent check|
|---|---|
|[Quartics identify row lines but individual averages cost quadratic queries to sign](../records/42c6e0a3-ca09-40f4-83e0-23b355192fe0.md)|[Review](../records/32549386-ad3c-45a0-8ff2-184a3eb19d6c.md)|
|[The comparison degree needed for polylogarithmic signing depth is logarithmic](../records/2996ab27-5f66-4b9e-a575-52c190294cae.md)|[Review](../records/199cb5c8-c3e8-494d-b9cf-4f3ce1774feb.md)|
|[Sharp signing in almost logarithmically many comparisons of row correlations](../records/ff9cf4c1-acb0-4f1c-833d-50039c39f0df.md)|[Review](../records/8bb4e9a6-3e55-496d-9f94-56c2f6373762.md)|
|[Passing and failing masks with exactly matching logarithmic independence](../records/5bd00742-42eb-4875-97d1-23aee9d1085a.md)|[Review](../records/e43fa029-1219-401b-ac82-dc4898245839.md)|

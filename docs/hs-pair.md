# HS · When two flat inputs share one mask

[Question](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Previous checkpoint](hs-safe.md) · [Research plan and supplied evidence](../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md) · [Resumption record](../records/8b7a68c8-34b2-4fd9-afc8-c97ccf86b2cb.md)

**Unrestricted HS is open.** One sharp shared mask completes the task. For a raw sign Hadamard $A$ of dyadic order $d$ and $m$ unit inputs (zero inputs give no constraint), the raw peak bound is $\lambda=\sqrt{2\ln(4md)}$. The project asks for deterministic $\widetilde O(md)$ work including access and setup. A **probe** result below counts scalar reads and allows free computation, including exhaustive search. A **charged** result counts work in the project's [exact-real model](../artifacts/kh-sprint-2026-12-19/h1/scan.md#statement).

robbiemu selected the follow-up on removing assumptions and supplied two independent assessments. *HS-safe-assessment* proposed completing the hidden-column signing. *HS-four-directions* proposed the real-bank and hidden-axis extensions, the comparison of two flat inputs, the near-equal levels test and a shorter group hint. The opening record identifies both texts and three supplied replays by digest. Individual results distinguish those leads, subsequent derivations, implementation and independent checks. The mathematical reviews used separate GPT-6.3 Astra contexts. These are research arguments and finite checks, without Lean formalization.

## The two-input test

In the aligned family a physical column belongs to one of $B$ blocks of width $t$. Each row restricts to a private Hadamard row in each block with its sign given by the outer Walsh factor, up to overall row signs. All private tables may be unrelated. Take two flat, orthogonal inputs. They disagree on half the sites.

| Where the disagreements occur | Deterministic conclusion |
| --- | --- |
| Entire public blocks | $O(d)$ probes suffice by copying. |
| A minority of $\lfloor t^\alpha\rfloor$ sites in each block, $0<\alpha<1/2$, with majorities reversed in half the blocks | [Near-linear probes are equivalent to near-linear exact row sums on arbitrary supplied tables](../artifacts/hs-pair/profile.md). |
| Half of each block | The same **necessary** condition. The converse holds [near a low-rank squared profile](../artifacts/hs-pair/balanced.md). Unrestricted profiles remain open. |

Here $B$ is the least dyadic at least $t\log_2^6(2t)$ and $d=Bt$. Each of the latter two placements needs $\Omega(d\log^2d/\log\log d)$ probes. This still permits near-linear work. Even [one strictly positive input with two increasingly close levels](../artifacts/hs-pair/levels.md) can give equivalence at its specified widths.

**Equal margins do not explain the cost.** In the [three-stage family](../artifacts/hs-pair/degree.md), each block has indices $v,j$ of lengths $r,n$ and relative input signs $c_j(-1)^{f(v)}$. Keep $c$ and $f$ balanced. Every row and column of that sign pattern is balanced and the column Gram is always $rcc^\top$. A binary affine $f$ permits $O(Bn^2)$ reads and near-linear charged signing. If the bitwise XOR of its negative addresses is nonzero, cheap signing implies cheap row sums in probes. A fraction $1-(1+o(1))/r$ of balanced patterns satisfy this test.

For example at eight addresses the low bit is negative on $1,3,5,7$, with XOR zero. Swapping addresses 0 and 1 gives $0,3,5,7$, with XOR one. This illustrates the parity test. At the theorem's large widths that same swap changes just $2/r$ of the input and gives **both directions** of the row-sum equivalence. A [rank-two variant](../artifacts/hs-pair/swap.md) changes $1/r$. The distinction uses a fixed layout. In the unrestricted family a column permutation can absorb either placement.

## How much structure is needed?

* [Complete flat signing](../artifacts/hs-pair/finish.md) works through every required prefix under the stated aligned size condition, even with permuted columns. The cost is $O(d\log d)$ charged. At order 256 different outer wiring for one inner row leaves the same 1,938 reads and the same mask in the proxy replay. The raw peak changes from 36 to 60 against a threshold of 59.573.
* [Real banks](../artifacts/hs-pair/bank.md) can have arbitrary amplitudes and different exceptions per input. With $s$ exceptions per input per block to a common sign pattern times its own scalar, the charged bound is $\widetilde O(md(1+s)+\min(dt,mt^3))$. With both signed axes hidden, [large contained affine sets](../artifacts/hs-pair/affine.md) in the private columns, even with [polylogarithmically many unknown exceptions](../artifacts/hs-pair/repair.md) per block, give charged $\widetilde O(md)$ for arbitrary real banks. The order-32 example and its powers preclude inferring that promise from orthogonality.
* [Matched rectangles](../artifacts/hs-pair/route.md) remove the outer Walsh requirement. The supplied grouping, limits on row and column types and bank test matter. On [square grids](../artifacts/hs-pair/grid.md) one can shrink a hint about one row group, [tolerate errors](../artifacts/hs-pair/quarter.md), or [dispense with the hint](../artifacts/hs-pair/nohint.md) under the internal permutation tests with free search.
* [Known partial Grams](../artifacts/hs-pair/bias.md) need no factorization. When column parts of size at most $n$ have known $A_{:,J}A_{:,J}^\top$, one final batch of at most $d$ reads suffices for $m\le d$ flat inputs with relative signs constant within each part, for sufficiently large $d$ and $d/n^2\ge10^9\ln(4md)$. This leaves the cost of finding the Grams and searching for the signs open. [Scrambling the row partitions](../artifacts/hs-pair/scramble.md) gives a matching logarithmic scale for copying. At $d=n^2$ there are layouts on which every passing word differs in $d^{1-o(1)}$ or more sites from every one-row-per-block copy.
* [A fixed margin](../artifacts/hs-pair/cap.md) holds for every raw sign Hadamard if the normalized real bank satisfies $1.0001d\max_j\sum_i x_{ij}^2\le(md)^{3/4}$ and $md$ is sufficiently large. The optimum is below $\lambda/\sqrt{1.0001}$. This is an existence proof. Walsh indicators on just $(\log_2 d)^3$ columns can force a peak of $(1-o(1))\lambda$.

## What remains after one block?

A near-linear probe solver for the specified balanced pair [forces energy control on several unrelated tables](../artifacts/hs-pair/mixer.md) using an odd integer direction. With a near-linear probe solver for a specified range of normalized indicators, one can [approach the uniform-sign mean](../artifacts/hs-pair/sparse.md) and [use actual signs](../artifacts/hs-pair/mean.md) on prescribed constant-density supports. The row weights need a positive constant mean after normalization by their maximum. One may also return the exact products. This is a necessary consequence of unrestricted HS.

There is a converse **for the block problem** with stronger weight requirements. For each supplied vector of nonnegative weights and private order-$n$ table $F$, choose one weight-dependent sign word and report its products through $F$ and $FD$ for arbitrary relative sign diagonal $D$. Require total weighted squared energy at most $1+10^{-5}$ times the uniform-sign mean for the given weights. Near-linear probes for that task suffice for a sharp shared mask on the fully mixed pair at sufficiently large widths. The [update](../artifacts/hs-pair/mean.md) controls the squared loads. The [discrepancy estimate](../artifacts/hs-pair/bias.md) supplies the last signs. Computing those last signs efficiently remains open.

Two limits on access and decoding are worth keeping separate.

* Even arbitrary returned masks can require [polynomially many operations](../artifacts/hs-pair/free.md) through the relative action $FDF^\top/n$ on polynomially bounded integer vectors and whole lines. This gives $\widetilde\Omega(d^{1+1/22})$ total call length **in that model**, with all other computation free. [Four bounded products](../artifacts/hs-pair/escape.md) per block suffice on the same obstruction layout with public mixing maps and physical $(b,x)$ labels, and [scattered scalar reads](../artifacts/hs-pair/slots.md) even give charged signing for arbitrary real banks on the adversary's actual completions.
* A [linear readout chosen after the word](../artifacts/hs-pair/few.md) can fail to recover prescribed parities on most private factors even with unbounded digits and only a subset of output positions requested. This concerns typical words and the specified lifts. It leaves nonlinear processing and deliberately selected words open.

## Next investigation

Under the indicator premise, [the kernel construction](../artifacts/hs-pair/spikes.md) handles any polylogarithmic number of exceptional weights above a fixed multiple of the mean. If there are $h\le c n/\ln(2n)$, the charge is $\widetilde O(n)+nh$ scalar probes with free computation. The second term pays for the heavy rows alone. [Legal previous choices](../artifacts/hs-pair/focus.md) can put the weight on any two disjoint sets of $\sqrt n$ labels in front of a completely unrelated next table. Other choices keep the weights uniform.

Take $n=16^k$, arbitrary supplied raw $F$, balanced prescribed $D$, and disjoint $R,T$ of size $\sqrt n$. Can we deterministically choose $z\in\{\pm1\}^n$ with
$$
           \frac{\|1_R Fz\|^2+\|1_T FDz\|^2}{2n}
                      \le (1+10^{-5})\sqrt n
$$
in polylogarithmically many bounded integer products through $F,F^\top$ and near-linear additional work? First try obtaining just a small correction on a live set and a rounded word, verifying the result by two forward products. Charge scattered reads too. Reading both heavy panels first costs $2n^{3/2}$. Track selection and exact reporting separately.

**Experimental control.** With zero weights elsewhere, a [uniformly sampled row](../artifacts/hs-pair/reached.md#randomized-control-for-the-pure-indicator-test) of $F$ passes with probability at least $1/2-1/\sqrt n$. Outside $R$ its first cost is zero, and the squared column masses of $FDF^\top/n$ on $T$ sum to $\sqrt n$. One trial costs $n$ reads and a signed forward product. The challenge is to choose deterministically.

[This local test already separates two kinds of query](../artifacts/hs-pair/reached.md). With only bounded integer products through $FDF^\top/n$ and whole lines, even a constant factor of the mean can cost $\Omega(n^{13/12}/\log n)$ in total length. On that adversary with public mixing maps and physical $(b,x)$ labels, three products through $F$ or $F^\top$ suffice. Scattered scalar reads can pay for all three on its actual completions.

The [rounding and concentration replay](../artifacts/hs-pair/weights.py) checks the small identities separately from the large-order bounds. A positive answer addresses a reachable case. A negative answer here alone would leave a selector free to steer around it. For a negative resolution, require a lower bound in the unrestricted scalar model on a necessary task such as row sums or the constant-density energy test. The evidence still permits both outcomes for HS.

## Evidence and independent checks

The 22 local Python scripts run individually with assertions enabled. The seven shell examples in the proof notes include their own inputs. From the repository root the following runs both groups. The original attachments are separate.

~~~sh
set -e
for f in artifacts/hs-pair/*.py; do python3 -B "$f"; done
for f in artifacts/hs-pair/*.md; do
    awk '/^~~~sh/{p=1;next}/^~~~/{p=0}p' "$f" | sh -e
done
~~~

| Result and evidence hashes | Independent review |
| --- | --- |
| [Completing the first flat signing with hidden columns and arbitrary private tables](../records/c6317e1c-9903-4c89-b51a-fa9c1fa6de58.md) | [Review](../records/8714202c-5334-4a93-b79a-b486ab9f9744.md) |
| [One shared signing for real banks with different exceptional sites](../records/5b5b429c-b819-4cd0-9a51-50881d8dcc25.md) | [Review](../records/2f512049-12d9-4136-8ee7-bc63a00d822e.md) |
| [Sparse disagreements of two flat inputs and two near-equal levels already capture exact row sums](../records/249a217e-98a8-4541-a8b8-1dd69b7a8522.md) | [Review](../records/88bee5d5-b721-4246-9498-4acf25c94a5c.md) |
| [Even near a known rank-two squared profile, two flat inputs can cost as much as arbitrary products](../records/d621b891-d05a-4331-8ae3-0e0e664f57d1.md) | [Review](../records/5c62ca51-7b3e-4c13-bc27-18a492822d89.md) |
| [How concentrating reads in rectangles can raise the price of the shared mask](../records/811ad8d1-43e0-47aa-b86c-ec634d3d64b8.md) | [Review](../records/8cce35af-e490-4d72-9090-10d87a73e703.md) |
| [Learning signed hidden axes from overlapping affine sets with exceptional columns](../records/eee7b5f6-477e-43ad-87a0-ec799e1448fd.md) | [Review](../records/c2ffa555-5866-425f-b98f-6340fe0480ad.md) |
| [Finding the affine cover and charging polylogarithmically many exceptions per private table](../records/5a55a9c9-27e9-4a72-a109-cef6819ee16f.md) | [Review](../records/d4993e74-a3b6-41ba-a0cf-017ebd047d76.md) |
| [A smaller pilot for signing a square grid without Walsh factors](../records/d440ed53-6bd3-43f6-bef2-477bec3a7b7e.md) | [Review](../records/9d40290f-d468-4da4-b01e-51f6bb981c6e.md) |
| [Adaptive products through the relative action can leave every copied row costly](../records/4c4358c9-0312-447d-84e3-f1ca8ba1d65b.md) | [Review](../records/5b021572-156f-4ac6-acc9-fda78e94f5e7.md) |
| [Producing a moderately long list of good rows can force labelled identification](../records/e3370aa6-e2ef-45e3-be9d-7e186cae72e5.md) | [Review](../records/a8800ce0-2ba3-41c9-9754-b2e42154366f.md) |
| [One weighted tie can defeat a fixed batch of products with quadratic readout](../records/238edfe6-884d-4fce-b5cc-b1668f69ca1d.md) | [Review](../records/9b550e6d-9ecb-4d24-ace2-c84070dd5b39.md) |
| [A constant relative gap still permits a costly deterministic quadratic comparison](../records/ac6275db-f039-4154-9e6d-5ee96e7b3799.md) | [Review](../records/b86ea867-37ef-46f7-80ab-e36f4c987d6f.md) |
| [Orthogonality alone can make one final batch sufficient at a transcript](../records/0e424592-d2c1-4a8a-9c1e-edecd13c8b52.md) | [Review](../records/97991181-faa5-4352-ad80-6f57155177fd.md) |
| [When retaining just over half of the remaining difference energy already forces identification](../records/027208eb-2128-4131-bbd5-cb442f369208.md) | [Review](../records/c4188475-8ab7-407e-a9b3-a225e04c2d14.md) |
| [Choosing one local word per part from compact descriptions of the responses](../records/955e8d84-2f7a-4d6f-a439-89ec0e8523d0.md) | [Review](../records/02277e0a-3037-4ed8-9eb9-d90a4a7732a3.md) |
| [Grid recovery tolerates row hints with nearly one quarter errors](../records/ddee7893-f1a9-4c94-afb9-588069a713ad.md) | [Review](../records/26db0abb-7a5b-49d7-b1ba-68ece797144f.md) |
| [A single transposition restores exact product difficulty at unchanged balanced margins](../records/bdcba90b-78f2-440b-9a52-b7bd28eaa3d9.md) | [Review](../records/de59d4e9-2f73-49fa-84a3-d2daab137781.md) |
| [Arbitrary masks can require polynomially many adaptive relative actions](../records/33197098-973f-440e-8f49-18b8d66c5ef0.md) | [Review](../records/79e5a5d6-0ffb-4c17-9ca8-5b5b4f48d09d.md) |
| [Four bounded products suffice on the reflection family](../records/ca53dbb6-0a7c-4195-acc7-68368460dc8b.md) | [Review](../records/31e12efd-3b54-41c0-9a23-252d3acb2e6c.md) |
| [Two easy signing layouts can force identification for summaries of large changes](../records/d0ede2d6-949a-4fd9-9aed-083c7ace6537.md) | [Review](../records/615b7d63-5f6d-4dfe-927b-c95fdbc48ccd.md) |
| [Scattered scalar entries recover the whole reflection adversary and sign arbitrary banks](../records/e8643d9c-bc0f-49a4-b7cb-6f3098c4df0c.md) | [Review](../records/5dfdcf98-af0c-476a-9345-311b3526c23a.md) |
| [One saturated rectangle per group suffices without an outer Walsh factor](../records/ab983bd5-371d-406c-897b-88baf82b411d.md) | [Review](../records/ca06b565-c834-4447-9cf5-9f58ede5f760.md) |
| [A single prescribed pair forces energy control on several unrelated tables](../records/81afb3ec-c0a1-467a-b148-b7ea19176cbc.md) | [Review](../records/83f1d286-6e9c-43b0-b820-bee1d5766788.md) |
| [A parity test for two flat inputs with a rank-one disagreement pattern](../records/fc1a4c44-bcb4-4c26-9cd1-3a89b7b2fc47.md) | [Review](../records/622f53ba-dff0-4d39-8799-aab55844883b.md) |
| [Two batches to find a grid block under internal permutations and the cost of a single batch](../records/279b870e-d032-4a73-93fe-6e0d88bda634.md) | [Review](../records/94546ec5-1cdc-44e1-8a3e-d76b62348f01.md) |
| [Scalar discovery of hidden field labels from repeated profiles and selection on arbitrary reflected bases](../records/517e1a47-0d3a-4e0c-9fbe-b2add09557b9.md) | [Review](../records/9d106624-e025-401c-b453-490c4de51c55.md) |
| [Why one flat input cannot force the same prescribed digits by a fixed projection](../records/92080297-165e-4057-b490-d468b492bf53.md) | [Review](../records/dcc7e262-3e12-4e2a-a52f-f995ed818c75.md) |
| [Selecting real projections after seeing a full flat mask rarely supplies prescribed mixed parities](../records/c74c032f-27ad-4427-9d5c-c28ba3ad297e.md) | [Review](../records/4a993a2f-930b-44c4-9823-4a55c2a2aef1.md) |
| [Several batches of matching choices can still miss the prescribed input after arbitrary divisions](../records/b8a56f65-b375-4e24-ad31-fa23c7899b9f.md) | [Review](../records/2b53b571-da5e-4324-907b-4fd4efb05e12.md) |
| [Two evaluation ranks control what one returned word can reveal](../records/7e6e670e-4944-427d-8b20-e2736296040b.md) | [Review](../records/e67766c0-a2f6-47d3-8561-8cc5edd06d83.md) |
| [Unbounded digits and a choice of private output rows still face a support limit](../records/516b0472-4a8c-495a-b7a2-9df8471c47f1.md) | [Review](../records/5dace9d4-df82-41a7-b71e-cb41af1ef3c0.md) |
| [A logarithmic threshold for copying rows through unaligned partitions](../records/227c9a23-32e4-45ee-8931-18933d24ea42.md) | [Review](../records/70d0cc2e-84b0-4323-bf72-b5d649907cf5.md) |
| [One batch suffices for arbitrary known block Grams at logarithmic oversampling](../records/b350de6e-f370-4943-8899-22460cb3c7f0.md) | [Review](../records/99879199-02f9-4b05-8ad6-d759b71c9c48.md) |
| [A fixed peak margin for diffuse real banks and its failure on sparse Walsh inputs](../records/efb63085-aa0c-4ad1-ab08-724bb63cd05b.md) | [Review](../records/9058999f-63eb-48c7-b0c4-2d800379721a.md) |
| [Near-mean signing is necessary for dense weights and sufficient for mixed blocks with all weights](../records/bdaf40a9-5747-4b91-8c0c-9dd3eb2200db.md) | [Review](../records/dea8589c-49a6-46c2-85a6-aeb285f02162.md) |
| [Legal updates can present two arbitrary disjoint heavy sets to the next table](../records/b4f52494-122e-47ab-ab9f-1f3c8ce03942.md) | [Review](../records/e45da39d-a0e1-45d8-9554-661afaa3770a.md) |
| [Heavy weights cost only their row reads under the indicator premise](../records/d59f4636-e0ad-47dc-9ed3-b2d561c0729a.md) | [Review](../records/9bff5cbe-6929-4e16-bf0b-5f0f868d1b69.md) |
| [An actual concentrated request can be hard for relative actions alone](../records/67cab65f-4464-4eb4-bae3-06063a66310c.md) | [Review](../records/90570ed2-a66b-4bf9-a0b6-9cdad589f0f9.md) |

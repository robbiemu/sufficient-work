# HS · What a failed signing trial tells us

[HS criterion](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Previous checkpoint](hs-pair.md) · [Plan](../records/c7b25dac-eb53-4233-bb77-2274f4e21989.md) · [Resumption record](../records/dd22a8bb-48b4-4b8c-990b-727e4fd81292.md)

**Unrestricted HS remains open.** One shared mask completes HS. With a supplied raw sign Hadamard $F$ of dyadic order $n$ and $m$ real inputs normalized to unit length, every signed input must have raw peak at most $\sqrt{2\ln(4mn)}$. Zero inputs impose no constraint. The deterministic budget is $\widetilde O(mn)$ including setup. Three results affect how we should spend it.

* A sharp mask can already be known while any fixed fractional improvement on the peak threshold as a product error bound still costs linearly many **additional** observations. The algorithm may even choose a different mask.
* A growing number of adaptive batches is necessary for the mask itself, even if each batch gets full products on polynomially bounded integers in both orientations as well as scattered scalar entries.
* Hidden row groups can have unrelated coordinates, missing labels and very different sizes. Under the [affine cover and Fourier norm bounds](#when-the-table-can-be-learned) the full sharp signing is feasible for arbitrary real banks, with all access charged.

robbiemu chose to continue the [two-input investigation](hs-pair.md#next-investigation) before another external assessment. The earlier ChatGPT 6.3 Pro proposals and their provenance are in that checkpoint. The work below is a subsequent investigation. The [result index](#results-and-independent-checks) distinguishes derivation, coding, experiments and independent mathematical review in separate GPT-6.3 Astra contexts.

## The question we actually tested

For $n=16^k$, take disjoint row sets $R,T$ of size $r=\sqrt n$ and a prescribed balanced sign diagonal $D$. Choose one sign word $z$ with
$$
              E(z)=\frac{\|F_Rz\|_2^2+\|F_TDz\|_2^2}{n}
                          \le 2(1+10^{-5})r .
$$
The uniform-sign mean is $2r$. The [weight update](../artifacts/hs-pair/focus.md) for a shared signing can concentrate on any such two sets. This **local** test sets the remaining small positive weights to zero. The [previous implication](../artifacts/hs-pair/mean.md) uses more general weights and both products. A solution here would still leave those extensions. Failure here would not by itself give a negative answer to HS.

A probe bound allows free processing. A product bound counts full applications of $F,F^\top$ on polynomially bounded integer vectors separately from other work. A charged bound includes all reads and arithmetic in the project's [exact-real model](../artifacts/kh-sprint-2026-12-19/h1/scan.md#statement). The goal for this test is polylogarithmically many products and near-linear other work. In raw-entry HS every product must be paid for.

| What the algorithm sees | Result for the local test | What limits it |
| --- | --- | --- |
| Physical products in both orientations | [Mix and clip](../artifacts/hs-heavy/mixed.md) gives zero energy or isolates a signed singleton in $O(\log^2 n)$ products and $O(n\log^2 n)$ other work. | A singleton can occur even when a zero sign exists. |
| The full replies from that search and both specified [address trials](../artifacts/hs-heavy/universal.md) | [Identical replies](../artifacts/hs-heavy/escape.md) can still leave a cost of $\Theta(\sqrt K)$ more whole rows if using only rows next, $K=\Theta(\sqrt n/W^{13})$ for a suitable polylogarithm $W$. | This concerns the prescribed runs. New products can change the answer. |
| Two fresh signed products on that example | [A failed row identifies a new sign](../artifacts/hs-heavy/jump.md) of energy zero in $O(n\log n)$ other work. | The Walsh labels are public. Moving out of one changed region must avoid all the others. |
| Scalar entries only, with repetitions and separation within each panel | [Sample column patterns](../artifacts/hs-heavy/sampler.md) and [balance the two partitions](../artifacts/hs-heavy/classes.md) in charged near-linear work when each panel has parallel or orthogonal columns. Then $E(z)\le8$. | [Defects and real modulations](../artifacts/hs-heavy/loads.md) are possible at a cost. Orthogonality of the full table alone gives no such partition. |

### How to use a failure

In the mixed search, orient the columns by an anchor row. If $a$ raw rows currently agree on a class up to their row signs, the class has at most $n/a$ sites by Parseval. On a full class the measured Gram gives **exact counts** there, irrespective of the other classes. Median queries split all full classes in parallel. If a proposed balanced word fails, the offending row exposes a group containing a smaller class or splits a full class. Repeating until all nonzero responses to its signed indicator have maximal magnitude produces at least twice as many usable rows. The process ends with a sign or a singleton. It always finds a zero sign if the measured signs lie in a proper subspace closed under coordinate clipping and individual raw row projections. The space need not be known.

The [adversary](../artifacts/hs-heavy/escape.md) preserves the entire histories of that search and the two decoding trials on a Walsh table. It can change an untested answer. Here is how a fresh trial can exploit such a change. Write $S=R\cup T$ in public binary frequency coordinates. Start at $y$ outside $S$ and $S+S$. Test $\chi_y$ and $D\chi_y$. On a nonzero tested reply at label $i$, move to $\chi_{i+y}$. The [reason](../artifacts/hs-heavy/jump.md) is that the failed frequency and the offending row belong to the same changed affine region up to the modulation support. Their difference lies in its direction up to that same support. Under the separation assumption this **whole new support** misses the measured rows and every changed region. The measured energy vanishes. Even the two full images are now available by public Walsh transforms.

**Where it breaks.** At order 16 take $R=\{0,2,4,6\}$, $T=1+R$, $D=\chi_1$ with binary addition. Swap Walsh rows 2 and 8 and separately 4 and 10. Starting at 8 gives a response 16 at 2. The new frequency $8+2=10$ lands in the second swap, producing 16 at 4. Now $E=16$ against $8.00008$. The independent [small check](../records/b00b12f1-ef6e-4ef4-b869-f5995701bfa5.md) tested all 11,256 starts across the 1,407 two-swap layouts obeying the separation condition on the specified labels.

Other shortcuts miss the same issue. Taking [arbitrary linear combinations of iterates](../artifacts/hs-heavy/polynomial.md) on specified sharp starts can need degree $\Omega(n^{1/8})$ even for twice the mean. [Counting the individual classes](../artifacts/hs-heavy/classes.md) gives zero on that example. [Correcting a few signs](../artifacts/hs-heavy/local.md) can require $\Omega(n^{3/4})$ changes. The [spectral repair](../artifacts/hs-heavy/repair.md) and [paired trials](../artifacts/hs-heavy/progress.md) have unresolved alternatives at small positive eigenvalues or large signed overlap. Steering earlier choices using the [restricted dense helper](../artifacts/hs-heavy/steer.md) leaves a lower bound in that interface.

### Testing an actual row and its modulation

Does an unused physical row $f$ give a way to keep changing trials without frequency labels? Its own product follows by orthogonality and the full response $FDf$ scores **both** $f$ and $Df$. For an unused label $E(f)+E(Df)\le n$ by Parseval and disjointness. At order 16 one always passes. The double swap above tests the frequency rule, so it is only a positive control for this different method.

At order 256 we can force both failures. Take the [bilinear example](../artifacts/hs-heavy/progress.md) with two four-bit words $x,y$, $\phi(x)=(-1)^{(x\bmod 4)\cdot\lfloor x/4\rfloor}$ using the binary dot product, and $D=\phi(x)\chi_8(y)$. Put the six labels $(a,8)$ with $\phi(a)=-1$ into $R$ and the other ten into $T$. Fill $R$ with $(0,9),\ldots,(9,9)$ and $T$ with $(0,10),\ldots,(5,10)$. For the unused constant row, the nonzero modulated raw responses all have magnitude 64. The energies are 160 and 96 against $32.00032$. Modulating any raw row of $R$ gives zero here.

[Copying different rows on the two sign classes](../artifacts/hs-heavy/trials.md) has a sharp cost in the trial model. Even after allowing $n/512$ edits it can take at least $r/2-1$ trials, while $r+1$ always suffice. Each trial reveals one physical row and its entire modulated response. On the lower example only the row permutation is hidden. A single quadratic sign, fixed before any queries, gives **both** raw spectra exactly flat and meets sharp HS on the pair. At order 256 the [independent check](../records/640f5680-793e-4512-9b08-3c5c648aabe9.md) saw a minimum energy of 64 across the 8,192 same-block and cross-block splices in eight bad blocks. The blind sign gives 32.

This example also gives a necessary property of **every** early answer. Along the adversarial path after at most $r/4$ row trials, any word safe on all completions must [spread its Walsh coefficients](../artifacts/hs-heavy/spread.md). For both $z$ and $Dz$, at least $1/32$ of the squared mass lies outside **every** list of $n/256$ frequencies. On each eight-site slice a parity conflict prevents four designated responses from all vanishing. The adversary can still put the largest remaining contributions into the measured sets. To prevent that from breaking the bound the answer must spread. This is a restriction on the trial model. Scattered scalar access can recover the entire permutation of this example in $n\log_2 n$ reads.

**A failed first attempt at generalizing the move.** Using a quadratic function of the offending rows alone can still stay inside [a subspace of bad blocks](../artifacts/hs-heavy/subspace.md). Even an arbitrary common truth table on the exposed signs and three low bits can fail after reading all $2r$ measured rows plus $2r$ other rows. Separately it can fail after $r/2$ paired row trials including full responses with no initial rows. This permits $n/512$ edits. On the same construction the measured signs lie in a proper space of functions constant on the annihilator cosets of the frequency subspace. It is closed under clipping and physical row projections. The [mixed search](../artifacts/hs-heavy/mixed.md) can split by physical indices and returns a sign of zero energy. It has a different query budget and can leave that space when choosing the word.

## What a mask can leave unknown

There is a concrete difference between choosing a sign word and reporting what it does. Take one flat unit input, express the product on the unnormalized signs and write $T_*=\sqrt{2n\ln(4n)}$. Under hidden signed column permutations of a known sign Hadamard, a fixed guaranteed word has [at most](../artifacts/hs-heavy/report.md) $\exp(O(T_*\log n))$ distinct products. The logarithm can attain this order. The proof describes the label changes along short paths by just their two endpoints, using slack from assignment duality.

In the lower example only the permutation is hidden. At $n=64$, two observed bits of each of 27 columns tell us where all but five of the sixteen labels of type $10$ must be. Set signs negative on the observed columns and positive elsewhere. Relative to a known label word of peak 16 there are just five wrong signs. The peak is therefore at most $16+2\cdot5=26$ against $T_*\simeq26.64$, whatever the five labels. All $\binom{16}{5}=4368$ products occur and are different.

In the growing example take $b=\lfloor(T_*-2\sqrt n)/2\rfloor$ such labels. After the specified $n-2b$ reads there is a safe word. Even if allowed to choose **any** safe word, the [minimum worst-case error](../artifacts/hs-heavy/radius.md) for a simultaneous product report stays exactly $2b$ in maximum norm throughout the additional budget $0\le q<n/4-4T_*$ for sufficiently large orders. Two surviving permutations give a difference of $4b$ on one row. For every fixed $\epsilon>0$, attaining error $(1-\epsilon)T_*$ eventually needs linearly many more reads. This is a difference in **remaining** cost. Both tasks use linear total reads on the example. The result is compatible with the earlier [amplification across sizes](hs-safe.md).

## Restrictions on any general algorithm

With $n=16^k$, even granting near-linear scattered scalar probes and polylogarithmically many full bounded products **in each orientation per batch**, the [number of adaptive batches](../artifacts/hs-heavy/sector.md) must be at least
$$
                       \log_2(\ln n/\ln\ln n)-O(1).
$$
This holds separately for the local test, the actual HS mask on the two flat inputs with balanced relative signs, one prescribed normalized half, and one normalized integer vector with exactly half odd entries and unnormalized norm at most $n^{1-\epsilon}$ for fixed $\epsilon>0$. Queries in a batch must precede its replies. The argument preserves two fixed rows inside a smaller hidden table while changing the basis carrying them at each step. It accommodates completely different next queries after seeing a batch. At two batches even $n^{1+\delta}$ reads and $n^\delta$ products each way per batch fail for fixed $\delta<1/13$ on the flat pair or half and $\delta<1/16$ on the local test.

For **one flat input** even adaptive scalar reads on ordinary Walsh need at least $n(\tfrac12\log_2\log_2 n-O(1))$ distinct sites. The [cycle argument](../artifacts/hs-heavy/oneflat.md) allows just column permutations as alternatives. At order 64 the [finite example](../artifacts/hs-heavy/switches.py) leaves 392 harmless mutual pairs, yet [three disjoint four-cycles](../records/2c6f65f1-4a5a-459d-9860-3302edf16ec6.md) consistent with every probe raise the raw peak successively from 8 to 16, 24 and 32. Pairwise checks alone can miss the obstruction. Neither this result nor the batch lower bound rules out fully adaptive near-linear HS.

## When the table can be learned

Make an anchor row and column positive and encode the negative entries by one. Let $X$ be the resulting binary row set in its own linear span. Fix a supplied polylogarithmic upper bound $P\ge2$. Assume, on either axis, that

1. $\|1_X\|_{\mathcal A}=\mathbb E_\xi|\sum_{x\in X}(-1)^{\xi\cdot x}|\le P$ for a uniform binary functional $\xi$.
2. At most $P$ affine spaces cover $X$, each at least $1/P$ full of points from $X$. Their sizes lie in ranges $[h/P,h]$ for a fixed number of unknown dyadic values $h\le Pn$.

The [intrinsic theorem](../artifacts/hs-heavy/intrinsic.md), [search at different sizes](../artifacts/hs-heavy/levels.md) and [test of a prediction](../artifacts/hs-heavy/scale.md) give deterministic charged $\widetilde O(n)$ recovery of an exact linear circuit. This suffices for **sharp shared signing of arbitrary real banks** in $\widetilde O(mn)$ including recovery by the [circuit theorem](../artifacts/kh-sprint-2026-12-19/h1/circuit.md). Both signed axes, the cover and its orientation may be unknown. The groups can overlap and have unrelated directions. With the specified grouping hints the size-range restriction can be removed.

The key estimate is simple. A separating panel maps $X$ injectively to visible labels. Transfer any character $a$ to those labels and put zero elsewhere, obtaining $f_a$. For every $b$ we have $f_a=f_b f_{a+b}$. By submultiplicativity the square root of the norm of $f_a$ is bounded by the average of the norms of the two factors. Averaging over $b$ gives at most $P$, so **every** transferred character has norm at most $P^2$. This holds even when the panel loses many dimensions. [Finding dense regions](../artifacts/hs-heavy/charts.md) then makes it affordable to test the prediction for discrepancies.

This includes [hidden groups with arbitrary common column multipliers](../artifacts/hs-heavy/offsets.md), even if every row changes. The [exchanged permutation](../artifacts/hs-heavy/holes.md) has row-set indicator norm at most four and requires unbounded separating degree in both sets of minimal coordinates. Thus the theorem reaches beyond the earlier bounded-degree test. No general implication from Hadamard orthogonality to the two assumptions is known here. Repeating today's deletion estimate through arbitrarily many scales can also multiply the loss at each step.

## Can a lower bound survive square completion?

A [rectangular panel](../artifacts/hs-heavy/erased.md) of $2p$ orthogonal sign rows of length $n=p^{16}$ can require more than $n p^{1/32}$ deterministic scalar probes to recover $X\mathbf1$ even given all of $X^\top X\mathbf1$. The construction keeps a pair interchangeable while satisfying exact orthogonality. This is a polynomial obstruction in a different model. A square completion has not been shown, and complementary rows might reveal the answer. Indeed [a sufficiently close public reference for those rows](../artifacts/hs-heavy/complement.md) gives near-linear probes. The hard panels can be chosen far from a preset catalogue of such completions.

A separate [support calculation](../artifacts/hs-heavy/uncertainty.md) gives sparse test sets for rank-one changes at a fixed reference, but already misses some rank-two changes. It also gives a [counterexample](../artifacts/hs-heavy/alternating.md) to the all-circuits alternating path assertion in [Bérczi and Schwarcz, Conjecture 2](https://arxiv.org/pdf/2302.01445#page=12). The two bases are the columns of a Walsh matrix of order 2048 and the identity. This concerns alternating paths covering **all** circuits. It gives no obstruction to the fundamental-circuit version and no unrestricted HS lower bound. We make no priority claim.

## What the first column-bit test found

Start with an unused raw row $f_i$ and its modulation. For each failing branch, read an offending raw row $f_h$. Write $(-1)^b=f_i f_h$ pointwise and multiply the current sign by $(-1)^{bc}$ for a physical column-address bit $c$. The [exact sweep](../artifacts/hs-heavy/column-bit.md) tried every offending label and address bit on the two order-256 controls. The first bilinear branch passed in just one of 80 choices, with equal bits. The second passed in 19 of 48. Both branches on the subspace example passed for the two address bits outside the exposed span.

[The success does not scale](../artifacts/hs-heavy/bit-limit.md). On the same subspace construction at $n\ge4096$ the rule fails for **every affine address bit** at the stated start. Inside the subspace the earlier parity obstruction applies. Outside it, half of the offending raw coefficient persists by balance of $D$. Thus $E\ge n/16$. Repeating with the same observed bit merely adds the address bits.

## Next investigation

**Change the observed bit as well as the address bit.** After a joint failure, test the two-bit moves above, choosing a largest offending response in each branch. Retain both full replies, including previously unmeasured labels. For the next move choose a row with a new nonzero response whose raw sign bits are linearly independent of the previously observed raw row bits when available. Test whether using that row to form a new bit removes the surviving coefficient at order 4096, and whether failure can instead force growth of an observable subspace. Require the actual score before accepting a word. A count of labels alone is inadequate. The singleton example already exposes every label.

Use the order-16 swap as the positive control, the order-256 joint failure and the row-permutation construction above as the first obstacles. Then try to defeat the procedure on [the multiscale batch adversary](../artifacts/hs-heavy/sector.md) where the hidden rows can change after each batch. Permit arbitrary fresh physical products and near-linear scattered probes. Record whether the proposed progress requires full products of the *returned* mask. The [reporting example](../artifacts/hs-heavy/radius.md) gives a reason to avoid that expense unless a later step actually uses them. A positive result would still have to pay for the physical products and extend to the full bank and weights. The strongest negative results here remain compatible with near-linear adaptive signing. The evidence does not yet decide between the two outcomes.

## Results and independent checks

The records below pin the proofs and finite evidence by SHA-256. They are mathematical arguments with independent audits. There is no new Lean formalization. The four Python files exercise finite components, including dense and planted-coordinate controls. They do not benchmark the full asymptotic selector. From the repository root, with assertions enabled, run the scripts and the embedded examples as follows.

~~~sh
set -e
for f in artifacts/hs-heavy/*.py; do python3 -B "$f"; done
for f in artifacts/hs-heavy/*.md; do
  awk '/^~~~sh/{p=1;next}/^~~~/{p=0}p' "$f" | sh -e
done
~~~

| Result and evidence | Independent check |
| --- | --- |
| [Balancing many heavy tests by correcting rough signs, with spectral tests for failure](../records/c709b963-1db6-4a1e-816c-d33fbc794131.md) | [Review](../records/fe2be03d-c836-41bb-afc8-1a3b11bba415.md) |
| [A power-law degree barrier and a logarithmic product algorithm on the same example](../records/6bb6e13c-74fe-4124-a608-7a71ed78ec98.md) | [Review](../records/382beb47-4181-4177-877f-67ff3bd2d8e1.md) |
| [Why dense local replies can miss a pair and how physical products bypass that obstruction](../records/a846d301-fd65-4c39-a0a9-48ea64f7d882.md) | [Review](../records/b3303347-1c14-43df-9c48-c7ddb148fcda.md) |
| [Deterministic recovery of frequent separated column patterns by scalar entries](../records/82903acf-9696-4f08-b64c-e1a4fc32e828.md) | [Review](../records/e350462d-239e-4554-8dde-cce4a0f5c992.md) |
| [What a failed search for a sign can reveal about arbitrary prescribed addresses](../records/45f1924c-fcb7-465f-8c69-c8ed857fe1aa.md) | [Review](../records/d80c2916-7d8f-41bb-9e1c-0710af54cd52.md) |
| [One mask across noisy sets of rows and different real inputs, using only scalar reads](../records/74feecdc-6944-47c7-ba4f-ce03b3242fad.md) | [Review](../records/07e1399b-6ee0-495e-94bf-34b32e96576e.md) |
| [On a signed order-4096 example, one linear correction fails and grouping gives zero](../records/06d202e8-62f9-4395-9f96-5cafa8a5204a.md) | [Review](../records/592e2bc6-5330-4038-8809-5111a6e47a36.md) |
| [Scoring two sets using only their own rows can cost a power](../records/4c29ab6c-0a6d-4b04-a890-db44bb90ef5b.md) | [Review](../records/61a27ca3-19de-4e02-85d6-548dd335f3b8.md) |
| [A restriction on where every near-linear two-input selector must probe](../records/b581f85d-68af-4dcf-a487-47ad271e86bd.md) | [Review](../records/ab66f7e0-9a76-48ec-a4b1-a85c2ff31ca9.md) |
| [A single Walsh transcript constrains both line covers and column counts](../records/06d2f54a-2b1d-44c1-b3f0-f1e45d4b5463.md) | [Review](../records/cc14d5a3-5358-472b-8e56-8f1a707c7576.md) |
| [Exact row sums from unmarked mistakes and coarse values at the same order](../records/70f96191-6c70-4566-8c1b-3e0de22505cb.md) | [Review](../records/b91b04a6-e76e-49f5-a0e6-f4e4c48beec2.md) |
| [Deterministic prefix control with fewer transpose products than panel rows](../records/036c554f-e738-4e16-8f56-7a496b830a4b.md) | [Review](../records/1ce297eb-0beb-4acd-90ba-286fa7e54711.md) |
| [How many adaptive rounds are needed when every transpose reply is visible?](../records/07001f11-dc12-454c-99a1-7f747c090dab.md) | [Review](../records/f6648fbb-aba6-4eca-87ce-4ebc0d8bc63c.md) |
| [Both orientations can leave the final sign undecided after many adaptive batches](../records/e19ca3ac-69ea-4462-9924-b31cc5074e92.md) | [Review](../records/16d7e533-8676-49a7-b6c5-111201f1f9de.md) |
| [A base-two lower bound on adaptive rounds even with full products in both orientations](../records/35979d92-daa9-4b67-a2fd-6551b933d5c5.md) | [Review](../records/afcf941a-2d1b-467f-84e5-1de3673a34cb.md) |
| [One flat input on ordinary Walsh already needs superlinear scalar certificates](../records/878dbe62-cafe-4a5f-9890-344210de3886.md) | [Review](../records/2c6f65f1-4a5a-459d-9860-3302edf16ec6.md) |
| [Coupled Walsh changes can be learned without assuming separate switches are legal](../records/4a8b7b20-2436-42cf-9447-b0c11e904cc5.md) | [Review](../records/7888f966-ea54-4fb0-b854-b8c2d8b04d96.md) |
| [Different witnesses can locate coupled changes and identify their multipliers](../records/e619079d-9e3a-4c03-bd27-c3e49a1509a8.md) | [Review](../records/a05fe527-18d0-4f8a-ae04-7db8a2da918b.md) |
| [Test the whole orthogonal prediction to remove the restriction on flat sizes](../records/6b9ab9f0-a826-41dc-848f-67f2ebe125ab.md) | [Review](../records/0dedd187-c627-4705-9fb1-ea5546ac3c9f.md) |
| [A small Walsh norm on row sets suffices even without a large contained flat](../records/9781a108-a295-4a5e-934c-d5e91d811508.md) | [Review](../records/c04f6a4d-6a22-4d79-aa6d-38ce62ff98f1.md) |
| [Test both signings of unused rows and measure overlap at the discarded sites](../records/aff50230-ac40-44ff-9a26-512ae15e8849.md) | [Review](../records/e712fdba-4304-4f38-ae5f-3be0bd6d81f0.md) |
| [Sample the unobserved part of a binary pivot prediction from actual columns](../records/0dbad289-a6c3-474b-b0cd-504492b51f0e.md) | [Review](../records/14452631-da71-46f8-8869-92b45d9e7370.md) |
| [Learn the low real rank correction to a table of possibly repeated characters](../records/0b84e0f0-12fd-4fd3-8d11-982de0fda4d1.md) | [Review](../records/5f54d217-b6f5-4f67-a23a-4c48cfa84610.md) |
| [Column cycles give exact product certificates and a sharp minimum cost for a ramp](../records/4a4c1f8d-d662-4ffc-9c1b-15d4342fe236.md) | [Review](../records/a73f9ef6-f9ae-4b50-b28a-5b776f31aee9.md) |
| [Keep a wrong frequency and recover all the signed rows without a clean majority](../records/0da32a8d-89fc-45f1-bdfa-04c795d1cbc2.md) | [Review](../records/0184cb79-aca9-414c-9c3a-e4c0ec1381e6.md) |
| [Eight wrong frequency choices still give an exact order-32 action](../records/1402efb7-896d-429c-ba99-0dfff03d6b4d.md) | [Review](../records/d16a886c-96b5-4453-89ec-072099cc8136.md) |
| [Exact transpose residuals can leave polynomially expensive row sums on a rectangular panel](../records/95f56b7a-3a24-43ee-a755-3febd2f64bbc.md) | [Review](../records/769cff58-ba8a-41dc-9528-ad00ddeb118f.md) |
| [Recover the supplied circuit on unrelated affine regions with holes](../records/d8cec461-747c-4f44-acd1-a0350d7cd78c.md) | [Review](../records/b760d0a6-bae0-474f-9151-e635c2720300.md) |
| [Mix heavy rows before clipping to sign or isolate one column](../records/10cbd5d3-c2f8-4f25-903c-0ee8a4365383.md) | [Review](../records/6d870530-94dc-41b1-8e7e-9f36725289f3.md) |
| [A single sparse observation graph for every real vector under a known Hadamard](../records/58570a4a-8107-45cc-9a3a-ea92aa8c290a.md) | [Review](../records/50941d22-c2e0-456f-aa2f-bc7bbbb5e3b5.md) |
| [Walsh gives a counterexample to alternating paths covering all matroid circuits](../records/012b16d3-27d0-4ca4-9e67-884412b8677e.md) | [Review](../records/3005c8d7-1bdf-4b14-b171-5e7fa073e0a2.md) |
| [Discover unrelated groups over a fixed number of arbitrary size ranges](../records/53d7164e-37c4-4778-aa1e-124fb9026233.md) | [Review](../records/8dea2190-b495-4b31-bd7d-53a58ee4c066.md) |
| [An exchanged permutation separates both axes from bounded-degree recovery](../records/51dbe4b1-88f4-4c59-bee0-5d92f8d820dd.md) | [Review](../records/41ae791b-8c64-4c07-86e6-cb9481d755da.md) |
| [A common sharp mask can precede a useful product estimate by linearly many reads](../records/d54cedba-e464-4ae7-bc57-c92435c36cb1.md) | [Review](../records/93b8d7c5-b6db-410d-8ecc-3d6bf5615774.md) |
| [Even the full singleton and decoder transcripts can hide a large peak](../records/f89da05d-fc6b-4ec9-9cad-852495ab2b8c.md) | [Review](../records/0721f5e4-7c1d-4aa5-8023-412c1f0bfe47.md) |
| [A nonzero tested response gives a zero-energy replacement in two products](../records/93dca078-90df-4a8f-8606-146e251e78a4.md) | [Review](../records/b00b12f1-ef6e-4ef4-b869-f5995701bfa5.md) |
| [A nearby complementary table can make rectangular residual repair cheap](../records/a3d5ee1b-e1de-4d7e-bdb8-3a575b70bb33.md) | [Review](../records/34fdaed2-135b-43f3-8130-a9f478155d2e.md) |
| [Copying a different row on each sign class can take square-root many adaptive trials](../records/73acacc4-2e82-4c47-92db-35672a1555ba.md) | [Review](../records/640f5680-793e-4512-9b08-3c5c648aabe9.md) |
| [A safe early output needs widely spread Walsh coefficients on both inputs](../records/9bbfbb11-1cde-46bc-8b5b-7b465311276c.md) | [Review](../records/cf14a71b-0233-4f01-9a2e-5131ce50eba0.md) |
| [All pointwise combinations of the observed signs can stay in the wrong space](../records/4cb7ccc4-aad4-488b-ad5b-94c87a183d23.md) | [Review](../records/2be643c0-3a87-45a8-bcfa-ab09a94897f5.md) |
| [A column bit can escape both first failures on two order-256 controls](../records/4ae5f79b-dcd5-4ab7-add4-835352e2643d.md) | [Review](../records/3707f34e-ca64-40d8-a2c7-8df9b168a252.md) |
| [Keeping the same observed bit defeats even repeated affine address changes](../records/0a979bea-dbc4-45bc-bbcc-23f6f3eb1253.md) | [Review](../records/5834acfb-2e1c-450a-8dfd-5aa877c838dc.md) |

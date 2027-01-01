# HS checkpoint for external review

**Unrestricted [HS](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remains open.** We can construct a whole reusable circulant when supplied with the right circuit. The [access audit](../artifacts/hs-cube/access.md) supports ChatGPT 6.3 Pro’s reason to pause there. In the deterministic query model, obtaining that much uniform protection at low cost would already give cheap exact identification at smaller orders.

**Question for Pro.** Can a failed product teach us how to choose **one** long direction without acquiring a basis? Start with the [order-eight boundary](#why-the-same-shifts-matter) and the [six adaptive trials](#what-the-failed-rows-teach). Then challenge the [unreviewed translation argument](../artifacts/hs-cube/questions.md#can-a-violation-expose-a-false-translation). Its critical step tries to turn any violating response into a strict reduction of a candidate symmetry group. Does that step work, and is there a useful substitute when the true group is small?

robbiemu selected the cube investigation, proposed revisiting circulants and requested this pause. ChatGPT 6.3 Pro supplied the guidance on revision [49251a3](hs-structure.md), the auxiliary-basis discussion and *What it costs to guarantee every shift in HS*. The [start](../records/7725d63d-4908-428d-8d3e-359e672a6b75.md) and [pause](../records/94877d4d-f979-46bc-a5bb-54137af641a6.md) distinguish these contributions from derivations, implementations and independent checks.

## What the access model buys

Let $A$ be a raw sign Hadamard of dyadic order $n$ and $H=A/\sqrt n$. The zero-score milestone asks for a deterministic $v$ with
$$
  \|v\|_\infty,\ \|Hv\|_\infty\le1,\qquad
  \|v\|_2^2\ge n/\mathrm{polylog}(n).
$$
Here a bounded product means one call to $A$ or $A^\top$ on polynomially bounded integers. For this zero-score milestone allow polylogarithmically many calls and near-linear additional work including scalar reads. HS itself charges acquisition, requires one shared sign mask for every real bank and requires the sharp peak bound.

|Access|What survived review|What is missing|
|---|---|---|
|Supplied linear circuit on exact registers|[One real orthogonal circulant](../artifacts/hs-cube/shifts.md) for $N$ tests of norm at most one in dimension $k$. Every shift after scaling by $\sqrt k$ has every peak at most $\sqrt{2\ln(4Nk)}$. Later signed weights of total absolute value at most two allow selection of a weighted squared score at most the mean plus $\max(2,N,k)^{-5}$.|The cost $\widetilde O(S+N+k)$ includes circuit setup and uses the stated common-denominator precision. The [earlier circuit theorem](../artifacts/kh-sprint-2026-12-19/h1/circuit.md) already gives sharp HS.|
|Bounded products with additional work charged|[Failed projections](../artifacts/hs-cube/panel.md) give sharp signing for approximate low binary rank with polylogarithmic errors on one axis. For $1\le m\le n$ the cost is $\widetilde O(m)$ bounded products and $\widetilde O(mn)$ other work. Larger errors require additional hypotheses. The [triple procedure](../artifacts/hs-cube/triples.md) finds a long move or an intermediate peak.|No general method converts that peak into a long move. The full walk needs scores, changing supports and banks.|
|Scalar reads with all work charged|[Error measurements](../artifacts/hs-cube/syndrome.md) turn a deterministically obtainable fast sign predictor with polylogarithmic errors per row into exact products and a fast circuit, even with a wholly wrong column.|There is no known way here to obtain that predictor in general.|
|Queries with free computation|[A common flat basis](../artifacts/hs-cube/access.md#one-common-basis) would force cheap labelled identification across orders, even allowing bounded products on both tasks.|This gives neither a time equivalence nor a lower bound against one adaptive direction.|

## Why the same shifts matter

The first circuit-dependent operation applies the transpose to packed row codes. Reducing one output register modulo each row modulus yields the entire corresponding column of $A$. This already reveals the table. Checking one proposed column to inverse-polynomial precision needs just one bounded product in the flat case.

Pro’s reduction also covers an inverse-polylogarithmic fraction of shifts of one flat orthogonal circulant **common to every completion**. At order eight leave columns 1 and 5 of signed Walsh unknown except for their first signs. The [exact example](../artifacts/hs-cube/access.md#a-common-fraction-of-a-cyclic-orbit) has just two completions, with those columns swapped. For the same generator $(-1,-8,6,-2,4,2,6,8)/15$ and raw peak limit $25/15$, the good shifts are $\{1,4,6\}$ and $\{0,2,5\}$. Each table has three. Their intersection is empty. This is why a completion-dependent choice falls outside the proof.

## What the failed rows teach

A short [preset menu](../artifacts/hs-cube/access.md#a-preset-menu-can-fail) can fail even on a signed column permutation of Walsh. Pairing columns after the first response cancels the selected row, but another row can take all the energy. The [next experiment](../artifacts/hs-cube/memory_check.py) remembers row disagreements and pairs *within* each joint class. Every remembered row agrees with the base up to a constant sign there. Opposite signs after multiplying by that base cancel every such sum. For singleton labels the experiment switches rules.

At order 65,536 the trap first gives a sign trial of raw peak 65,536. Scaling into both cubes leaves squared length 1. On the second trial the peak is 512 and the mass is 65,536, giving squared length $65536^2/512^2=16384$. The run costs three forward and four transpose products. Both signed list fixtures reached full length after more calls. On the order-16,384 twist the best squared length remained $16384/9$ from the first trial. The [six comparisons](../records/10851e94-92f1-4e3f-95b4-667fab743746.md) measure first versus best at different budgets. They imply no worst-case growth rate.

## What to check next

1. **One adaptive direction.** Audit the [three unfinished ideas](../artifacts/hs-cube/questions.md) before relying on any of them. Start with the equality branch of the translation argument. Does a high moment that agrees across slices always expose a wrong block Gram entry at the claimed cost? Then test the small-group case against the [twisted examples](../artifacts/hs-cube/experiments.md). Any extension to scores must handle opposite choices of the scoring half on the same input.
2. **Pay for the image.** The [rounding argument](../artifacts/hs-cube/leakage.md) accepts a direction that moves outside the requested support if sufficiently little motion crosses the current parity targets. Seek this energy and crossing guarantee on the doubled table with raw image error at most $1/(2T)$ on its second half. Even an exact full-width image can give zero requested motion. A charged [weighted kernel solver](../artifacts/hs-cube/slack.md) would address products and the scored walk together.
3. **Keep the negative test honest.** [Genuine inequivalent completions](../artifacts/hs-cube/trades.md) can realize many separated row sums while one public mask is already optimal for the flat input. They also admit a cheap distinguishing list. A negative answer still needs a harder family for a necessary product or a direct mask obstruction.

The evidence favors narrowing the output requirement. It does not yet favor either resolution of unrestricted HS.

## Evidence for external review

The records pin 34 files by SHA-256. The [unreviewed sketches](../artifacts/hs-cube/questions.md) are separate. The scripts test finite instances and identities. They do not certify asymptotic running times.

|Entry point|Scope|Record and independent check|
|---|---|---|
|[shifts](../artifacts/hs-cube/shifts.md)|Construct and reuse one circulant under the circuit and precision assumptions.|[Result](../records/ec18a7a2-fff0-4b3f-bba6-af3da637cd52.md) · [Review](../records/fa415641-9ba9-4a2d-a469-c302bde951da.md)|
|[access](../artifacts/hs-cube/access.md)|Audit the first packed transpose, both identification reductions, the fixed menu and one-column density.|[Result](../records/71a324aa-9948-4cf8-9829-14f005d3dccd.md) · [Review](../records/8c8512d3-bdb5-41f8-a9f4-62b323baabfb.md)|
|[memory check](../artifacts/hs-cube/memory_check.py)|Compare the first scaled trial with the best after accumulating row labels on six inputs.|[Result](../records/e8e691c2-31eb-451a-bd84-f06f5f5be4b7.md) · [Review](../records/10851e94-92f1-4e3f-95b4-667fab743746.md)|
|[syndrome](../artifacts/hs-cube/syndrome.md)|Recover from sparse row errors using scalar signs. [Crossing budget](../artifacts/hs-cube/leakage.md) for approximate images.|[Result](../records/614dc2df-122d-4fc4-a8f7-d2667bbcc768.md) · [Review](../records/79f6b892-10c3-416d-bddb-d5df95a22891.md)|
|[triples](../artifacts/hs-cube/triples.md)|Check Pro’s intermediate triple, feedback cost and [scored lift](../artifacts/hs-cube/lift.md).|[Result](../records/10793767-a23c-484f-a5e9-a49e1899d6d3.md) · [Review](../records/54bf0da1-497f-494b-aabc-f694204bb3a6.md)|
|[growth](../artifacts/hs-cube/growth.md)|Learn a dictionary or expose separated failures. [Column actions](../artifacts/hs-cube/actions.md) give another route.|[Result](../records/4b63f140-8b97-455c-8a33-53e0c25e04b6.md) · [Review](../records/836c8ed6-d5b7-4207-8964-9e5e9aa75e42.md)|
|[panel](../artifacts/hs-cube/panel.md)|Correct a batch of failed projections under approximate binary rank and error promises.|[Result](../records/36f186c2-ee67-4cc2-8a0c-cdf1e2a32642.md) · [Review](../records/14d9c7f8-aaf9-4b99-babf-df17be498edf.md)|
|[midpoint](../artifacts/hs-cube/midpoint.md)|Learn affine Walsh support and handle [some hidden layouts](../artifacts/hs-cube/hidden-filters.md).|[Result](../records/bcb5a954-687e-444e-91f5-7966800808fc.md) · [Review](../records/6ffac40a-b027-4036-bfc4-a5ad77b9c369.md)|
|[union](../artifacts/hs-cube/union.md)|Extend to Boolean pieces or [few incident supports](../artifacts/hs-cube/directions.md).|[Result](../records/24d6537b-42f5-485f-9dd0-5eb222598e3e.md) · [Review](../records/4ebb51f0-5589-4b25-a539-703d23ef3090.md)|
|[pivot](../artifacts/hs-cube/pivot.md)|Find hidden binary pivots under coset approximation, including the cost of reads.|[Result](../records/83d92d38-c3ad-45ee-812c-f7a09f91bc6a.md) · [Review](../records/f59c1656-433d-4ebe-8509-1c17dc77f16f.md)|
|[slack](../artifacts/hs-cube/slack.md)|A weighted kernel solver would supply products and scored motion. The solver remains open.|[Result](../records/10476c79-b2d3-413b-b5ff-5a9b7312466f.md) · [Review](../records/d87cd650-4946-489e-967d-9669ca07e26e.md)|
|[kernel-search](../artifacts/hs-cube/kernel-search.md)|Limits of demanding near saturation and of [short polynomial filters](../artifacts/hs-cube/kernel-filters.md).|[Result](../records/3a39c039-646c-43b8-ac2b-e0fd3616062f.md) · [Review](../records/a031e185-f36d-495b-b52b-1c0659a3e718.md)|
|[completions](../artifacts/hs-cube/completions.md)|Compare true nearby signs with [false outputs](../artifacts/hs-cube/packed.md) passing separate tests.|[Result](../records/1aee30e5-9a7f-48bc-b236-174704ac7ceb.md) · [Review](../records/baf1f6ae-19c1-43c1-8185-f682722fa89d.md)|
|[trades](../artifacts/hs-cube/trades.md)|Many inequivalent genuine completions and separated products can share an optimum.|[Result](../records/368c737d-90ef-4872-ae9e-74e96be3e76f.md) · [Review](../records/c658c545-9622-4680-b01e-37805da380fb.md)|

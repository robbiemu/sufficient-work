# Certifying a whole set of rows by linear combinations

ChatGPT 6.3 Pro's assessment (§4) proposes spending the improved rounding margin on a short list or a weighted $\ell_1$ approximation. A different use is to **sign the possible errors themselves**. It allows errors which are much too large for an entrywise estimate. The algebra uses the row union in [the transcript formulation](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md). The computation uses the [one-mask algorithm with the Gaussian tail prefactor](../h-geometry/rounding.md).

## A sufficient condition

Let $1\le m\le d$, $u_i=x_i/\|x_i\|_2$ for each nonzero bank member and $\lambda=\sqrt{2\ln(4md)}$. Form a list $\mathcal L$ of known real unit vectors, allowing repetitions and omitting zeros. Take $N\ge md$ at least the list length and $N=\widetilde O(md)$. Put $t=\sqrt{2\ln N-\ln\ln N}$. For sufficiently large $md$, the following condition suffices for a common mask. For **each** possible row $r$ and nonzero input $i$, suppose
$$
 u_i\odot r=e+\sum_{a\in\mathcal L} c_a a,\qquad
 \|e\|_1+t\sum_a|c_a|\le\lambda .                                      \tag{1}
$$
The coefficients and error vector can differ for every pair $(r,i)$. No enumeration of them is necessary if their existence is guaranteed by the promise or a proved invariant of the observations.

Indeed a mask with $|a^\top s|\le t$ for every listed vector works by the triangle inequality. In geometric terms the set of left hand sides must be contained in
$$
 \lambda\,\operatorname{conv}\big(\{\pm e_1,\ldots,\pm e_d\}
                     \cup\{\pm a/t:a\in\mathcal L\}\big)
$$
where $e_j$ here are the unit coordinate vectors. The same condition can use arbitrary signed coordinate errors even if the table cannot realize them all.

In particular, consider a main list of normalized representative rows with $t\le\lambda$. If an error is a sum of corrections $z_\nu$ whose normalized directions are also in the list up to sign, its price is at most $t\sum_\nu\|z_\nu\|_2$. One can take the cheaper of this and the entrywise price **separately per correction**. There need not be a list of the ways the corrections can combine. For $N=2md$, $\lambda/t-1$ is asymptotic to $\ln\ln(md)/(4\ln(md))$. This small relative allowance can pay for many coherent changes.

## Obtaining the signs in charged time

Use the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement), including its large registers. The list may mix the following forms.

1. An explicit sparse list of total support $W$. Include the number of vectors in the cost.
2. A polylogarithmic number of layers. In a layer partition the coordinates into groups $B$. A known matrix $P$ has $d$ rows. Each row is supported on a single group, with entries $\pm1$ there. For a given group the row count need not equal its width. Supply a [linear circuit](../kh-sprint-2026-12-19/h1/circuit.md) for $P$. Supply $m$ vectors per layer, each of length $d$, with restriction to each group of norm one or zero. List each row of $P$ multiplied coordinatewise by each vector of the layer, omitting zeros. The single group $[d]$ handles a global table.

Write $S$ for the sum of circuit sizes. With $P_0$ the setup cost, including observations, the charge for selection is
$$
 P_0+\widetilde O(S+W+md).                                                \tag{2}
$$
All lists share **one** mask. For arbitrary explicit dense vectors put their full size in $W$. No circuit for the unknown table or product oracle is required.

Here are the changes to [the rounding proof](../h-geometry/rounding.md). They matter for the arithmetic bound.

* Run its scalar version on the two orientations of each vector. The bound on the initial sum of the nonnegative majorants is at most $(e^{1/100}/\sqrt\pi+o(1))|\mathcal L|/N$. Normalization, the rounding grid and the drift estimate are per unit vector. Use the same $L=\lceil\ln(4N)\rceil$, $M=L^{24}$ and one common list of moment tests and directions across all the forms. No pair penalty is needed. The number of moment tests is still $N\,\mathrm{polylog}(4N)$, so $L^2$ suffices in the rotation count. The same proof drives the sum below one at the final vertex. Orthogonality of list members never enters.
* For a sparse vector, its light coefficients, heavy positions and their polarizations stay on the indicated support. At a rotation proposal each original coordinate currently contributes to at most $2g$ slots within one block pair, for $g=\mathrm{polylog}(4N)$ as there. Accumulate only touched slots and block pairs, for example by sorting. The work on all sparse tests is $\widetilde O(W)$ per proposal. The scalar potentials can be evaluated directly on the nonzeros. An omitted zero coefficient contributes the factor one.
* In a circuit layer the group of each row is supplied. Use $P^0=|P|$ entrywise and $P^1=P$ as the two channels in the [power-sum routine](../kh-sprint-2026-12-19/h1/powers.md#interface). The first sums within groups and repeats, with a linear-size circuit. Both have entries in $\{0,\pm1\}$, permitted in that routine and in the [column-code computation](../kh-sprint-2026-12-19/h1/circuit.md#the-only-matrix-dependent-codes) by transposition. For a label and position take the half-sum and half-difference of the coefficients for the two possible signs. Outside the row's group **both** channels vanish. Use zeros on groups with zero label vector. Only the norm of the envelope on the active group is needed for each moment test. The global coefficient array still has polynomially bounded individual entries.
* Number heavy positions **within each group** for each label and pad by absent slots up to the common polylogarithmic bound. The array for a slot selects one position in each group where present. The $P^0$ channel thus gives the appropriate unit-vector test, and the $P^1$ channel recovers the one sign needed for an individual heavy factor. This also implements each pairwise sum in the polarization argument. For the outer choices use the two channels on $\ln m_j$ and on the light $\log T_j$ of the original proof, which are zero off the row support. Multiply in heavy factors separately with empty slots equal to one. Ignore zero tests in the scalar objective.
* The rotations use disjoint block sums at any fixed output slot, exactly as in the original algorithm. Its bounds on transform columns depend on the coordinate tests, which are still present. Grid error bounds use at most $d$ terms and the same individual coefficient bounds. Hence [the original precision and drift analysis](../h-geometry/rounding.md#implementation-in-the-stated-arithmetic-model) applies. The constant number of channels, padded slot count and orientation and frequency loops cost only polylogarithmic factors. The layer portions of every proposal are computed together across the $m$ inputs for that layer.

The argument establishes an asymptotic operation count. It neither implements the high-precision walk in floating point nor certifies that a proposed list satisfies (1) for unstructured completions.

## Paying for the largest remaining groups

Let $d=Gn$ with $G,n$ powers of two. For the moment consider the promise
$$
 A[(a,y),(b,j)] = W_G[a,b]\,\varepsilon_{yb}\,W_n[y,j],
 \qquad |\{b:\varepsilon_{yb}=-1\}|\le k\quad\text{for every }y.            \tag{3}
$$
All indices are public. Distinct $y$ give orthogonal rows within every group $b$. For fixed $y$ the outer Walsh signs ensure orthogonality over $b$. Every allowed choice is a genuine Hadamard. Let $E$ be a set of groups we will read. The entries with $a=j=0$ cost $n|E|$ probes and reveal all signs there.

Make the first layer the table with these revealed signs and $+1$ for every unrevealed $\varepsilon$. A fast circuit applies the $G$ inner transforms, modulates and applies the $n$ outer transforms. Use label vectors $u_i$. Make one more layer with the $G$ inner transforms on disjoint supports, using the restrictions of $u_i$ normalized separately, zeros staying zero. Take $N=2md$.

Write $e_{ib}=\|u_i|_b\|_2$ and let $K_i(E)$ be the sum of the largest up to $k$ of these outside $E$. Each remaining negative sign changes one row test by twice a block test times $e_{ib}$ up to sign. Thus it suffices that
$$
 \max_i 2K_i(E)\le\lambda/t-1 .                                          \tag{3a}
$$
The number of orientations left does not enter. Neither an explicit enumeration of row explanations nor a per-entry pessimistic bound is needed.

For each input sort these norms in decreasing order. Remove its shortest initial segment whose removal makes (3a) hold for that input. Take the union of the segments as $E$. This takes $\widetilde O(md)$ arithmetic using prefix sums. For one input, removing the largest entries minimizes the remaining top-$k$ sum at fixed cost. For multiple inputs the union is at most $m$ times the optimal size for this sufficient test. One can refine using actual replies. If row index $y$ already has $h_y$ negatives, replace $k$ by $k-\min_y h_y$ when testing the remaining groups. To use this rule, expose a group of maximum remaining norm of a failing input, maintain the negative counts and sorted subsequences, and stop on a pass. Even recomputing the minimum over $n$ values per step costs only $O(d)$ in all. A balanced tree per input storing counts and subtree sums suffices to delete and sum the largest specified number in $O(\log(2G))$ time. This adaptive version needs no approximation guarantee for the number of groups.

The same zero-read test at $E=\varnothing$ applies to **any** union of possible rows where each row agrees with some Walsh row outside at most $k$ groups and on every changed group it is any signed inner Walsh row. Subtract the original and add the replacement, each at unit price times the group norm. This permits independent rearrangements and removes any need to label a matching global row. For instance one may replace $W_G[a,b]\varepsilon_{yb}$ by $P_y[a,b]$ with arbitrary unknown order-$G$ Hadamards $P_y$ having each row within $k$ entries of some signed Walsh row. No access to a fast representation of any $P_y$ is assumed. A revealed sign in this larger family need not determine any other row.

## An exponential separation from entrywise row covers

Take $m=1$, $G=n\to\infty$. Give each block a positive unit vector $z$ with
$$
 z_0=\sqrt{15}/4,\qquad z_j=1/(4\sqrt{n-1})\quad(j\ne0),
$$
and set $u|_b=z/\sqrt G$ in every block. This is a fixed strictly positive unit input. In (3) let
$$
 k=\left\lfloor\sqrt G(\lambda/t-1)/2\right\rfloor
   =\Theta\big(\sqrt G\,\ln\ln d/\ln d\big).
$$
No matrix probes are needed by (3a).

In the row $a=y=0$ alone there is a packing of $\exp(\Omega(k\ln(G/k)))$ possible rows up to sign at pairwise weighted $\ell_1$ distance $\Omega(k)$, where the weights are $|u_j|$. Indeed choose $k$ flips, one within each of $k$ disjoint sets of size $l=\lfloor G/k\rfloor$. Greedily keep words separated in at least $k/2$ choices. A deleted ball has at most $2^k l^{k/2}$ words among $l^k$.

Two retained rows differ on at least $k$ and at most $2k$ groups. Each such group has mass $\|z\|_1/\sqrt G\to1/4$. Overall negation still leaves at least $k$ differing groups. By triangle inequality even arbitrary centers at **any fixed polylogarithmic radius** need exponentially many representatives in the indicated exponent. Thus the full-row hypothesis of [the direction construction](directions.md) would already be too strong here. This concerns direct full-row covers, regardless of the algorithm for finding centers.

## When the remaining choices become consequential

Keep this input. Instead allow $k\ge\lceil4\lambda\sqrt G\rceil$, with $k\le G$. On the all-positive orientation transcript of (3), a valid selector needs $\Omega(d)$ probes. For any proposed mask, in each block the signed small coordinates have squared norm $1/16$ **before** division by $\sqrt G$. By Parseval the fraction of $y$ where their raw Walsh output exceeds $1/2$ in absolute value is at most $1/4$. Thus at least $3d/4$ of the $(y,b)$ have block response of magnitude at least $(\sqrt{15}/4-1/2)/\sqrt G>0.46/\sqrt G$.

Each probe touches just one such orientation. With fewer than $d/4$ probes, some $y$ has more than $G/2$ untouched large responses. At least $G/4$ have the same sign at $a=0$. Reverse $\lceil4\lambda\sqrt G\rceil$ of these, possible for large $G$. The two compatible sums differ by more than $2\lambda$, so the mask cannot pass on both tables. Conversely $d$ reads identify all orientations. The gap in the sufficient and necessary regimes for $k$ is polylogarithmic. This family tests the uncertainty budget and demonstrates a limitation of a metric. It gives no lower bound outside the near-linear range of [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

# Independent check of the signed cycle test

**Supported within the fixed-grid model.** This internal Codex AI review checks [the signed note](../../coupling/signed/README.md) at SHA-256
`b3e796399c1f499b2f2eba2dfdccd97b53119829f60deaa2384181fdd9bea70b`
and [its manifest](../../coupling/signed/SHA256SUMS) at
`dd1e81652f227a2fcdeccc0b29d8bfdcbf5a8ba46238c0c34ada23df23233d44`
against [the plan](../../plans/signed.md). The original replay matched byte for byte. The proof of the separate general clique formula is outside this review.

## What the graph theorem supplies

[Schrijver, pp. 1–2](https://homepages.cwi.nl/~lex/files/guenin2.pdf) states Guenin's characterization for the **nonnegative** odd-circuit covering polyhedron. The matching minor operations allow resigning across cuts and contracting edges after making them even. Schrijver also gives the all-thirds obstruction on the all-odd $K_5$. [Weller, Theorems 10 and 14](https://api.repository.cam.ac.uk/server/api/core/bitstreams/d7ebf8f3-5db2-4a82-b18c-b6555447d26b/content) gives the corresponding criteria for tight MAP optimization over the triplet relaxation, respectively on the signed graph with unrestricted singleton potentials and its suspension with specified potential signs. The graph theory is prior work. The steps to check here are fixing means, obtaining one law below simultaneous caps and projecting to charged product errors.

The covering polyhedron is pointed with recession cone the nonnegative orthant. Any vertex coordinate above one could vary slightly in either direction. For fair means, any cover permits propagation on its complement because every surviving cycle has even parity. Symmetrizing the resulting assignment preserves violations. Conversely every draw gives a cover. Thus the attainable cap set is the convex hull of cover indicators plus the orthant. Exactness here is equivalent to vertex integrality. Parallel edges also follow by subdividing once with a new zero-sign, zero-cap edge per original edge. The zero face forces those edges absent from every positive-mass cover. A new degree-two vertex alone cannot supply four distinct links. Within a branch tree one can suppress it, combining the two signs by XOR, or shorten a tree arm ending in a link, or discard an unused leaf. Conversely the new edges contract back. This preserves the minor test.

For arbitrary means the added root has two opposite edges per vertex. Every odd cycle through the root costs at least one by the total variation of the running mean from zero to one, including a two-edge return. Conversely the two possible odd triangles through the root impose both sides of the absolute value in $d_e$. An odd $K_5$ model drops to an odd $K_4$ model after removing the root's branch, or any branch if the root is unused. Later switches pull back to whole contracted sets. On decomposing the feasible point and orienting the root to zero, the two star violation probabilities sum to one exactly. Their complementary caps therefore force each prescribed mean, even at zero and one.

## Checking failure and its projection

Three attachments in a tree have a unique median. Repeated attachments make some arms empty and leave six edge-disjoint routes after adding the links. With all switched means $1/3$, caps zero on the arms and $1/3$ on each link cover the retained odd cycles. Cap one covers any omitted edge. If $T$ centers are one, the retained violations are at least
$$
6-T(4-T)=4-T+(T-1)(T-2)\ge4-T.
$$
Thus $8/3$ is necessary against a proposed total of two. The singleton and pair probabilities per word of $1/6$ and $1/18$ give the correct means and attain the bound. Omitted vertices can receive their stipulated means independently.

For a concrete check put the three routes incident to the fourth center in task two, with no omitted edges. Every link contributes a subtraction of $1/9$ to convert violation probability to squared error. At $b=2/3$ the relaxation allows $D_1=2/3$ while the total bound forces $D_1\ge4/3$. Give the fourth singleton probability $1/3$ and each of the other three singleton words and three pairs among them probability $1/9$. Copy along arms. This gives $D_1=4/3$ and $D_2=2/3$. With extras, assigning them to a loose second task exposes the retained total gap.

**A limit on aggregation.** Split vertex five of an all-odd $K_5$ into two vertices joined by an even edge, each serving two old neighbors. Fair means and cap zero on the joining edge force at least four violations. Caps $1/3$ on every other edge pass (1) with sum $10/3$ there. Yet with no cap on the joining edge the unweighted total minimum is three for both programs. Give the two neighbor groups opposite constant bits and each split vertex the opposite of its group, then symmetrize. For a matching LP bound weight each old $K_4$ triangle by $1/4$, each triangle involving a split vertex by $1/2$ and each of the four odd four-cycles using the joining edge by $1/4$. The weights sum to three and load every edge by at most one. Hence one aggregate price can hide a failed cap system. Only four vertices have degree at least four, so the fair obstruction genuinely uses a minor here.

## Two stochastic factors and work

For an edge with transformed endpoints $U,V$ and means $a,c$, let $v=\Pr[U\ne V]$. On disagreements either private choice costs one mismatch. Choosing the common bit on agreements permits a private mean anywhere in $[(a+c-v)/2,(a+c+v)/2]$ after allocating disagreement mass. Moving outside that interval costs twice the distance. This gives the stated maximum for every private mean. Between $a,c$ a fixed-proportion copy realizes the minimum $v$ simultaneously across columns. Replacing the original squared offset by the two new ones gives exactly (3). The lower bound for every joint law and attainment for each endpoint law justify both budget translations. Interior means make both bit terms stochastic. A clamped mean makes its term deterministic. The copying step uses free coupling. Two identical all-positive columns at fair means would require their private bits to agree for zero loss, which fails under within-task independence.

All fields cost two bits, giving $2n(1+m)$ for the shared row and $2(n+m)^2$ for the two-diagonal construction. At four vertices and six columns this is 56 and 200 bits. Both counts include zeros. Nonedges decode to zero. The graph program uses ceilings on expected errors, with fixed singleton losses added separately if present. If a feasible optimal cap vector yields slack in the first objective, replacing it by actual probabilities would improve the optimum. No such argument forces equality at arbitrary caps.

The parity lift tests odd closed walks. Splitting repeated vertices leaves an odd cycle of no greater nonnegative cost. Truncated source distances supply the claimed potentials even for unreachable nodes. The compact LP gives a value. Recovery by vertex enumeration or face reduction uses the cover polyhedron before imposing a budget. Each finite ray endpoint reduces face dimension and an unbounded ray adds nonnegative slack only. Construction, exact sampling, verification and the two products carry their own costs. No runtime, prevalence or equal-rate comparison follows. [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) also asks about more general finite-rate schemes. This argument settles the stated cap test under free scalar coupling in fixed coordinates. A remaining question is which preassigned task partitions retain a cap obstruction.

## Replay

The original graph controls enumerate full-rank bases of the word normalization and marginal equations, allowing zero weights. On the cover side they add local minima back to the excesses. Projecting both lower hulls before subtracting the same squared offsets gives a valid comparison. I reproduced 25 discrepancies in 320 trials, all within the 40 odd-$K_4$ cases. The [independent script](check.py) imports no project code. It compares every system on three vertices with both signs per pair and means and caps in thirds to laws on six equally likely outcomes. All 17,264 passing systems out of 262,144 have witnesses. It also checks the switched subdivision on 1,024 words, the split fifth vertex and both signs in 2,560 four-atom private-mean tests. These finite checks supplement the proofs.

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/signed-minor
d=artifacts/tc-followup/coupling/signed
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
for p in "$r" "$d"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~

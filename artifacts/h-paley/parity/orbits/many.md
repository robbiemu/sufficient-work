# Degree-four pruning with Klein partners and few orbits

The [earlier bounds](klein.md#statement) were 36 and 40 edges. A family of 40 ten-cycle edges would disprove the improvement. The first check asks whether four recurring words can share their letters in pairs. See [the independent checks](../verification.md).

## Results

Use the two local hypotheses in [the Klein classification](klein.md) for a nonempty subfamily of minimum degree four on both sides at a fixed **unsigned exact** history over a field of cardinality q ≡ 3 mod 4, with both moving vectors nonzero.

1. In the ten-cycle branch each occupied left sign pair uses at least **six different orbits**. This branch needs at least **60 edges**.
2. In the six-cycle branch at most five orbits in total forces either **four orbits and 48 edges** or **five orbits and 36 edges**. The second case produces a four-orbit, 48-edge family at the same exact key, possibly using more edges of the ambient graph. Neither a 36-edge four-orbit family nor a five-orbit minimum by number of orbits is possible.
3. The existence of such a family on at most five orbits is **equivalent** to a concrete four-label condition below. This does not decide whether those labels exist with the exact counts. The identical construction modulo every fixed $2^m$ with $m\ge8$ succeeds over sufficiently large primes, with nonzero moments and the actual local Klein geometry. Thus fixed binary precision alone cannot finish this branch.

## Four pentagons cannot cover each letter twice

Fix one occupied left sign pair. By the ten-cycle argument of klein.md the contributing orbits are even in number, at least four. Each supplies a cyclic word of five distinct letters u=1/b. Every letter among the words occurs exactly twice. All u and 1-u are nonzero squares. The two neighbors of each letter multiply to 1-u. Any two letters known to be adjacent determine the entire word up to rotation and reversal by recurrence. The same holds for two known to be nonadjacent, since they force the intervening letter. Distinct orbits therefore have opposite adjacency on every common pair.

Assume four words. Their pair intersections are edge multiplicities on K4 with each vertex of weighted degree five. Opposite edges have equal multiplicity by subtracting the degree sums of complementary pairs. Denote the three multiplicities by a ≥ b ≥ c. They sum to five.

No two words share five letters by klein.md (if all adjacencies are complemented then u(1-u)^2 is constant on five distinct letters). They cannot share four either. The common letters then form paths x,y,z,w and z,x,w,y, up to reversal. With p=xw the first path gives
y=(1-x)/(1-p), z=(1-w)/(1-p).
From the second x=1-zw, w=1-xy. Subtract and cancel x-w to obtain x+w=p. Inserting this into (1-x)(1-p)=w(1-w) gives (1-p)^2=p. The two missing letters 1-p and 1-yz=1-1/p therefore multiply to -1, impossible for two squares.

If two words share three letters then they have forms
(x,y,z,r,s) and (x,z,R,y,S).
Indeed complementary induced graphs on three vertices are a two-edge path and an edge with an isolated vertex. Put t=xz. Then
y=1-t=(x+z-1)/t, (1-x)(1-z)=t²,
r=(1-z)/y, s=(1-x)/y, R=(1-z)/x, S=(1-x)/z.
Consequently
rs=t²/y², RS=t, (1-R)(1-S)=t y²,
(1-r)(1-s)(1-R)(1-S)=t⁴.

* For multiplicities (3,1,1), the other two words also share three letters with the very same four residual letters. Their t is the same because fourth powering is injective on squares. Their y would coincide with the first y, already used twice.
* For (3,2,0), the other words respectively contain r,s as a nonadjacent residual pair and R,S as an adjacent one, since the pairs switch adjacency. Their common path center y' is then 1-rs=(R+S-1)/(RS)=1-y². Hence t²=y⁴, so t=y² by squareness. Again y'=y, impossible.

Only (2,2,1) remains. Run [the integer elimination](ten_four.py) with `python3 -B ten_four.py`. Here is the full finite reduction.

Let A and D share the singleton u. Put A=(u,x,(1-x)/u,(1-y)/u,y) with u=1-xy. Partition its last four positions into two pairs in the three ways. The first pair is shared with B, the second with C. Complete B and C uniquely with opposite adjacency. For the given pair a,b the completions with adjacent and nonadjacent pair are respectively

    (a,b,(1-b)/a,(a+b-1)/(ab),(1-a)/b),
    (a,h,b,(1-b)/h,(1-a)/h),  h=1-ab.

Choose B and C's common singleton in all 3×3 ways among their free positions. The remaining two letters of each, together with u, must form D. Try each cyclic order starting with u, keeping one orientation up to reversal and requiring both shared pairs to switch adjacency. Impose the shared singleton equality and all five recurrence equations for D. The three partitions give 28,28,26 systems.

The program only derives necessary polynomial equations in x,y by clearing denominators and integer row operations. Any denominator, letter, complement, or difference of distinct letters is nonzero. So are x+1,y+1,x+y since -1 is nonsquare. For the third partition, B[3]=(x+y-1)/(xy) and x+y-xy=B[3]xy+u is similarly nonzero. Divide out these factors only when integer polynomial division is exact. One may factor a known nonzero by previous known nonzeros to obtain further nonzeros. Polynomial rows may be multiplied by x or y or combined by integer subtraction and divided by powers of two. The pivot at each leading monomial uses Euclidean reduction. The search budget for these operations affects success only, since the script raises on any unresolved system.

The derived constants are 1 on 67 systems, 3 on four, 5 on two, and 7 on nine. Characteristic five cannot occur for q ≡ 3 mod 4. In the remaining exceptional cases the program repeats row elimination modulo the indicated prime, scaling by units. It reaches one or forces (x-y)²=0 or, for characteristic seven, (y-1)(y+2)=0. Here -2 is nonsquare in F7 and stays so in its odd extensions. All cases are excluded. The script uses no point counts in this last argument.

### A second check by integer relations

The [incidence check](incidence.py) gives another proof for the last three multiplicity types. Index the letters by the edges of the four-vertex multigraph. List all cyclic orders at each vertex up to reversal, rejecting common pairs with matching adjacency. A shared letter with neighbors $a,b$ on one side and $c,d$ on the other forces $x_a x_b=x_c x_d$. Save the exponent row $e_a+e_b-e_c-e_d$. Integer combinations of these rows give necessary monomial equalities.

The program checks each coefficient vector by multiplying it back into the original rows. At $(3,1,1)$ all 576 layouts force some two letters equal. At $(3,2,0)$ all 288 force equality of fourth powers. At $(2,2,1)$ there are 1008 equalities of two letters, 288 equalities of two squares and 16 cases of four equal cubes. Powers of two are injective on the square group and a cubic has at most three distinct roots. This gives the same exclusion without case splits on the characteristic.

## Six-cycle reductions

Use the product-one triples of squares in klein.md after changing the frame of a fixed row. Different rows use disjoint orbits and each occupied row needs at least four, so at most five orbits allows only one row. Each label occurs in two distinct triples. One orbit supplies one triple or two mutually inverse triples, and a triple and its inverse have no common element. Call triples with no inverse selected singles. If inverse triples both occur they come from the same orbit, since swapping (x,y) on every edge sends one triple to its inverse.

**There cannot be exactly two singles.** Each inverse pair of triples contributes equal multiplicities at a label and its inverse. The selected multiplicities are zero or two, so the multiplicities from singles at these labels have the same parity. If the two singles are disjoint this forces them to be inverse, as neither triple can contain an inverse pair. Otherwise they share just one label z. The other two in one single are the inverses of the other two in the second. The product equations give z²=1, impossible for these labels.

With four orbits there are six or eight triples by cubicity. Six would give two singles, so there are eight, equally paired. With five orbits the possible totals are six, eight and ten. Eight is excluded by the same two-singles argument. Ten gives fifteen labels closed under fixed-point-free inversion, impossible. The six-triple case has exactly one inverse pair.

**Six triples.** Their simple cubic graph must be K3,3 or the triangular prism, since its complement is a 6-cycle or two triangles. In the prism let a,b,c and d,e,f label corresponding edges in the two triangles. The three matching edges enforce ab=de, bc=ef, ca=fd. Hence a²=d² and a=d, impossible. In K3,3 write the labels as a 3×3 matrix with row and column products one. The inverse triples are disjoint, so may be taken as the first two rows. The inverse order must be a derangement, as a column cannot contain an inverse pair. After reordering columns the matrix is

    a       b       c
    1/b     1/c     1/a
    b/a     c/b     a/c

with abc=1. The columns and third row are exactly the four oriented triangle-ratio triples on (1,a,b,c), with an orientation chosen separately per triangle. All twelve directed ratios are distinct. The first two rows use six inverse-closed labels. The third row avoids them and contains no inverse pair internally. The columns and third row are in four distinct orbits.

**Eight triples.** Identify each inverse pair of triples to one vertex and each inverse pair of labels to one edge. This gives a loopless cubic multigraph on four vertices. It has no three parallel edges. Indeed on choosing a representative triple at each end, parallel edges can use the same labels at both ends or opposite labels, at most one of each by simplicity upstairs. As with the four pentagons, opposite multiplicities agree. We get K4 or two doubled pairs joined by two single edges.

Write the square group additively, so doubling is injective and distinct edges have labels distinct even up to sign. In the doubled case choose representatives with triples
(a,b,u), (a,-b,v), (c,d,εu), (c,-d,ηv)
for ε,η equal to ±1. The zero-sum equations give 2c=ε(a+b)+η(a-b), forcing c=±a or ±b.

On K4 choose representatives at vertices 2,3,4 so each agrees with vertex 1 along their common edge. The triples are
(a,b,c), (a,d,e), (b,s d,f), (c,t e,v f).
Eliminating c,e,f gives
(1+t)a + (1+v)b + (t+v s)d = 0.
If t=v=1 then c=d or c=0. If t and v differ then one label vanishes or equals another up to sign. If t=v=-1 then s=-1 is forced. Invert the first triple. All shared labels are now opposite. Assign each triple to a face of a tetrahedron, oriented coherently. The opposite signs on common edges define directed labels u_ij=-u_ji summing to zero on each triangle. Taking potentials x_i=u_1i, x_1=0 in this additive notation gives u_ij=x_j-x_i. Returning to multiplication, the four x_i are nonzero squares, x_1=1, and the twelve directed ratios x_j/x_i are distinct. Again the four faces are four distinct projective orbits.

## The exact remaining test on four labels

In both cases we now have four nonzero squares x_i, all directed ratios distinct, and one or both orientations of the ratio triple
(x_j/x_i, x_k/x_j, x_i/x_k)
on every face. Its six edges include the three pairs (x_j/x_i,x_k/x_i) and their cyclic shifts of i,j,k. These are square scalings of (0,x_i,x_j,x_k). Thus the same four projective orbits can be represented by the sets {∞,0,x_i,x_j,x_k}.

At least one triangle in the tournament on the x_i is transitive (choose a vertex with at least two outneighbors). The panel (0,x_i,x_j,x_k) on such a triangle is transitive too, since all x_i are squares. Hence all diagonal corrections vanish there.

If the originally interchanged anchors were the two finite marks 0,1, change back from the product frame by g(t)=t/(t-1). In both cases at least one original orbit contributed inverse triples. They supply swapped edges, so D=E, while the finite row requires D=-E by klein.md. Thus D=E=0. For the transitive triangle above the three cyclic scalings have identical first two product-frame moments Q(0,x_i,x_j,x_k), T(x_i,x_j,x_k), where T and Q denote restored product sums on three and four labels. With α=χ(x_j/x_i-1), β=χ(x_k/x_i-1), transport by g exchanges slots ∞,1 and gives s_∞=s_0=s_1=αβ. Thus the original B,C are αβ times the same two constants on the three cyclic scalings. The sign varies (negative only at the middle vertex), so B=C=0. The vanishing D,E forces all three T(0,x_i,x_j) on this face to vanish by cyclic rotation. This forces A=0 as well, impossible.

For swapped anchors ∞,0 or ∞,1 the transitive triangle forces δ=0 in the table of klein.md. The history fixes δ by A+B or C-A, so every face has zero corrections. Then every triangle is transitive, since a directed triangle has nonzero triple correction. If needed exchange the two finite anchors by t↦1-t to reach the ∞,0 row. Its transport has constant signs (1,-1,-1,-1,-1) and swaps slots 0,1. The common transformed key is

    W=(-h,h,t,t,t),  (h,t)≠(0,0).

For a prescribed original key the two possible forms are $(-h,h,t,t,t)$ and $(-h,-t,-h,-t,-t)$ respectively. Thus the exact condition on the four squares is

* all directed ratios distinct, tournament transitive, four distinct projective orbits of {∞,0,x_i,x_j,x_k},
* T(0,x_i,x_j)=t on all six pairs,
* T(x_i,x_j,x_k)=h and Q(0,x_i,x_j,x_k)=-h on all four triples.

Conversely, given this condition, use all six permutations (x_j/x_i,x_k/x_i) per triangle and their simultaneous reciprocals. Square scaling gives the stated common key on the first six. Inversion swaps ∞,0 with transport signs (-1,-1,1,1,1) and zero corrections, preserving this key. At a left label x_j/x_i each triangle through i,j contributes x_k/x_i and x_j/x_k as right partners. They are Klein partners under y↦(x_j/x_i)/y. All four neighbors are distinct by directed ratio injectivity. The graph is symmetric between sides. Thus there are 48 edges with the required local conditions. Transform back by 1-t if needed. This construction also completes the reduction from the five-orbit case.

## A five-row interpretation

This test can also be stated in terms of full five-row histories. Under the same distinctness and transitivity conditions, require all 48 lists
(0,1,x_j/x_i,x_k/x_i,x_l/x_i)
and their simultaneous reciprocals on the last three positions, for every permutation i,j,k,l, to have identical five-row histograms, with nonzero four-row prefix key. Their first four entries alone distinguish the lists by ratio injectivity and the graph construction. Conversely, equality of these histograms forces equality of the prefix moments. Permutations force common T levels t and h, and inversion forces Q=-h by transport on the prefix.

For the forward implication the only moments not accounted for by the prefix argument and its permutations are the quartic on all four nonzero marks and the full five-row moment. Use the inversion calculation of [the inversion argument](../../inversion.md). Under inversion the fourth moment agrees on transitive squares, since the four diagonal products alternate in a transitive order. Its difference equals the difference on adjoining zero as the fifth row. A direct check pairs each nonzero column j with 1/j. At a nonsquare j every nonzero square row has unchanged entry. At a square j row zero takes value +1 before and after, so adjoining it does not change the difference. The zero column and border agree automatically. Thus all moments agree and so do the histograms.

In particular any field admitting this branch must have width at least 48 at five rows for one exact full history, and at least $12\binom42=72$ child collisions among three-anchor prefixes at one four-row history (using just this orientation), in the notation of [the width bound](../../joint-search/width.md). This observation is conditional on the exact equalities, not on their residue analogues.

## A fixed-precision obstruction

Assume the existing low-bit realization theorem [the realization proof](../freedom.md), specifically its distinct-collision line proof. Fix any m ≥ 8. For every sufficiently large prime q ≡ 3 mod 4 one can satisfy all the geometry and the displayed moment tests modulo 2^m. Choose n=q+1, h the representative of n mod 32 in {4,8,…,32}, t=h+32. Then h and t are both nonzero and have unequal absolute values even up to sign modulo 2^m.

On five transitive finite marks (a_0,a_1,…,a_4), prescribe moments T=t for triples containing a_0 and T=h otherwise. Prescribe Q=-h for all quartets. In [the realization proof](../freedom.md) use the corresponding positive counts N_3=(n+T)/8 mod 2^(m+1) and N_4=(n+ΣT+Q)/16 mod 2^m. These are integral since T≡h≡n mod 32 and 4 divides n. The triple parities are all n/4 mod 2. So are the quartet parities, since n+ΣT+Q≡4n mod 32. A transitive quartet has two odd outdegrees, no directed triangles and a source, so four-row parity holds. There are no critical quartets. Realized count residues imply the requested moment residues by the same expansion.

Take the proof line a_i(λ)=b_i λ+b_i² with b_i=1,2,4,8,16, whose pair collisions are all distinct for large primes. For fixed m the cover degree bound and estimate (2) of freedom.md give Ω_m(q) good parameters. Translate a_0 to zero to obtain the x_i. Each ordered ratio x_j/x_i has distinct zero and pole at the corresponding collisions with a_0. Hence two different ratios agree at only O(1) parameters. The four projective orbits are also distinct outside O(1) parameters. For two different triangles choose a quartet in the first five-set containing a_0 and a mark missing in the second set. At their collision its cross ratio specializes to 0,1 or ∞, whereas every quartet in the second set remains nondegenerate. Equality with a cross ratio under any specified correspondence is therefore a nonidentity of bounded degree. Avoiding all finitely many coincidences is possible. Translation and square scaling and the exact inversion transport then give 48 physical edges with a common key **modulo** 2^m.

A small example at q=659 is supplied by [the direct row check](cube_check.py) with `python3 -B cube_check.py`. The squares (1,16,241,321) are transitive. The 48 edges have key (12,20,20,20,20) modulo 32 but split into 30 distinct exact keys. All 48 normalized five-row lists share the same vector of restored moments modulo 32, and all 48 exact five-row vectors differ. This demonstrates the limitation, not a counterexample to the exact pruning conjecture.

## Scope

The exact four-label test above is open. See [the prime search](../faces.md) and [the cyclic formulation](../cyclic.md). More orbits, failures of the local assumptions, and a zero moving vector are outside this reduction. A follow-up is to test whether exact transitive four-label configurations with these three prescribed moment levels are arithmetically impossible, using information beyond fixed binary precision.

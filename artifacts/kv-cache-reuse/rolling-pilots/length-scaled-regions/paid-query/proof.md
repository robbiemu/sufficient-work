# Certified attention from integer halfspace sums

## Statement

Fix a finite number of query heads sharing an append-only sequence of \(n\ge1\) original finite BF16 keys and values. All vectors have 128 coordinates. A head supplies a finite BF16 query. The reference is real softmax attention on those very words, with logits \(q^\top k_i/\sqrt{128}\). Write \(w_i\) for the exponentials after shifting by the maximum logit, \(D_w=\sum w_i\), \(o=\sum w_iv_i/D_w\), and \(M^2=\sum w_i\|v_i\|_2^2/D_w\).

**Theorem.** There is an index with a deterministic query algorithm returning actual round-to-nearest FP32 vectors \(x\) for which
\[
                      \|x-o\|_2 \le 0.036 M
\]
simultaneously on every head, including \(M=0\). This is stronger than a 5% tolerance at a 5% call-wide failure budget. Every published index satisfies the bound for every query. Writer randomization may change the tree and the exact access count. Only the construction cost bound uses expectation. The query needs no random bits and does not assume a bounded score spread, a small upper-to-lower mass ratio, or an input distribution. It is valid even if the next BF16 query depends on prior outputs, with dense attention on the same current inputs as reference.

The cost model charges distinct aligned 128 B backing lines per call with in-call staging. We also upper-bound total bit work and total accesses *without* relying on staging. Use growing addresses, exact integers and rationals, and the usual random-access bit-cost model where indexing a polynomial-size store costs at most polynomial work in the address length. Count a pointer of growing length across as many lines as it takes. At fixed dimension the worst-case query costs
\[
        O\!\left(n^{1-1/500000}\operatorname{polylog}(n+1)\right)=o(n).
\]
The index takes \(O(n)\) nodes and \(O(n\log(n+1))\) bits or better with fixed input formats. Expected amortized append work, including writer randomness, is polylogarithmic. A single binary carry can rebuild the entire prefix. Backing store and maintenance are separate from the query. A direct dense reference reads \(512n\) B of K and V before numerical work. The theorem has very large dimension-dependent constants. It promises no finite-length advantage at 64K.

This answers the [K criterion](../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) in the specified native format and model. The index can account for unread data by buying sufficient statistics. It need not prove that the attention mass of every unopened key is small. The [shared-mark retrieval protocol](../dyadic/README.md) has a different interface. The theorem here makes no claim of recovering its sample hits, of reproducing a particular dense kernel's rounding order or of improving wall time.

## A paid halfspace query

Map any finite BF16 scalar to its signed integer in units of \(2^{-133}\). Each magnitude is less than \(2^{261}\). Let \(K_i,V_i,Q\) be the resulting integer vectors and \(A_i=Q^\top K_i\). Thus \(|A_i|<2^{529}\). Define
\[
     G(Q,T)=\left(\#\{i:A_i\ge T\},\;\sum_{i:A_i\ge T}V_i\right).
\]
The threshold \(T\) is an integer of at most polylogarithmic bit length. No address list is returned. We first prove a counting and summation algorithm, then reduce the output problem to it.

At a node with \(m\) rows remove coordinates on which every key has the same value and subtract their exact contribution from \(T\). Their common values and the coordinate mask are paid metadata. The remaining dimension \(d\) is at most 128. A constant-key node is a single aggregate. A small node can instead be a raw leaf. For every other node put \(D=d+1\le129\), and in the cube \([-1,1]^D\) let key \(i\) define the linear form
\[
                 f_i(z)=K_i^\top z_{1:d}-z_D.
\]
The query point \(z\) is \((2Q,2T-1)\) divided by its infinity norm, after the coordinate removal. The denominator is positive. No form vanishes at \(z\). The sign is positive exactly for the desired inclusive predicate, even at equality of the original dot and \(T\).

### What the writer checks

Take a sample of row indices. Include the \(2D\) cube facets and the zero planes for the sampled rows. Form \(V\), the list of all distinct vertices obtained by solving \(D\) independent equalities from these planes and retaining intersections inside the cube. Exact rational elimination suffices. For a pair of vertices \(u,v\), a row **separates** them when \(f_i(u) f_i(v)<0\). Endpoint zeros alone do not count.

Let \(L=\binom{D+1}{2}\), \(\epsilon=1/(2L)\). Accept the sample only if

* for every pair in \(V\) separated by no sampled row, at most \(\epsilon m\) rows of the whole node separate that pair.

Classify all rows by their ternary sign vector at all vertices in the fixed list \(V\). For each nonempty class store its signature, exact count and signed sum of original integer values. It becomes a child. Split each class larger than \(\lceil m/2\rceil\) into halves by original order, retaining the signature for both. No child has more than \(\lceil m/2\rceil\) rows. Store the sample planes, vertices and navigation data at the parent. Singleton leaves terminate. Every check uses original key words and no live query.

### Why a bounded sample suffices

One may try a fixed number of smaller samples first, provided the pair check passes. For an existence and work bound, set \(s=2^{27}\) and draw \(s\) indices independently and uniformly with replacement. Consider two ordered lists of \(D\) defining positions each among sample positions and cube facets. Condition only on the random rows used in those lists. If either intersection is invalid, there is no bad witness from these lists. Otherwise the pair is fixed. When more than \(\epsilon m\) rows separate it, the chance that all remaining draws miss them is at most \((1-\epsilon)^{s-2D}\). Union over all lists gives
\[
 \Pr(\text{reject}) \le (s+2D)^{2D}(1-\epsilon)^{s-2D}<1/2.
\]
Indeed \(s+2D<2^{28}\), \(2D\le258\), \(1/\epsilon\le16770\), and \((s-258)/16770>8000\), while \(28\cdot258=7224\). Duplicates of points or sampled indices only reduce the number of distinct witnesses. No assumption of general position enters.

A bounded construction is also possible. For each draw try at most \(\lceil\log_2(2s)\rceil\) independent groups of \(\lceil\log_2 m\rceil\) bits, discarding integers outside \([0,m)\). Incomplete rounds restart. All \(s\) draws succeed with probability at least \(1/2\), and conditional on completion their law is the required product. A round therefore accepts with probability at least \(1/4\). After \(4(s+1)\lceil\log_2 m\rceil\) unsuccessful rounds, stream all \(m^s\) index tuples until one passes. The probability of this last branch is at most \(m^{-(s+1)}\), since \((3/4)^4<1/2\). It always finds a witness by the existence bound. Its entire expected cost, including tests, is at most a polylogarithmic term at this node. Independent fresh bits are needed only for this writer expectation. The deterministic pair checks remain necessary on every branch.

### Why the reader can aggregate

Buy the node record. Among the vertices, keep only those in the closed sample cell of \(z\). In other words no sampled form has a strict sign at the vertex opposite to its sign at \(z\). The cell is a bounded polytope containing \(z\). Its vertices occur in \(V\) because at a vertex the active normals span the ambient space. Express \(z\) as a convex combination of at most \(D+1\) of those vertices. This is possible by the convex hull property of polytopes and elimination of affine dependence. In detail, a nonvertex lies on a segment between lower-dimensional faces. Recursion reaches vertices. If a convex combination is affinely dependent, move the coefficients along a nonzero affine dependence until one first vanishes, preserving nonnegativity and the represented point. A paid implementation can enumerate the constant-size subsets and solve exact rational systems. Use only positive coefficients in the final witness. Finding any simplex from the global vertex list without the cell restriction would be unsafe.

For each child inspect its signs at the chosen vertices. If all signs are nonnegative the whole child contributes its count and vector sum. If all are nonpositive the whole child is omitted. All zeros are impossible since the actual query is tie free. Recurse only on children having both strict signs, passing the original full \((Q,T)\) to each child before its own coordinate removal. Every row in such a child separates some chosen pair. No sampled form separates that pair. By the writer check and a union over at most \(L\) pairs, these uncertain children together contain at most \(m/2\) rows. This proves the exact answer by induction. It also gives a checkable local upper bound on the rows still to resolve.

### Counting everything

All dimension-only constants below are independent of the number of different keys. The number of vertices \(v\) is at most \((s+2D)^D<2^{3612}\). For a bound on the number of realizable signatures, regard each vertex evaluation as an affine form on the space of keys. With \(v\) such forms in dimension \(d\), the number of ternary sign classes is at most \(\sum_{j=0}^d 2^j\binom vj\). Indeed, adding a form splits a relatively open convex sign class into three only if both strict signs occur. Each such split induces a distinct class on the new zero plane. This gives the recurrence \(F(v,d)\le F(v-1,d)+2F(v-1,d-1)\), with both zero-parameter bases equal to one. Identically zero or constant forms add no classes. Hence the fanout after optional splitting is at most \(B=2(1+2v)^{128}<2^{463000}\).

With \(\alpha=1-1/500000\), the uncertain sizes obey
\[
        \sum_i m_i^\alpha\le B^{1-\alpha}(m/2)^\alpha
        =\theta m^\alpha,\qquad\theta<1.
\]
The total number of visited nodes is at most \(m^\alpha/(1-\theta)\) by induction, enlarging the constant for any fixed leaf cutoff. The work at one node includes all vertex reads, exact feasibility and sign tests, inspection of every child, and vector additions. Each is fixed in number as a function of dimension. Determinants have bounded bit length for fixed original words, and counts, addresses, offsets and integer sums add \(O(\log(n+1))\) bits. There is no real-arithmetic oracle. A node costs at most polylogarithmic bit work and backing lines. In particular all local enumeration, repeated queries, address arithmetic and output rounding are included.

One successful node construction takes expected \(O(m\operatorname{polylog}(n+1))\) bit work. Class formation can use sorting. The tree has logarithmic depth and linear node count since each nonleaf has at least two nonempty children. Keep a chronological forest with one static tree per occupied bit of \(n\). Append a singleton, then merge equal-size blocks by rebuilding from original rows. Retain the native backing and pay its read on every rebuild. Each row participates in at most \(1+\lfloor\log_2 n\rfloor\) such levels. Building the forest from scratch and all appends together cost \(O(n\operatorname{polylog}(n+1))\) in expectation. A carry that constructs and replaces trees can use linear nodes of temporary storage. The reader buys the directory, including lengths and offsets, and sums local replies across all roots. The sum of their sizes to power \(\alpha\) is at most \(n^\alpha/(1-2^{-\alpha})\).

The combinatorial argument does not enumerate the BF16 alphabet. For the range oracle alone it still works if input integer precision grows polylogarithmically with \(n\), at fixed dimension. Determinants, threshold comparisons and exact sums then acquire only polylogarithmic bit costs. The FP32 error proof below uses the native BF16 format.

## Replacing score enumeration with range sums

The algorithm in [bucket.py](bucket.py) finds the largest integer dot \(A\) by a paid binary search over \([-2^{529},2^{529})\). The interval has length \(2^{530}\), so this takes 530 calls to \(G\). Keep exactly those halfspace counts and signed sums given by the index. No maximum is supplied.

Put \(p=\operatorname{bitlength}(n)+24\), \(u=2^{-p}\), \(h=2^{263}\), \(\delta=h/(2^{266}\sqrt{128})=1/(8\sqrt{128})\), and \(J=96p\). For each \(j=0,\ldots,J-1\) use the cumulative reply \(G(Q,A-(j+1)h+1)\). Subtract the preceding reply, starting with zero. The difference describes exactly the rows whose integer deficit \(A-A_i\) lies in \([jh,(j+1)h)\). One may stop once all rows have been counted. This costs at most \(530+96p\) range calls per head, including ties at bin boundaries.

For all rows in bin \(j\) use the same downward weight
\[
    \widetilde w_i=2^{-p}\operatorname{slow}(-(j+1)h,p).
\]
Here [the integer coefficient routine](../dyadic/terminal.py) approximates \(\exp(-(j+1)\delta)\) from below with error at most \(2u\). [Coefficient proof and nearest-even converter](../dyadic/issuer-proof.md). Briefly, very large deficits already have exponential below a grid unit. For smaller deficits, divide the nonnegative exponent by a power of two exceeding \(2p\), round the reduced argument upwards using an integer square-root test, take an odd alternating Taylor partial sum and square downwards repeatedly. The guard bits bound the cumulative rounding and argument error before the final floor. All terms share a polynomial-bit denominator. No expression requires forming an exponential of an arbitrarily large positive score.

The true weight is \(w_i=\exp(-(A-A_i)/(2^{266}\sqrt{128}))\). On each bin the weight at the right deficit endpoint is at least \(e^{-\delta}w_i\). Since \(1-e^{-\delta}\le\delta<1/64\), and omitted rows have \(w_i\le e^{-J\delta}<e^{-p}<u\), every row satisfies
\[
        0\le w_i-\widetilde w_i\le \rho w_i+2u,\qquad \rho=1/64 .
\]
All omitted rows receive zero. In particular this bound includes every contribution from keys or values never bought individually. The reader multiplies each count and signed sum by the same integer coefficient and accumulates exactly. It keeps no full-length temporary vector. There are \(O(\log(n+1))\) occupied-bin records with \(O(\log(n+1))\) bits each. The head receipt uses \(O(\log^2(n+1))\) bits. A rational lower approximation can be identically zero far into the tail.

## Actual FP32 certificate

Split \(w_i-\widetilde w_i=a_i+b_i\), taking \(a_i\) to be the smaller of the deficit and \(\rho w_i\). Then \(0\le b_i\le w_i\), \(\sum b_i\le2nu\le\epsilon D_w\) with \(\epsilon=2^{-23}\), since \(D_w\ge1\). The approximate denominator is at least \((1-\rho-\epsilon)D_w>0\). In this binning the maximum need not receive coefficient one.

By centering at \(o\), \(\sum w_i\|v_i-o\|^2\le D_w M^2\). Cauchy–Schwarz gives \(\|\sum a_i(v_i-o)\|\le\rho D_w M\) and \(\|\sum b_i(v_i-o)\|\le\sqrt\epsilon D_w M\). Thus the unrounded rational result \(y\) has
\[
              \|y-o\|\le\frac{\rho+\sqrt\epsilon}{1-\rho-\epsilon}M.
\]
The exact integer nearest-even converter emits \(x\) from the rational sums. To see why absolute subnormal gaps cannot break this relative claim, for each coordinate let \(E_j=\sum_i w_i v_{ij}^2/D_w\). Native nonzero magnitudes are at least \(2^{-133}\), so \(|o_j|\le 2^{133}E_j\). In the FP32 subnormal interval the distance of \(o_j\) to the nearest word is at most \(\min(|o_j|,2^{-150})\), with square at most \(2^{-17}E_j\). In the normal range the relative error bound \(2^{-24}\) and \(o_j^2\le E_j\) suffice. Means stay within the largest finite BF16 magnitude. Hence a nearest word vector \(z\) to \(o\) has \(\|z-o\|\le2^{-17/2}M\). Nearest rounding of \(y\) gives
\[
           \|x-o\|\le \|z-o\|+2\|y-o\|
           \le\left(2^{-17/2}+\frac{2(\rho+\sqrt\epsilon)}{1-\rho-\epsilon}\right)M
           <0.036 M
\]
for \(M>0\). At \(M=0\) all original values are zero and the converter returns zeros. For an exact rational check, \(2^{-17/2}<28/10000\) and \(\sqrt\epsilon<35/100000\). This proof is deterministic for each head, hence simultaneous across all of them. It requires no failed-check tail or scan with uncharged probability.

## A small check and a limitation

Take one variable key coordinate, sorted values of that coordinate \((-1,-1,0,1,1,1)\), and a sample with both endpoint types. In the two-dimensional dual cube a pair with no strict sample separator can have at most the single zero-key row separating it, meeting the \(1/6\) test. With \(Q=1,T=0\) in integer units, \(z=(1,-1/2)\) is a combination of \((1,-1),(1,1)\) with weights \(3/4,1/4\). The two negative rows are excluded and three positive rows included. Only the zero row recurses, and equality there makes the count four. Replacing one positive row with another zero forces rejection of this same sample. [Exact small checks](review/geometry/README.md)

The proof explains a limit of the method. The fanout bound, the sample cap and the number of vertices depend severely on dimension. A functioning bounded leaf scan can be cheaper than even constructing a single general full-rank vertex list at the measured lengths. The asymptotic theorem does not extrapolate the [finite shared-mark traffic measurements](../dyadic/histories.md). A practical use of the range reduction needs inexpensive structure in the actual keys. The calibrated 16K experiment is separate from this deterministic claim.

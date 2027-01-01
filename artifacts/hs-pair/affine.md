# When neither axis is labelled

The hidden-axis proposal is §7 of the [supplied *HS-four-directions*](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md). This note gives the proof, the limit of the inference from orthogonality, and the parts retained when allowing [exceptional columns](holes.md).

Let $d=Bt$ with dyadic factors, possibly one. Up to arbitrary independent signed permutations of both axes the raw table has entries
$$
             W_B[a,b]\,A_b[y,j].
$$
Each $A_b$ is an unknown order-$t$ sign Hadamard. Read scalar entries. Dephase the binary table by adding row and column bits to make one chosen row and column zero, retaining the original signs. This takes two lines. Changing anchors on normalized point vectors amounts to translation and a linear isomorphism. For example, when the zero coordinate changes to $l$ the map is $x\mapsto x+x_l\mathbf1$, with inverse given by the old zero coordinate. Affine incidence and translation groups survive.

Supply an integer $r=\mathrm{polylog}(2d)$. In each private table of dephased column bits assume every column is in some affine flat of at least $t/r$ columns of that block. Flats may intersect and need not share directions. The same promise holds for the full dephased columns within a block. Taking differences with an anchor row gives an injection on the normalized bits. Replication, adding an outer character and dephasing at a column preserve the flats.

**Conclusion.** In this orientation one can recover the labelled sign table in compact form deterministically in $\widetilde O(d)$ probes and work. In either orientation, even if which one is promised is unknown, [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for any real bank costs $\widetilde O(md)$ including setup in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement). The result allows large integer registers and concerns signing. It does not require $t^2\le d$, and supplies no fast exact real transform.

## Sample all the flats at once

Here is the form with some slack needed later. Of $N$ distinct binary points, $N$ dyadic, assume all but at most $c$ belong to contained flats of size at least $N/r$. Call qualifying points regular and the others holes. Allow $c$ polylogarithmic in $2d$. Put $C=8r^3+c$.

* Take qualifying flats as long as a new one adds at least $N/(2r)$ points. There are at most $2r$. Every qualifying flat $T$ meets some selected flat $A$ in at least $N/(4r^2)$ points. Indeed the union missed fewer than $N/(2r)$ points of $T$. Translate the intersection within $T$ to see that for each $x\in T$ the coset $x+\operatorname{dir}A$ contains at least that many points of $T$. For each chosen direction there are at most $4r^2$ such cosets. Add singleton holes. Thus $C$ ambient flats of size at most $N$ cover the points, even if the cover contains extra points. Their binary linear rank bounds the point rank by $C(1+\log_2 N)$.
* Given access to $u$ rows separating these columns, get injective labels by starting empty, finding two colliding columns, searching the $u$ rows for a difference and reading that row across all columns. Each new row is linearly independent. Sorting and reads therefore cost $\widetilde O(N+u)$ in all. The labels are a linear projection injective on the point set. A list that separates all points need not span their ambient space.
* Let $l=\log_2 N$ and handle $N=1$ directly. Apply [rank dispersers](../kh-sprint-2026-12-19/h1/dispersers.md) to the labels. This gives a polylogarithmic list of linear maps to $l$ bits such that for every $l$-space one map is injective on it. Smaller spaces extend to dimension $l$. For each map count label multiplicities. On $l$ bits generate [a small-bias list](../kh-sprint-2026-12-19/h1/rank2.md#1-a-universal-list-of-pairs-with-a-density-guarantee) of bias $\epsilon=1/(16r(C+1))$. For each listed value having at most $H=8rC^2$ preimages, take **all** of them. This takes $\widetilde O(N)$ time and keeps polylogarithmically many points.
* An affine flat's indicator has Fourier coefficients of total absolute value one. Thus its frequency in the list is within $\epsilon$ of its uniform density. Take either affine half of a qualifying flat, or the whole singleton. Under a map injective on the flat its image has density at least $1/(2r)$. Any heavy value lies in the image of a covering flat with more than $H/C$ preimages there. Each such image has density at most $C/H$ by uniform fiber size in that covering flat. The fraction in the half avoiding all these images is at least $1/(2r)-C^2/H-(C+1)\epsilon>0$. Hitting both halves of every hyperplane means the retained points **inside each qualifying flat** affinely span it. Projection lifts this assertion because injectivity holds on that flat.

No cover or list of the original qualifying flats is computed.

## From one singleton to a true slope on every column

Write $M$ for the full dephased binary matrix. Translation of the outer address adds a vector independent of the row. The group $D$ of these translations has size $B$, and equality of their slopes means exactly that two columns are in the same true block.

Follow the [singleton construction](../kh-sprint-2026-12-19/h1/two-groups.md#1-separating-one-point). Read two different rows in the current cell of row labels, add a whole column on which they differ, and continue into the smaller child. In at most $\log_2 d$ stages one label is a singleton. Compute the period space $G$ of the frequency array of these labels by Walsh transform and binary elimination. True shifts inject into label space since one label is unique. Thus $G$ contains $D$ and every genuine full row translation. Work initially with $B$ known. For the current $G$ put
$$
          P=|G|,\qquad q=P/B,\qquad n=d/P=t/q.
$$
The orbit of the singleton consists of uniquely named physical rows $\rho(g)$. Form $h_j(g)=M_{\rho(g),j}+M_{\rho(0),j}$. Predict it by the functional $\lambda_j$ interpolated on a basis of $G$. This prediction is linear in the full column.

Whenever some $h_j$ disagrees, read all its values. The shifts giving constant derivative form a proper subgroup of $G$ containing every genuine translation. Replace $G$ by it and restart. Compute it by annihilating differences of frequencies in the Walsh support of $(-1)^{h_j}$ as in [two-stage discovery](../kh-sprint-2026-12-19/h1/two-walsh.md#2-making-the-whole-orbit-linear). There are at most $\log_2d$ strict cuts. If the predicted counts are nonuniform, their Walsh transform gives a nonzero frequency where the actual sum must vanish by row orthogonality. Read that row to find a disagreement. Otherwise each label occurs $n$ times.

Use rank dispersers to choose labels $J\subset G^*$ hitting every affine half of every flat of size at least $q/r$, and $R_0\subset G$ hitting every affine half of every $B$-flat (sizes here count points). Include qualifying singletons. The sizes and construction work are $\widetilde O(Br)$ and $\widetilde O(q)$ respectively. Test the prediction on $R_0$ at all columns whose label is in $J$. This costs $\widetilde O(qnBr)=\widetilde O(d)$.

A pass first gives correctness on the entire singleton orbit for **these** columns, since both functions are affine on each coset of $D$. Any qualifying private flat maps onto at least $(t/r)/n=q/r$ predicted labels, by the predicted multiplicity alone. Its tested labels span that image. Within the flat, all their preimages together span the whole flat because each full fiber contains all kernel directions. At fixed $g$ the discrepancy is linear in a full column, proving the prediction on every regular column. At this stage of the basic proof every column is regular. In the extension a [separate test](holes.md) is required here.

Consequently every label fiber lies in one private block, since its slope restricts correctly to $D$. On a qualifying flat within that block the label takes at most $q$ possible values. Each nonempty intersection with a fiber is therefore itself a contained flat of size at least $t/(rq)=n/r$. **The same density promise passes to the fiber.** This time knowing the actual slopes matters.

## Expose the row translations

In each orbit of row labels under the surviving group $G$, hit every $D$-coset for every possible $D$ of size $B$, using the [uniform affine lists](../kh-sprint-2026-12-19/h1/two-groups.md#2-short-samples-which-span-each-orbit). Keep every row over those labels. Multiplicity is constant on each orbit, so the resulting $R$ has size $\widetilde O(t)$. Its rows separate columns inside each label fiber, because their differences are constant on true outer row orbits.

In every label fiber in $J$ take the small column sample above, using the $R$ rows for label discovery. Cost $\widetilde O(n+t)$ per fiber, $\widetilde O(d)$ in total. Their union $S$ has size $\widetilde O(B)$ and spans every qualifying original flat with points in it, by the intersection and full-preimage arguments. Read $R\times S$.

Two distinct rows differ at $d/2$ columns, hence in at least $B/2$ blocks. In each such block their difference is detected on the sample by linearity. With up to $c\le t/4$ holes per block at least $B/4$ blocks still give detections, even after deleting all holes for the analysis. Thus greedily maximizing the number of colliding pairs split on $R$ takes polylogarithmically many columns of $S$. Use child counts to score them in one traversal per iteration. Add these whole columns to the row labels. Previously colliding rows can be translated together under $D$ to the same sampled label where both are retained. Their differences are unchanged, so all extended labels are distinct.

Find their translation stabilizer by the [sparse trie](../kh-sprint-2026-12-19/h1/fingerprint.md#a-deterministic-subroutine-on-sparse-binary-sets). Restrict to shifts projecting on the old coordinates into $G$. This candidate $K$ contains all genuine shifts and projects injectively by the singleton. A shift $v$ acts by a known permutation $\pi_v$. At each generator test
$$
           M_{\pi_v(i),j}+M_{i,j}+M_{\pi_v(0),j}=0
           \quad (i\in R,\ j\in S)
$$
with $0$ the dephasing row. The left side is constant on true outer row orbits because label shifts commute. It is linear in the full column, so a pass gives the equality everywhere on all regular columns. If it fails at any $(i,j)$, retain only periods of
$$
        w\mapsto M_{\pi_w(i),j}+M_{\pi_w(0),j}
$$
on $K$. This excludes $v$ while retaining all genuine shifts. A Walsh transform costs $\widetilde O(d)$ per cut. In the basic case a pass on every generator proves $K$ is the full translation group. With holes, [one more test](holes.md) is necessary.

## A compact description and one common mask

Put $N=d/|K|$. Index rows by $(a,y)$ with $a\in K$ and $y$ one of $N$ representatives. Reading generator images of the dephasing row gives each column's slope $\mu_j\in K^*$. These have uniform multiplicity $N$ by Walsh inversion on that orbit. Thus
$$
           M_{(a,y),j}=a\cdot\mu_j+C_{\mu_j}[y,j].
$$
Each slope fiber lies in one true block. On a qualifying flat the slope has at most $|K|/B$ values. Every nonempty intersection with that fiber therefore contains at least $N/r$ points. Restriction to representatives is injective on the fiber. Within each $C_\mu$ obtain pivot labels, read the small sample on all representatives and extract a column basis. Its rank is polylogarithmic. Read a nonsingular row minor across the remaining columns and solve for binary coordinates. This includes rank zero and costs $\widetilde O(N)$ per slope. It yields $C_\mu[y,j]=x_{\mu,y}\cdot b_j$ on polylogarithmically many bits. Total storage and work are $\widetilde O(d)$.

If $B$ is unknown, try all dyadic guesses. Cap sizes, pivots, cuts and greedy steps by their displayed bounds (using the generated list sizes and the guaranteed pair-split fraction). Drop inconsistent attempts. Take the union of all surviving separating panels, intersect the restrictions to the initial label group from their genuine-period-preserving cuts and use all surviving rectangles for generator tests. The correct guess suffices for detection, and no test removes a genuine shift. For signing alone, the following list method also suffices.

For [packed integer queries](../kh-sprint-2026-12-19/h1/factor-codes.md#substituting-row-bits-in-a-residue-calculation), let $E$ be the row idempotents there. Pack the outer bits and physical signs as usual. For the private part compute, at every bit $i$,
$$
       U_{\mu,i}=\sum_y x_{\mu,y,i}\left(\sum_a E_{a,y}\right).
$$
Use factors $1-2U_{\mu_j,i}$ at the bits set in $b_j$. Form the inner sums once. In the transposed direction, with $E$ now indexed by $j$, form
$$
  V_{\mu,i}=\sum_{j:\mu_j=\mu} b_{j,i} E_j,\qquad
  T_{y,i}=\sum_\mu x_{\mu,y,i} V_{\mu,i}.
$$
Column $(a,y)$ uses $1-2T_{y,i}$ for **every** private bit. Each residue selects its own block, so the sum is exactly the required parity in the product of sign factors. Both arrangements cost $\widetilde O(d)$ per coding step since $|K|N=d$. The absolute values of the packed bits are at most $d$ times the modulus product. The register and decoding bounds and the [scan proof](../kh-sprint-2026-12-19/h1/scan.md) apply unchanged.

For unknown orientation try both under the same caps and keep syntactically valid sign descriptions. At least one is exact. Sign for one candidate and compute its [rounded bank certificate](../kh-sprint-2026-12-19/h1/circuit.md#checking-the-result). Evaluate the same signed integer bank on the remaining candidates. If all products agree, the certificate works. Otherwise read a disagreeing physical row in full. Compare that row to the two predictions, discard at least one false candidate and repeat. Each entry is evaluable in polylogarithmic work. This also handles polylogarithmically many guesses and proves signing without needing to identify the orientation.

## A boundary from orthogonality

The [replay](affine.py) uses the supplied §8 order-32 witness. Neither dephased axis has a nonzero period. Counts of contained affine flats are

|Size|Rows|Columns|
|---:|---:|---:|
|1|32|32|
|2|496|496|
|4|180|120|
|8|3|0|
|16|0|0|

In the $a$-fold tensor power each axis is a linear injection of the Cartesian power of that point set. Restrict all coordinates except one to the origin to see injectivity. A translation preserving the product projects to a translation in every factor, hence is zero. This precludes an outer Walsh factor $B>1$ in either orientation. Every contained flat projects to a contained flat in each factor. The largest possible sizes are exactly $8^a$ and $4^a$, attained by products. Even at $B=1$ these are eventually smaller than $32^a/r$ for polylogarithmic $r$. Every point then fails the condition.

This corrects a detail in the handoff. An anchor change can alter weights of XORs of four distinct points, for example from 12 to 20 on this table. Affine invariance suffices. This family is already accessible through [bounded tensor recovery](../kh-sprint-2026-12-19/h1/tensor.md), so the example refutes a structural implication only.

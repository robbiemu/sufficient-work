# Raw recovery and signing at dephased binary rank at most k+2

Let D=2^k and m≥1. Work in the scalar sign-table model with exact-real arithmetic and short indices. Use the **linear rank disperser** of [Theorem 1](../../../drafts/rank-dispersers-and-hadamard-signing.pdf) as summarized in [the construction note](dispersers.md). For every n and r≤n, in poly(n+1) time generate poly(n+1) binary maps from n bits to r bits with one injective on each prescribed r-space. In particular, after transposing, some map S from r bits to n bits has BS nonsingular for any prescribed full-row-rank r by n matrix B. The proof uses this linear-map form, a stronger premise than just a list of points hitting affine systems.

The following argument gives deterministic exact recovery of binary factors and anchor signs in D poly(k+1) time, and hence [H1 selection](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) plus all transforms in D poly(k+1)+O(mD(k+1)) time, for every input of the stated rank. There is no limit on the number of changed entries, and the two unknown binary factors need no special form.

## 1. A universal list of pairs with a density guarantee

Fix ε=1/10. Take n-bit row and column labels, each ranging over its entire cube. For any r,s,h≥0 with r+s+h=n, let the row label have r independent affine equations and h further binary linear coordinates independent modulo the equations. On the column side use s independent affine equations and h further binary linear coordinates independent modulo them. Suppose a rectangle consists of all labels meeting the respective equations and mapping into arbitrary subsets of the h further coordinates of densities α and β. The equations and the further coordinates are all unknown, and can be different on the two sides.

There is a list of 2^n poly(n+1) addresses, generated in that time, such that a missed rectangle necessarily satisfies

    αβ ≤ ε²(1−α)(1−β).                                              (1)

Include all allocations r,s,h. For each, enumerate row maps S from r+h bits to n bits by the transposed black box, and column maps T from s+h bits to n bits independently. Keep only full-column-rank S,T. Some S and T make the combined equations and further coordinates invertible on the respective parameter spaces, by applying the guarantee to their linear parts. For the good choices, the equations alone cut out affine h-flats among row parameters u and column parameters v.

Enumerate full-row-rank maps R from r+h bits to h bits and Q from s+h bits to h bits using the same black box independently. Some pair maps these two affine flats bijectively to h bits, by injectivity on the directions. For every choice of the four maps and each shift t from an ε-biased multiset in h bits, enumerate

    (Su,Tv)    over all pairs satisfying    Ru + Qv = t.

The enumerated equation is known, of rank h, so this is exactly 2^n pairs per choice. With the good maps, restricting to the unknown equations leaves all pairs z,z+t on h bits and the sets of further coordinates are individually bijective affine functions of those points. Every nonconstant character averages to magnitude at most ε over the shifts. Fourier expansion and Cauchy–Schwarz give a lower bound αβ−ε sqrt(α(1−α)β(1−β)) on the fraction of successful pairs in that restricted list. This proves (1), including the cases of zero densities. In particular h=0 hits affine products of total codimension n. Lower codimension works by taking subflats. Dimension zero maps and shifts have their evident one-element conventions.

For completeness one can use the shifts indexed by a,b in a binary field of size q, the least power of two at least max(2,10h), with entries L(b a^i), 0≤i<h, for any fixed nonzero binary linear functional L. Every nonzero character gives a nonzero polynomial in a of degree <h. The average over b vanishes off its roots, giving the claimed bias. Construct the field in poly(n+1) time by enumerating degree-log₂q monic polynomials and testing all proper factors of degree at most half. Keep repetitions when computing averages.

## 2. The hard pivot at Walsh

Let W[x,y]=(-1)^{x·y} on k bits. Suppose the actual table is $W(x,y)(-1)^{E(x,y)}$ and is Hadamard. The error has binary rank at most two. We claim the list in Section 1 with n=k finds a witness whenever E is nonzero.

A nonzero rank-one error R(x)C(y) has a paired-flat witness. Orthogonality forces R invariant under every frequency of C, by comparing a switched row with an unswitched one. If V spans these frequencies then C is constant on V-perp cosets and R on V cosets. Every changed entry lies in a product of these cosets of total dimension k.

Assume rank two. Use any factorization

    E(x,y)=det(F(x),G(y)),    F,G taking values in the two-bit plane.

The binary determinant is a nonsingular pairing. Each label set spans the plane. For a nonzero symbol i define f_i(x)=det(i,F(x)) and g_i(y)=det(i,G(y)). These are zero-one indicators, also viewed as real functions when taking Walsh coefficients. Thus f_i is one precisely when F is one of the other two nonzero symbols.

### Removing common periods

If F has a nonzero period, choose dual bases so x=(x',b), y=(y',c) with b,c single bits and F independent of b. Fix any value of c retaining a nonzero error and omit b. The reduced table of order half is still Walsh with the restricted error and is Hadamard, since orthogonality of distinct reduced columns follows by dividing the original inner product for columns with this c by two. The same reduction is available if G has a period. Stop on reaching rank one, or when neither side has a period. No such choices have to be computed.

After these restrictions, let ℓ be the remaining dimension. In the original two cubes the branch has r independent affine row equations and s independent affine column equations, with r+s=k−ℓ. On each of these two flats the current ℓ-bit label is an affine surjection. This follows inductively since one side projects off a bit and the other fixes a bit. Output offsets can be absorbed in the sets of allowed labels. The original error restricted to this branch is exactly the pullback of the reduced error. Thus a reduced rank-one witness lifts to a product of codimension k. Also any application of Section 1 within the reduced labels with indices r',s',h such that r'+s'+h=ℓ is available through the original list, using r+r',s+s',h.

### A column density on a slice

Now assume neither F nor G has a nonzero period and rank is two. Write a_i=Pr(F=i), b_i=Pr(G=i) on the reduced cubes. For nonzero i, let j,l denote the other two nonzero symbols and put

    A_i = a_j+a_l = E f_i,      B_i = b_j+b_l = E g_i.

Here expectation is uniform. Let V_i be the period subgroup of f_i, of dimension p. For any nonzero t with G-side coefficient ĝ_u(t) nonzero, we have

    F(x+t)+F(x) ≠ u  for every x,                                   (2)

because the row product sums to zero in both Hadamards and their difference at that pair would give twice the coefficient times the order.

Two consequences are essential.

* On V_i outside zero, ĝ_i vanishes. Indeed translating by t in V_i can only change F by 0 or i, and if t is nonzero there is a change somewhere by absence of common periods.
* The Fourier supports of g_j and g_l overlap only inside V_i. At an overlapping nonzero t, (2) excludes both changes j and l, so t is a period of f_i.

Partition the columns by the p linear coordinates obtained by restricting y to V_i, i.e. by the cosets of V_i-perp. Let W_u be the conditional probability of G=u in this partition. Averaging a function on each coset retains just its frequencies in V_i. The first consequence gives W_j+W_l=B_i identically. By the second and Parseval the product expectation of g_j and g_l is unchanged on replacing each by its conditional average. Their pointwise product is the indicator of G=i, hence

    b_i = E[(W_i+W_l)(W_i+W_j)]
        = E[W_i²] + B_i b_i + E[W_j W_l]
        ≤ b_i M_i + B_i b_i + b_j b_l,                               (3)

where M_i is the largest W_i. The last inequality uses W_j+W_l constant, so their covariance is nonpositive. In particular for i maximizing b_i,

    M_i ≥ 1−B_i−b_j b_l/b_i ≥ 1−(3/2)B_i.                             (4)

Here b_i>0 by rank, and b_j b_l/b_i ≤ min(b_j,b_l) ≤ B_i/2. This estimate does not say that *every* rare color becomes dense on a slice.

All rows where f_i=1 and all columns of the maximizing slice with G=i form a rectangle of errors. The row predicate uses only ℓ−p coordinates since f_i is invariant on V_i. The column predicate uses p fixed equations and ℓ−p free coordinates. These meet the budget of Section 1 exactly, with r'=0, s'=p and h=ℓ−p. Consequently, under a miss,

    A_i M_i ≤ ε²(1−A_i)(1−M_i).

If B_i≤1/3 then M_i≥1/2 by (4), giving

    A_i ≤ 3ε² B_i            for i maximizing b_i and B_i≤1/3.           (5)

The transposed version holds for a maximizing row symbol. No assumption was made on the sizes of the two period subgroups or on existence of any affine pieces of F,G.

### The contradiction

Take i maximizing b_i, and u maximizing a_u, among nonzero symbols. Thus B_i and A_u are minima over nonzero symbols. If B_i>1/3, there are two different nonzero column symbols of mass at least 1/6, since the sum of the two smaller masses exceeds 1/3. Every nonzero row symbol v pairs to one with at least one of these. By (1) on the *whole* reduced cube, using r'=s'=0 and h=ℓ, a miss forces a_v≤6ε². Hence A_u≤12ε²≤1/3. The transposed (5) gives B_u≤3ε² A_u<1/3, contradicting B_u≥B_i. Thus B_i≤1/3 and symmetrically A_u≤1/3.

Apply (5) both ways:

    0 < B_i ≤ B_u ≤ 3ε² A_u ≤ 3ε² A_i ≤ 9ε⁴ B_i.

Positivity follows from rank two. The last multiplier is below one, proving that a miss is impossible.

## 3. The last pivot at k+1

The prediction P is now a Hadamard restriction of Walsh to two known D-point label sets X,Y spanning k+1 dimensions. The residual rank is at most one. If nonzero, this is a single valid switch.

In the ambient k+1 bits find a nonzero frequency h of 1_Y. It exists by inversion. Then h is outside X+X by orthogonality, so translation by h cannot preserve X. Find a frequency t of 1_X with h·t=1, again by inversion. Similarly t is outside Y+Y. Each of X,Y is a transversal of pairs along h,t respectively, since each has size half the ambient. Project X along h to t-perp and Y along t to h-perp. The pairing of the complements is nondegenerate. In dual bases P is Walsh with a rank-one change in bits from the product of the two omitted coordinates. By the single-switch argument at Walsh, a further dual change of bases gives

    P(a,b;c,d) = (-1)^{a·c+b·d+f(a)g(d)}.

Use p,q for the lengths of a,b with p+q=k. All transforms, basis calculations, conversions and address tables cost D poly(k+1).

Write the unknown switch as A(a,b) B(c,d). Denote by A_a its b-fiber, and by B_d its c-fiber. Let H be the span of the frequencies of the indicators of all B_d and K the span of those of all A_a. For a generator z of H from this set and any a,

    M(d) = (-1)^{(f(a)+f(a+z))g(d)} sum_{c in B_d} (-1)^{z·c}

is nonzero somewhere. For each frequency w of M the two rows (a,b),(a+z,b+w) have nonzero inner product restricted to B for every b. Therefore A_a+w=A_{a+z}, or the switch would violate orthogonality. For equal rows the equality is automatic. Following generators, A_a are translates along a+H. Similarly B_d are translates along d+K. Also A_a is invariant under K-perp and B_d under H-perp by inversion.

Start with any active pair of fibers. To hit the switch, it suffices first to hit their a+H and d+K. For each such resulting pair of coordinates the b- and c-fibers still contain cosets of K-perp and H-perp. Take Cartesian products of four affine hitting lists on a,d,b,c of respective ranks

    p−dim H, q−dim K, dim K, dim H.

These sum to k. Enumerate all p+1 and q+1 possible dimensions. Generating and testing all lists costs D poly(k+1). The fiber translates need not be affine functions of a and d.

## 4. Recovery, signing and scope

Dephase using two anchor lines. Use binary Schur-complement pivots as in [the first pivot proof](probes.md), reading both lines of each newly found pivot. At pivot size z the residual rank is the dephased binary rank minus z. When predicted row labels coincide, compare both actual rows with the prediction to find an error by orthogonality. Handle column collisions likewise. Below k pivots collisions are inevitable. At k with distinct labels the prediction is Walsh and Section 2 applies. At k+1 with distinct labels test whether P is Hadamard. For a nonzero occurring row-label difference h the corresponding Walsh coefficient of 1_Y is the inner product of predicted rows with difference h. Compute these coefficients and the pair-sum counts of X by Walsh transforms and a convolution. If orthogonality fails, find the offending pair by scanning X and read both actual rows to get an error. Otherwise use Section 3. At k+2 the prediction is exact. Each of at most k+3 stages costs D poly(k+1), including setup.

For the m real rows use the weighted Walsh selector of [the composition note](compact.md) in width ≤4D with zero weights for unused output labels, placing inputs at the actual distinct column labels and padding the rest with zero. This gives the peak factor sqrt(2 ln(2mD)/D) after restoring scale and known row signs and absorbing the known column signs into the shared mask. The further cost is O(mD(k+1)) under the exact-real convention. The unrestricted H1 criterion remains open. At residual rank three, a common Fourier coefficient of two label predicates no longer forces a period of a scalar component, since excluding two changes can leave six options in an eight-symbol space. This proof needs a new idea for that case.

## 5. Small example and checks

Split off the high bit b of x and c of y at D=256, writing the remaining seven bits as z,w. Set A=1[z=127] and g=1[w=127]. Use F=(b,A) and G=(c+g,g), so E=bg+A(c+g). The first term simply relabels the high column bit as c+g. In those relabeled coordinates the second is a valid rank-one switch, since its row indicator uses z and its column indicator uses only the high bit. Both labels have no period and the error is sparse. For i=(1,0), f_i=A and V_i is the high-bit row direction. The maximizing column slice is c=1. It has G=i with probability 127/128 while A_i=1/128. Those two densities make the left side of (1) one hundred times the right side. This demonstrates why a rare row predicate can still be paired with the column slice. Whole-cube density alone at fixed bias would eventually be too small in this sequence.

Run `python3 -B rank2_check.py` with Python 3.11 or newer next to these notes. It checks the per-shift address counts and bijections for one scrambled instance in seven bits, the spectrum of all 16,384 field-generated shifts on twelve bits (maximum nontrivial bias 1,152/16,384), 2,688 order-eight anchored full-rank two-bit factorizations without periods satisfying orthogonality, and the sparse example at orders 8,32,256. It checks the four-list detection rule for all 52,288 nonempty valid switch instances, counted with multiplicity, in the order-eight 2+1-bit splits, allowing every choice of the two underlying Boolean functions. Here g is a function of one bit, so the underlying predictions do not have full rank k+1. This last check uses small exhaustive point sets instead of a rank-disperser implementation. These are finite checks of proof ingredients. They do not run a uniform near-linear generator, recover arbitrary raw tables, certify asymptotics, or check the weighted selector.

## 6. A genuine pivot, separation from the area condition and a limit

The sparse example itself is a permuted Walsh table. In the changed exponent the high part is $(b+A)(c+g)$, so it has binary rank $k$ and cannot be the actual residual of a $k$-pivot prediction. There is a lift for any anchored $E$ relative to Walsh that preserves the Hadamard property. With two new bits on each side use
$$
 x\cdot y+ac+bd+ad E(x,y).
$$
Rows differing in $a$ cancel on $c$. For equal $a$ and unequal $x$ sum on $y$ at each $d$, using one of the two given Hadamards. For equal $a,x$ but distinct $b$ sum on $d$. Since $E$ is zero on both anchor lines, all unit pivot lines are unchanged. The identity minor now leaves a residual of exactly the old rank. Indeed the only nonzero block is a repetition of $E$ at $a=d=1$. The lifted order-256 example has width 1,024 and rank 12 after adding the two bits, with 2,040 changed cells.

For an example of the **last** pivot, take three bits per group and number them from zero. Use
$$
 f(a)=a_0a_1,\quad g(d)=d_0d_1d_2,\qquad
 A(a,b)=a_0(b_2+a_2),\quad B(c,d)=d_0(c_2+d_2).
$$
The prediction and actual table have ranks 7 and 8 at order 64. With $a,c$ in the low bits, extend the six unit rows by row 3 and the six unit columns by column 60. This minor is invertible and the chosen lines are untouched by the final switch. All 32 projection pairs selected by the Fourier-support rule in Section 3 give a $3+3$ split with $\dim H=\dim K=1$.

**Quadratic distance.** For any fixed order-$n$ dephased sign Hadamard $B$ of binary rank exceeding $\log_2 n$, some product of two rows is distinct from every signed row. Otherwise the rows are closed under multiplication since their first signs are positive, making their bits a subspace of dimension $\log_2 n$. Include the all-positive row to make a triple. Write $\rho>0$ for the minimum fractional Hamming distance of the product from a signed row. In $B\otimes W_t$ any triple over these three base rows has product at distance at least $\rho D$ from every signed row, where $D=nt$. This follows by fixing the Walsh column and summing distances over the $t$ choices.

In a signed permuted Walsh table each triple product is a signed row and, fixing two indices, its partner index permutes the third index. Draw three indices independently uniformly in their respective size-$t$ blocks. Each of the three indices and the Walsh partner has atom probabilities at most $1/t$. If the two tables differ at $L$ cells, the expected sum of the edit counts in these four rows is at most $4L/t$. It is always at least $\rho D$ by the triangle inequality for the triple product. Thus $L\ge\rho D^2/(4n)$. Tensoring with Walsh adds $\log_2 t$ to the dephased rank, by independence of the two anchored row spaces. For the order-64 table above the product at rows $(59,63,0)$ has minimum distance 16 from a signed row, so $\rho=1/4$ gives $L\ge D^2/1024$. Thus the rank-$8$ order-64 example gives arbitrarily large instances at rank exactly $\log_2 D+2$ outside every [fixed linear-area promise](trade_rank.md).

**Boundary.** For the dot pairing at order eight set
$$
 F=(0,1,0,1,0,2,4,6),\qquad G=(0,6,2,4,0,6,7,1).
$$
The changed Walsh is Walsh with axis permutations $(0,1,2,3,4,6,7,5)$ and $(0,1,2,3,4,5,7,6)$. Neither factor has a period. At frequency 5 the unnormalized coefficients for parity against 3 and 4 on $G$ are $2,-2$. Yet $F$-differences along 5 are $\{1,2,5,6\}$ and span three bits. Hence no nonzero linear component of $F$ has that period. This is an actual failure of the two-frequency inference beyond rank two. The lift again gives an example with the claimed pivot lines, now at order 32 and rank 8. It leaves other proofs at this rank open.

Run `python3 -B rank2_boundary_check.py` for the lifted, last-pivot, triple-product and rank-three tests. Small greedy hitting sets are used for the projection check. Neither replay runs the general rank-disperser construction or benchmarks an end-to-end selector.

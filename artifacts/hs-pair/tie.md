# What a row-sum comparison can miss before any signs are copied

Here is a barrier for one way to use the row-sum hypothesis on the dense pair of [the aligned comparison](profile.md). We allow arbitrary simultaneous lifts that are affine in the unknown tables, even using a different, *fully known* Hadamard of the algorithm's choice in each block. We ask for just one joint bit about the next step of conditional expectations. No determination of individual products or comparison values is part of the task.

Take dyadic $n$, $B$ blocks and public arbitrary order-$n$ sign Hadamards $P_b$. The $Q_b$ are independent unknown order-$n$ sign Hadamards. In each block use
$$
    A_b=\begin{pmatrix}P_b&Q_b\\P_b&-Q_b\end{pmatrix},\qquad
    D=\operatorname{diag}(d,d)
$$
for a prescribed balanced sign word $d$ of length $n$. This is the aligned dense pair with $t=2n$. For a word $z$ define the local cost by summing squared coordinates of $A_b z/t$ and $A_bD z/t$, with weights two on top rows and one below. This is the ordinary weighted load increment for two flat inputs. With independent fair signs its mean is three.

**Tie the two sites of each pair** by choosing $\epsilon\in\{\pm1\}$ and setting $z_b=(u_b,\epsilon u_b)$, leaving all entries of the $u_b$ independent fair signs. There is no requirement to copy a row. The mean cost averaged over all blocks is now
$$
       3+\epsilon\, \Gamma,\qquad
       \Gamma=\frac1{Bn^2}\sum_b \langle P_b,Q_b\rangle_F .             \tag{1}
$$
Indeed each response has squared norm one and its top half has expected squared norm $\|P_b+\epsilon Q_b\|_F^2/(4n^2)$, since $du_b$ is uniform as well. Ask only for one common $\epsilon$ leaving this mean at most $3+1/(2048n)$. Choosing the better sign exactly suffices.

## A restriction on products and their use

For the lower bound take dyadic $n\ge 2^{20}$. Make one fixed list of products in either orientation through sign Hadamards $M$ of arbitrary orders $D_*$, with arbitrary fixed real vectors. Each $M$ must be affine in the entries of **all** the $Q_b$ together and valid on the whole independent family. There is no restriction on dependence on the public $P_b$, on offsets, on arrangement of privately copied entries, or on mixing among blocks. Include any fixed list of scalar probes of individual entries of the $Q_b$ too. Return a threshold of a polynomial of degree at most two in *all* the answers, with a fixed tie rule. Charge $D_*$ for each product and one per scalar probe. These charges apply even if a product's entries are available to the comparison at no other cost. This includes expanded Hadamard row sums, signed or modulated queries, arbitrary squared norms of linear combinations and differences of such norms.

**Claim.** The charge is $\Omega(Bn^{3/2})$. The conclusion holds even if correctness is required only at $Q_b$ obtained by independently signing the rows and columns of $P_b$. The required validity of each lift is still over arbitrary independent input Hadamards. A direct-product implementation with polylogarithmically many length-$n$ responses per block and a single quadratic comparison therefore cannot implement this conditional choice in general. The bound concerns this way of measuring and using the data. It does not count scalar probes inside a decision tree for an actual row sum.

## What linear functionals can be read out

Use the [affine product Gram lemma](../hs-transcripts/affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns). For clarity the needed consequence is proved here. After transposing if necessary, write each product as
$$
                  c+\sum_b V_b\operatorname{vec}(Q_b),
$$
in row-major order. Its squared norm is constant. The ranges of the $V_b$ are orthogonal, so $\sum_b r_b\le D_*$ for $r_b=\operatorname{rank} V_b$. For one block the Gram has form
$$
                 G=V_b^\top V_b=S\otimes I+I\otimes T+E,              \tag{2}
$$
for symmetric zero-diagonal $S,T$ and diagonal $E$.

To verify these statements, independently sign the rows and columns of each $Q_b$ and compare nonconstant sign characters in the squared norm. Distinct-block pairs give the range orthogonality. A same-block pair with two distinct row and two distinct column labels can contribute only with the other diagonal of that rectangle. Permuting columns realizes both relative signs of the two terms by row balance ($n\ge4$), so each coefficient vanishes. For two distinct row labels with the column label shared, the inner products indexed by this shared column are orthogonal to every balanced sign vector by column permutations. They must be constant across the columns. The transpose calculation gives the other factor of (2).

Let $k$ be the maximum rank of an off-diagonal minor $S[I,J]$ with $I,J$ disjoint. Then $kn\le r_b$ by (2), restricting the first tensor factor to those sets. Choose an invertible such minor of size $k$ and form
$$
             S[:,J]S[I,J]^{-1}S[I,:] .
$$
Use zero for $k=0$. This agrees with $S$ off the diagonal outside rows $J$ and columns $I$, by adjoining one row and column and using maximality. Restoring those rows and columns increases rank by at most $2k$. We have found a completion $S'$ matching $S$ off the diagonal with rank at most $3r_b/n$. Obtain $T'$ similarly. Thus $G-S'\otimes I-I\otimes T'$ is diagonal of rank at most $7r_b$.

Any linear functional of the answers has coefficient vector on $Q_b$ in $\operatorname{range}(V_b^\top)=\operatorname{range}(G)$ for this product. By (2) and its completion, unvectorizing gives a matrix of rank at most $6r_b/n$ plus a matrix with at most $7r_b$ nonzeros. Add over the list and count each direct probe as one sparse term. Consequently there are numbers $R_b\ge0$ summing to at most the charge, such that every linear readout has coefficient matrices of the form
$$
                  L_b=U_b+F_b,\qquad
         \operatorname{rank} U_b\le6R_b/n,\qquad
         |\operatorname{supp} F_b|\le 7R_b .                          \tag{3}
$$

## The single bit forces approximation of the public tables

Choose the sign of the threshold polynomial so that a positive value predicts $\Gamma>0$. If $\Gamma>1/(2048n)$, the opposite bit is required on negating **all** the $Q_b$. Subtract the polynomial evaluated on that negated tuple from the original one and divide by two. The result is strictly positive by the fixed tie rule. Constants and quadratic terms in the unknowns vanish. Thus a linear readout $\sum_b\langle L_b,Q_b\rangle_F$ satisfying (3) must be strictly positive on every such tuple.

Put $h=n/1024$ for large dyadic $n$. In each block try
$$
        Q_b=\operatorname{diag}(a)P_b\operatorname{diag}(b'),\qquad
        (\textstyle\sum a,\sum b')=(2,h)\text{ or }(h,2).
$$
Every test has overlap $2h$. Call a block good if its linear form is positive on every test. If at most $B/4$ blocks were good, use one failed test in each other block and the negative of a test in each good block. Then $\Gamma\ge h/n^2>1/(2048n)$ but the readout is nonpositive. Hence more than $B/4$ blocks are good.

Suppress the block index in a good block and let $W=P\odot L$ be the entrywise product. We show that $W$ is nearly a constant matrix in Frobenius norm. The following elementary inequality is useful. If $a^\top c>0$ for all sign vectors of sum two, then $m=\operatorname{avg}c>0$ by averaging and
$$
                         \|c-m\mathbf 1\|_1\le8m .                  \tag{4}
$$
To see this take balanced signs $u$ positive on the largest half of $c$. For each $u_j=1$, use $a=-u+2e_j$. Then $u^\top c<2c_j$, so $u^\top c<2m+2u^\top c/n$ by averaging over that half. The sum of absolute deviations about any median equals $u^\top c$. Passing to the mean costs at most a factor two by the triangle inequality, proving (4) for $n\ge4$.

Let $J=\mathbf1\mathbf1^\top$, $E_0=J/n$, $w^\top=\mathbf1^\top W/n$, $\mu=\operatorname{avg} w$. Averaging over $a$ of sum $h$ and applying (4) to $w$ gives $\mu>0$ and $\|w-\mu\mathbf1\|_1\le8\mu$. For every $b'$ of sum $h$, apply (4) to $c=W b'$ with mean $w^\top b'\le (h+8)\mu$. Hence
$$
            \|(I-E_0)Wb'\|_2\le8(h+8)\mu .
$$
The second moment of a uniform such $b'$ has eigenvalue $h^2/n$ along $\mathbf1$ and $(n^2-h^2)/(n(n-1))$ on its orthogonal complement, both at least $3/4$ eventually. Squaring and averaging bounds $\|(I-E_0)W\|_F\le10(h+8)\mu$. The same bound holds on transposing by the swapped tests. Since $E_0WE_0=\mu J$,
$$
           \|L/\mu-P\|_F=\|W-\mu J\|_F/\mu\le20(h+8)\le n/16         \tag{5}
$$
eventually.

## An elementary rigidity estimate

Suppose $P$ is sign Hadamard and $\|P-U-F\|_F\le n/16$, with $\operatorname{rank} U=k$, $|\operatorname{supp}F|=s$. For $\ell=2(k+1)\le n$ necessarily $s> n^2/(16\ell)$. Otherwise a uniform $\ell$-subset of rows has expected sparse count at most $n/16$ and expected squared error at most $\ell n/256$. By Markov some such subset has sparse count at most $n/4$ and squared error at most $\ell n/16$. Remove columns containing sparse entries there. On the surviving rectangle the squared Frobenius norm of $P$ is at least $3\ell n/4$, and squared operator norm at most $n$. Orthogonally projecting onto the column space of the restricted $U$ captures at most $kn$ squared energy. The remaining squared error is at least $3\ell n/4-kn\ge \ell n/4$, a contradiction.

Apply this to (3) rescaled by $\mu$ and (5). If $\ell>n$ the charge in this block is already $\Omega(n^2)$. Otherwise
$$
                  7R_b(6R_b/n+1)> n^2/32 .
$$
Thus $R_b=\Omega(n^{3/2})$ on each good block. Their count gives the claim.

## The same bit for prescribed pieces of copied rows

Use the order-$4n$ layout with rows $(a,i,y)$ and columns $(j,b',x)$ for binary $a,i,j,b'$. Set
$$
      A[(a,i,y),(j,b',x)]=(-1)^{aj+ib'}P_{j,i}[y,x],\qquad
      D(j,b',x)=(-1)^{b'},
$$
where $P_{0,0}=P_{0,1}=W_n$, $P_{1,0}=P$ and $P_{1,1}=Q$. In the [squared profile score](balanced.md) $q_Y+p^\top T e_Y$ take $q=\mathbf1$, $p_{a,i,y}=1+1_{a=i}$. Compare the two prescribed pieces $(a,1,y)$ for $a=0,1$, averaging in $y$ then in blocks. Indeed $C=ADA^\top/(4n)$ from slice $i=1$ to $i=0$ has blocks $(I+(-1)^{a+a'}P Q^\top/n)/2$, with zero transfer to $i=1$. The extra weight is at $a'=0$. The two means are $5/2\pm\Gamma/2$. Returning either piece within $1/(4096n)$ above the grand mean again implies the comparison proved hard above.

## A boundary

At $n=4$, take $P=Q=W_4$ in (1). The means are four and two. Negating the first two rows of $Q$ gives a tie. For arbitrary signs on rows and columns of a public $P$, the full table is learned by reading one row and one column. On that orbit,
$$
   \sum_{ij}W_{ij}=W_{00}\Big(\sum_i W_{i0}\Big)\Big(\sum_j W_{0j}\Big),
     \qquad W=P\odot Q .
$$
Thus a *cubic* readout of $O(Bn)$ probes solves the bit on that orbit. Run `python3 -B artifacts/hs-pair/tie.py` to check the two encodings (without invoking the large-order Gram lemma) on all row and column sign choices of Walsh at orders two and four, and (4) on short integer vectors. The comparison lower bound allows arbitrary $Q$ but its proof uses just this orbit for correctness. It does not extend to arbitrary postprocessing by the same proof.

This is an obstruction to a specific product strategy, including exact bisection of these conditional means. The $O(1/n)$ margin is much smaller than an inverse logarithm, the latter being enough in some load arguments. The two-flat HS task does not require any of these comparisons. Adaptive lifts, arbitrary postprocessing of transcripts, or choosing signs in other ways are not ruled out.

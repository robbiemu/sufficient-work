# Dense disagreement, a low-rank squared profile and a converse

Let $t$ be dyadic, $B$ the next power of two at least $t\log_2^6(2t)$, $d=Bt$, and take the aligned unknown raw Hadamard model of [the paired comparison](profile.md). Fix two flat inputs with precisely half the signs different **in every block**. The physical placement may be prescribed. Absorb the first input's signs, writing $D_b$ for the diagonal matrix of relative signs in block $b$. Use the observed outer-zero rows as $A_b$. The arbitrary overall row signs have no effect below. Define
$$
 C_b=A_bD_bA_b^\top/t,\qquad T_b[y,Y]=C_b[y,Y]^2 .
$$
Here $C_b$ is a symmetric orthogonal matrix and $T_b$ is symmetric and doubly stochastic. The diagonal is zero. No profile is supplied.

Fix an integer $k\ge2$ bounded by a known $\log_2^K(2t)$ for constant $K\ge1$. Put
$$
 \eta=\frac1{16\lceil\log_2(8d)\rceil},\qquad
 N=\lceil 8(k+1)\log_2(2t)\rceil,\qquad
 \rho=\frac{\eta}{16t\sqrt N}.
$$
Consider all these tables for which each $T_b$ differs **entrywise** by at most $\rho$ from some real matrix of rank at most $k$. The low-rank matrices and their factors need never be found. The selection proof also works when the approximation is to $T_b-F_b$ for a known matrix $F_b$ having cheap row access, cheap forward and transpose products, and $|T_b-F_b|\le1$ entrywise. In the equivalence below take $F_b=0$.

**Claim.** In deterministic scalar probes across dyadic orders, sharp HS on this promise is equivalent in near-linear feasibility to all exact row sums on arbitrary raw sign Hadamards. The reverse obstruction works even with a **public** approximating matrix of rank two. On this narrower promise alone we also get $\Omega(d\log^2 d/\log\log d)$ probes unconditionally along $t=2n^2$, $n$ dyadic. Every row of $C_b$ in the obstruction is supported on $t/2$ positions and has magnitude $(1+o(1))\sqrt{2/t}$ on each. In the constructive direction a near-linear charged row-sum implementation gives a near-linear charged selector in the project's exact-real arithmetic.

## Choose one column without obtaining the whole profile

Suppress the block index. An entire row or column of $T$ costs one signed product by $A$ after reading one physical row. Its unsquared counterpart is then available too. Given positive known $p,q\in\mathbb R^t$, find a $Y$ with
$$
 q_Y+p^\top T e_Y\le (1+\eta)\frac{\sum_y(q_y+p_y)}t .              \tag{1}
$$
In the exact rank-$k$ case the following needs at most $k$ failed candidates. Near rank $k$ it needs fewer than $N$.

Maintain the full columns of all failed candidates $Y_1,\ldots,Y_l$. Normalize $p$ to a probability vector $w$. Compute a probability vector $w'$ supported on at most $l+1$ positions with
$$
    (w-w')^\top T e_{Y_i}=0\quad(1\le i\le l).
$$
This is constructive. View each row restricted to those $l$ columns as a point in $\mathbb R^l$. Process its mass under $w$ one row at a time. Whenever more than $l+1$ representatives remain, find an affine dependence by elimination and move the masses along it until one vanishes, keeping every mass nonnegative. This preserves the total mass and all $l$ weighted sums and costs $O(t(l+2)^3)$ arithmetic.

Fetch the rows of $T$ at the support of $w'$. Minimize $q_Y+(\sum p)(w')^\top T e_Y$ over all $Y$. This minimum does not exceed the average $(\sum(q+p))/t$. Acquire the true column $T e_Y$ and test (1). A failure implies
$$
           (w-w')^\top T e_Y>\eta/t .
$$
Thus this column is outside the span of all failed predecessors. This proves the exact-rank bound.

For the approximate case suppose $N$ candidates fail. Form the $N$ by $N$ matrix with entries $(w-w'_a)^\top T e_{Y_b}$ in row $a$, column $b$. It is upper triangular with diagonal larger than $\eta/t$ and all entries bounded by one in modulus. It is a sum of a rank-$k$-or-less matrix and errors bounded entrywise by $2\rho$, since the differences of probabilities have $\ell_1$ norm at most two. In the determinant expansion by columns, terms with more than $k$ columns from the rank part vanish. The rank-part columns have norm at most $2\sqrt N$ and errors have norm at most $\eta/(8t)$. Therefore
$$
  (\eta/t)^N<|\det|\le 2^N(2\sqrt N)^k(\eta/(8t))^{N-k}.
$$
The upper bound divided by the left side is $4^{-N}(16t\sqrt N/\eta)^k<1$ for large $t$, using $N<t$ and $1/\eta<t$. This contradiction proves termination. With a known $F$, match moments on $T-F$ and minimize the prediction using exact $p$ on $F$ and sparse weights on $T-F$. Here weighted differences of the residual can have magnitude two. Use $3\sqrt N$ in the rank-column estimate and replace 16 by 24 in the final determinant ratio. The strict inequality still holds. The average prediction is still correct if $(T-F)\mathbf1$ is constant, or by including $(T-F)\mathbf1$ as one extra matched moment.

One can cap the search and use a scan if necessary. Every selected column was checked, including the one actually used. A run of $N$ failures gives an explicit upper triangular certificate against the approximation promise.

## From columns to the final word

For each block copy row $Y$ as the inner word, with one as yet undetermined common sign. The two coefficient vectors in units of $t$ are $e_Y$ and $C_b e_Y$. Accumulate their squared absolute values in two load vectors initially zero. In (1) take $q_y,p_y$ to be $\exp(\eta\cdot\text{current load})$ in the first and second vector respectively. Each load increment $u$ lies in $[0,1]$, so $e^{\eta u}\le1+\eta(1+\eta)u$. By (1), each block multiplies the sum of all weights by at most $\exp(\eta(1+\eta)^2/t)$. Thus each final load is at most
$$
    (1+\eta)^2 B/t+\ln(2t)/\eta\le (1+4\eta) B/t
$$
eventually, since $B/t\ge\ln(2t)/\eta^2$. The squared norm of any vector of actual normalized coefficients over blocks is at most $1+4\eta$. Apply the [shared Walsh selector](../../drafts/deterministic-walsh-sign-selection.tex) to the $2t$ vectors of length $B$. Its peak is at most
$$
   \sqrt{(1+4\eta)\,2\ln(4d)}\le\sqrt{2\ln(8d)} .
$$
The total number of signed products per block is $O(N^2)$ and the remaining work per block is $O(t(N+2)^4)$ plus the ordinary Walsh selector and setup. Row sums on column-signed tables supply these products. The initial hidden-column recovery by four-entry ratios is allowed when the rows are aligned.

## Hard instances with a dense squared profile

Let $n$ run over large dyadic orders, $t=2n^2$, $q$ the next power of two at least $\log_2^{K+4}(2n)$ and $r=n/(2q)$. In particular $q$ is a polylogarithm and $q^{-1}=o(\eta/\sqrt N)$. Work in a block $b$ with rows $(i,a,c)$ and columns $(h,x,j)$, where $i,h\in\mathbb F_2$ and $a,c,x,j$ have $n$ values each. Take
$$
 A_b[(i,a,c),(h,x,j)]=(-1)^{ih} W_n[a,x] Q_{b,a}[c,j].
$$
The $Q_{b,a}$ can be arbitrary independent sign Hadamards of order $n$. Orthogonality follows by summing over $h$, then $x$, then $j$.

Use the public pattern
$$
      D^0(h,x,j)=(-1)^h W_n[x,j].
$$
Write $C_b^0=A_b\operatorname{diag}(D^0)A_b^\top/t$. At a pair of rows, summing $h,x$ gives
$$
 C_b^0[(i,a,c),(i',a',c')]=
       \frac{1_{i\ne i'}}n Q_{b,a}[c,a\oplus a']Q_{b,a'}[c',a\oplus a'] .
$$
Thus the squared profile is the **same rank-two matrix** for every choice of all private data, uniform on the opposite $i$-half. Put $D=D^0$ except for reversing all $2r$ entries with $x=0$ and $j<r$. Both patterns have exactly half negatives. The two $h$-slices remain opposite, so $C_b$ still vanishes on the same-$i$ blocks. Every entry changes by at most $4r/t=1/(nq)$, and every squared entry changes by at most $2/(n^2q)+1/(n^2q^2)=o(\rho)$. This proves the stated promise.

For each $(b,a)$ use $q$ independent unknown order-$r$ tables $F_{b,a,w}$ indexed by $w\in[q]$. Split $c=(w,\ell)$ and $j=(v,j')$ with $w,v$ of order $q$, $\ell,j'$ of order $2r$ and $j=2rv+j'$. Construct
$$
 Q_{b,a}[(w,\ell),(v,j')]=W_q[w,v] G_{b,a,w}[\ell,j'],\qquad
 G_{b,a,w}=\begin{pmatrix}
        P_{b,a,w} F_{b,a,w}&W_r\\
        P_{b,a,w} F_{b,a,w}&-W_r
      \end{pmatrix}
$$
up to arbitrary public column permutations within each $G_{b,a,w}$. Here $P_{b,a,w}$ is a public row permutation. Orthogonality for different $w$ follows by summing over $v$. Both permutations may depend on $b,a,w$. Every physical cell reads at most one unknown private sign, even with these permutations. The profile estimate above is uniform in the permutations.

The decisive point is **parity**. In the $h=0$ slice, the number of $x$ with $D(0,x,j)=-1$ is odd exactly for $j<r$. Without the edits these counts are $0$ at $j=0$ and $n/2$ elsewhere. Let $T_* =\sqrt{2d\ln(8d)}$. Half the difference of the two signed outputs restricts to $D=-1$. Averaging the rows $i=0,1$ isolates the $h=0$ slice while retaining the bound $T_*$ in raw units. At outer address zero, fixed $a,w$, and one of the top $r$ positions $\ell$, a private coordinate placed at $j'$ has coefficient
$$
    u_{b,a,w}(j')=\sum_{v,x:D(0,x,2rv+j')=-1} W_n[a,x] W_q[w,v] z_{b,0,x,2rv+j'}
$$
where $z$ is the returned full sign word. Its magnitude is at most $nq$, but its parity is odd exactly when $j'<r$, because the edited positions have $v=0,j'<r$.

Start from any common target $f\in[-M,M]^r\cap\mathbb Z^r$. At each call place the currently odd private coordinates of each table at positions $j'<r$, and the even ones elsewhere. Fill with public columns. The odd sets need not agree between tables. Write $u$ for the vector of the displayed coefficients restored to the private order. Update each current integer target by $(f_{b,a,w}-u)/2$ independently. For $s=\lceil\log_2(2rM+1)\rceil$ calls, the original target product modulo $2^s$ is the sum of the digit products with powers-of-two weights. The size of the later targets is immaterial. An original output in $[-rM,rM]$ is unique in its residue class.

On a transcript the independent private choices still factor. For each fixed $a,w,\ell$ at most $T_*$ tables can have a variable digit product, as ranges add and a nonconstant integer range of fixed parity has width at least two. Hold the permutations $P_{b,a,w}$ fixed during one pass of $s$ calls. At most $s T_*$ original products can remain variable at each position. Before each pass align unresolved rows into the same prefix separately for each table. Discard tables still having more than half the previous unresolved count bound after the pass, losing at most $2s T_*$ per $a,w$ each time. Reset the current targets to $f$ before each new pass. With $J=1+\log_2 r$, the standard remaining-depth adversary therefore gives
$$
          nq(B-2Js T_*)P(r,r,M)\le Js Q(d),
$$
where $Q(d)$ is the promised pair depth. For $M$ polynomial in $r$, $Js T_*=o(B)$. Also $Bnqr=d/4$. The sequence $r=n/(2q)$ tends to infinity through powers of two and never increases by more than a factor two, so it hits every sufficiently large dyadic order. Hence near-linear probes for this dense balanced promise imply near-linear arbitrary bounded integer products, including row sums. [Exact replays](balanced.py) cover the dense construction and adaptive digits, sparse truncation and the separate search on synthetic stochastic matrices. For a hypothetical order-$r$ lower exponent $1+\gamma$ the transferred exponent in $d$ is $1+\gamma/4$ up to logarithms. The extraction allows exhaustive computation to find unresolved outputs.

## An unconditional probe lower bound on the same promise

Use the very same $n,q,r,D$ but change the private architecture. Let $R=4^m$ be the largest power of four with $R^2\le n/q$, and take $p=R$, $L=n/(pR)$. Both $R$ and $p$ are polynomial in $n$, and $q\le L<16q$. Index $c=(w,e,u)$ of respective orders $L,p,R$ and write $j$ as a public permutation of $(v,g,j')$ of the same respective orders. Use
$$
 Q_{b,a}[(w,e,u),(v,g,j')]=W_L[w,v] W_p[e,g] F_{b,a,w,g}[u,j']
$$
with $N_*=BnLp$ independent order-$R$ tables. Orthogonality follows by summing over $v$ for distinct $w$, then $j'$ for distinct $u$, then $g$ for distinct $e$. The sum of private orders $N_*R=d/2$ is proportional to the entire problem size.

Fix the half $S\subset[R]$ in the [prescribed-parity probability bound](../hs-safe/repeat.md#a-probability-bound-for-prescribed-parities). Make the odd physical positions $j<r$ occur at $v=0,j'\in S$ in every group $g$. This uses $pR/2\le r$ positions. If $r>pR/2$, place the remaining $r-pR/2$ odd positions in pairs on the same $(g,j')$ at $v=1,2$, then $3,4$ and so forth. The remainder is even and smaller than $8pR$, so these pairs fit for large $L$. Put all remaining positions outside the edited set. Consequently every private table receives an integer word odd on $S$ and even outside it, regardless of the returned mask, by the same summation over $v,x$ as above. These words need not be signed indicators.

Now use a single signing call. At fixed $a,w,u$, outer address zero and $e=0$, the $Bp$ independent digit contributions across $b,g$ have total range at most $2T_*$. Hence at most $T_*$ products can vary at this position, or $RT_*$ anywhere for this $a,w$. Since $p=R$ and $T_*=o(B)$, **at least half** the private tables have their entire product fixed on the transcript.

Draw the independent hard tables from the cited probability bound. Suppose the signing tree costs less than $cN_*R m^2/(2\log_2 m)$, for its constant $c>0$. Fix half the private indices and one physical mask in advance. The mask fixes their incoming words. Simulate the tree on those tables, drawing the others as independent auxiliary coins, and return any consistent products for the fixed words. Whenever the mask is returned and these products are all fixed, this procedure is correct. The probability of that event is at most $2^{-b N_*R m/2}$ for the cited $b>0$. The union over at most $2^{N_*+d}$ choices still has probability less than one eventually since $N_*R=d/2$ and $m\to\infty$. This contradicts the preceding guarantee at every leaf. Thus the worst-case probe depth is $\Omega(d\log^2d/\log\log d)$, because $m=\Omega(\log d)$. The proof needs the fixed-input probability statement with arbitrary fixed integer words of the lemma’s particular half-support parity pattern.

To cover the intervening dyadic orders $t=4n^2$ as well, permit rank four. Tensor the construction by an additional raw $W_2$ and repeat the same pattern on both input slices. The squared profile becomes $I_2\otimes T_b$, doubling the approximating rank with the same entrywise error. That error is still $o(\rho)$ at the new parameters. Averaging the two new output slices isolates one input slice at the same raw bound, losing a factor two in the number of independent private coordinates. The row support on this subsequence is $t/4$.

## A small calculation and a boundary

Take $n=4$, $r=1$. The negative count in the first $h$-slice starts as $(0,2,2,2)$ and becomes $(1,2,2,2)$ after the edit, independently of all returned signs. The resulting signed digit can thus be odd on the designated coordinate even though the original squared profile was perfectly uniform on opposite halves. This checks the parity mechanism only, using proxy parameters $q=2,r=1$. The asymptotic tolerance need not hold at $n=4$.

If the relative pattern is a nonconstant character of a Walsh inner table, $C$ is a permutation matrix with no fixed points, so $T$ has full rank. Even every rank-$k$ approximation in the stated entrywise tolerance is impossible for $k<t$ at large $t$, since operator error is at most $t\rho<1$. This example is easy by a different calculation using $C$ itself. Arbitrary balanced inputs remain open without a structural promise.

## A complementary case with unknown sparse action and dense errors

The preceding determinant test cannot handle a permutation as a low rank matrix. Here is a complementary converse where every $T_b$ can have large rank. With the same $t,B,d,\eta$ assume that in every block the relative pattern $D$ differs on at most $s$ entries from a diagonal sign matrix $D^0$ such that
$$
 C^0=A D^0 A^\top/t
$$
has at most $k$ nonzeros per row, $k$ polylogarithmic. The locations and values of $D^0$ and the support of $C^0$ may all be unknown. Write $\epsilon=2s/t$. It suffices that $3k\epsilon<1$ and $2\epsilon\sqrt k+t\epsilon^2\le\eta$, allowing $s=\Theta(\sqrt{t/\log d})$ with small constant. These are per-block bounds.

The observed $C=ADA^\top/t$ has $\|C-C^0\|_{\max}\le\epsilon$. Acquire $C e_0$ and truncate by keeping entries strictly larger than $2\epsilon$ in modulus. Every surviving entry belongs to $\operatorname{supp}(C^0e_0)$, and the resulting $v$ is within $3k\epsilon<1$ of $C^0e_0$ in $\ell_1$. Read row zero and the at most $k$ rows indexed by $\operatorname{supp}v$. Since
$$
          A^\top C^0 e_0=D^0 A^\top e_0 ,
$$
the signs of $A^\top v$ recover the entire $D^0$ by multiplication with row zero. This does not assume which positions differ.

Acquire the sparse $C^0$ by the [residue-class procedure](../hs-cube/actions.md). For each of the first $1+\binom k2\log_2 t$ primes, query each residue indicator and its intersection with each individual index bit, through $C^0$. Every query uses two integer products by the actual table in opposite orientations, with a middle multiplication by $D^0$. The intermediate entries have magnitude at most $t$. Row sums implement such products by column signs and ordinary binary splitting. For each row there exists a prime separating its nonzero entries, since each pair collides modulo at most $\log_2 t$ primes. Choose the prime with the largest number of nonzero buckets, which forces separation. The bit tests recover the positions, and the bucket values give the entries. The number and sizes of the primes are polylogarithmic. Alternatively for $k=1$ a single query $C^0(1,2,\ldots,t)^\top$ decodes the signed permutation, allowing the intermediate magnitude $t(t+1)/2$.

In (1) minimize $q_Y+p^\top V e_Y$ with $V_{yY}=(|C^0_{yY}|+\epsilon)^2$. Only the additive constant $\epsilon^2$ is dense. Each row sum is at most $1+2\epsilon\sqrt k+t\epsilon^2\le1+\eta$. Thus the minimum passes (1) by averaging and domination. Obtain the true $C e_Y$ by one final product. This costs near-linear work per block whenever exact row sums do. If $s=0$ and $k=1$, the first acquisition and sparse decoding still require access. The final true product can use the decoded column instead.

For a matching obstruction even at $k=1$, let $t=2t'$ and $A_b=W_2\otimes A'_b$ with the arbitrary $A'_b$ of the [small minority comparison](profile.md). Set $D_b=(D'_b,-D'_b)$ on the two slices so there are exactly $t/2$ reversals in each block, with $D'_b$ negative on $s'=\lfloor (t')^{1/3}\rfloor$ positions. A relative baseline $(1,-1)\otimes\mathbf1$ exchanges the two inner row slices, and there are $2s'$ changed sites. Averaging the two output slices isolates the first column slice at the same raw bound $T_*$. Thus the lower proof of [the sparse comparison](profile.md) applies there verbatim with that $T_*$, preserving the near-linear equivalence and unconditional $\Omega(d\log^2d/\log\log d)$ lower bound up to absolute factors. One can prescribe the positions by a fixed permutation of physical columns in each block.

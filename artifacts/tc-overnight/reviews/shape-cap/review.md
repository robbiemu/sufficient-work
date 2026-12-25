# Independent check of the entry cap and budget frontier

**Verdict.** I support (2) and the claimed uniform order in [the shape theorem](../../shared/theory/shape-rate.md), on the revision pinned in [inputs.sha256](inputs.sha256). For a fixed displayed source at its original rate, put
$$
 G_A(B)=\frac{(2\delta-\sqrt{NB})^2}{N A^4},\qquad
 K=\max\left\{1,\frac{k\sqrt{2mn}}{\mu-2\delta}\right\}.
$$
For $A\ge16$ and $0\le B<4\delta^2/N$ the capped minimum lies between $G_A(B)/K^2$ and $32G_A(B)/5$. It is zero for $B\ge4\delta^2/N$ at these caps. These statements cover signed real books with fixed allocation during use, a full Cartesian charge and one shared matrix index. They hold across allocations for joint and separate senders, including randomized encoders. The constants need only be uniform in $A,B$ for this source.

## Checking the premises of the lower bound

The high first targets have initial entries 2 or 5 and vary with $i$ in the second or third entry. Their second entries rule out the line of $g$. High second targets identify $\lambda$ in entry $(1,1)$ and then identify $i$. At zero perturbation the low second target has rank $k-1$. The appended low first columns raise the duplicated stack to rank $k$. The identities $c^\top[S_0,g]=0$, $S_0w=0$, $\|c\|^2=2$ and $\|w\|^2=1$ give the new singular values $\sqrt2\delta$ and $2\delta$ for one low and the augmented pair respectively. All prior positive singular values exceed $10\delta$.

For two high types the required common right coefficients prescribe different $Rz$. With $n=k$, matching a high would give the low multiple $7/\lambda$ or $17/\lambda$, outside $\{1,2\}$. With $n>k$, an extra coordinate breaks the equality with column one on the low. Its right row space adds just the $t$ direction to the rows of $R$. The new freedom adjusts the low multiple of $g$ while holding $Rz$ fixed. The crossed high stack with low first target also fails since its forced first column lies off that line. When $m>k$, restricting the high spaces to the first three coordinates distinguishes the planes and excludes $g$. The nominal rank and separation tests are therefore valid. Even duplicating one high block and correcting a low costs at most $3\sqrt2\delta$ in norm under (1).

I checked the use of these tests in forcing the rows. Private pairs for the $2d+2$ types are disjoint, hence $r\le p$. With extra rows the high groups and lows force $r=p$. If also $n=k$, the three modes require $q\ge3$, so $hq=8$ and $h\ge2$ force $h=2,q=4$. With extra columns, low and high second words are disjoint, so $q=2$ by $rh\ge2p$. This forces $r\ge p-1$ and $h=2$ in the remaining $m=k$ case. In the square case $p\ge8$ gives $h<3$, and $p=4,h=3$ would require $rq=10$ with $r,q\ge3$. Thus the stated split exhausts first cells and private pairs.

A mixed row is excluded by the crossed stack. For $d=3$ its three high second words must intersect a set of at least two words used on highs with the low first word. For $d=1$ both high types use the one high second word. Every wholly high row pairs targets from the same group since $2d>d+1$ for $d=3$ and there is a single high second word for $d=1$.

## Loss, projection and randomization

Outside (1), $\sqrt{E'}+\sqrt L\ge2\delta$. Inside it, let $V$ collect the first words in low order. Either ordering preserves singular values on the high row. The high prediction has smaller singular value at least $\mu-2\delta$, so
$$
 u=V(-2,1)^\top,\qquad
 \|u\|\ge\sqrt5(\mu-2\delta)/(\sqrt{mk}A),\qquad
 \|U_0u\|\le\sqrt{5L}.
$$
Projecting out $u$ gives $\bar U=U_0(I-uu^\top/\|u\|^2)$ of rank below $k$. The operator norm of $U_0-\bar U$ is $\|U_0u\|/\|u\|$. Multiplication by each low second word costs at most another $\sqrt{kn}A$. Each projected low prediction misses its true product by at least $\sqrt2\delta$. The triangle inequality for the two residuals together gives $2\delta\le\sqrt{E'}+KA^2\sqrt L$. This also covers the possibility of distinct low second words.

At fixed books a randomized joint rule can sample a deterministic assignment table in advance. A shared coin and all private choices can likewise be sampled in advance for local tables. Finite input support makes the set of deterministic tables finite. Taking expectations and applying concavity separately gives $2\delta\le\sqrt{ND_2}+KA^2\sqrt{ND_1}$. This works even if a constituent table exceeds the second budget. The capped minima exist by compactness of the book boxes and assignment simplices over finitely many splits. Shared coins allow mixtures of local tables. Private randomization alone also gives a compact set by continuous image of the local probability simplices.

## Checking the constructions

The positive gauge removes at most $3/11$ from any shared entry and adds at least $4/(10k)$ to the negative low private entry of size $3\delta/5$. Its invertibility preserves the local labels. The approaching code gives total first loss $20\epsilon^2$. For the capped code the two first offsets are $-2\eta c/5,\eta c/5$. Cancelling the common shift in the second product leaves $\rho cw^\top$ on top of $S_0$, giving total second loss $4(\delta-\rho)^2$. Before the common rescaling the largest private magnitude is at most $28/5+A^2/8\le A^2/4$ and every shared magnitude is below 4. Thus the upper constant works even as $\rho$ tends to zero.

For $k=2,m=n=3,b=3$ the high first pair starts with rows $(2,5),(3,8)$ of determinant one. Suppose a deterministic rule gives $D_1=0,D_2<\delta^2$. The forced high row needs two independent words. Their low images $g,2g$ force the low matrix to have rank one, so the second loss is at least $\delta^2$ on average over the four draws, a contradiction. At $A=16,B=0$ the capped construction gives $D_1=\delta^2/10240$. At $B=\delta^2$ zeroing the second shared column and private row gives $D_1=0$. This is equality in the threshold test and explains the strict inequality in (1).

The three-first-word upgrade realizes both targets at $b+1$ bits. For $n=k$ one can independently implement the auxiliary joint code with
$$
 z_j=a_j(4,3,0,\ldots)^\top/25,\qquad
 W_j=\operatorname{diag}(25/4,25s_j/(3a_j),1,\ldots,1).
$$
Then $S_\delta z_j=a_jg$ and $W_jz_j=f_j$. I flagged the rounding distinction on the initial draft and rechecked the correction. For $p=8$ the auxiliary split $(9,2,5)$ costs 90 Cartesian slots, seven packed bits or eight separately rounded bits. The $(8,3,4)$ upgrade costs seven bits either way.

## Replay and reach

I reproduced the [author output](../../shared/theory/check_shape_rate.txt) byte for byte. [My check](check.py) uses only its dimensions, rates and rational perturbations as inputs and compares counts. It recomputes singular margins using the Gram matrix's elementary symmetric coefficients $e_j$. At rank $r$, $e_r/e_{r-1}=1/\sum_{i=1}^r \lambda_i^{-1}$ for its positive eigenvalues, a lower bound on the smallest positive eigenvalue. Exact arithmetic checks the ten supplied cases plus three extra shapes near the strict perturbation limit. Summing across fixtures, [the output](check.txt) covers 5,645 rank stacks, 312 capped configurations including a rational rotation, and 234 mixtures of two local rules with the same books. The finite tests complement the proof. No training or runtime performance was assessed.

This supplies evidence on factor reuse in the [GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The general criterion remains open. The [earlier rectangular example](../../shared/theory/rectangular-rate.md) uses different $t,w,R$ and high groups. Its coefficient cannot be read off for this family. What is the optimal leading constant here after optimizing the common basis?

OpenAI Codex performed this independent AI review in a fresh context using Python 3.11.15 and its standard library. The coordinating session identified the assignment as GPT-6.3 Astra at maximum effort. Base checkout `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. To reproduce from the project root in zsh, run

```sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/shape-cap
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$theory/check_shape_rate.py" | cmp - "$theory/check_shape_rate.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```

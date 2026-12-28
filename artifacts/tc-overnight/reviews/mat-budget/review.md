# Independent review of exact first output under a second-error budget

**Verdict.** I support the six integer-rate budget cases and the vector lift in [matrix-threshold.md](../../shared/theory/matrix-threshold.md) at SHA-256 `9b07e5f51ab2bae1ebc9f307b69c9b9aa622e98db410b5874be3655669941d80`. I found no missing allocation or attainable equality at the open endpoint. This is an independent Codex model review on base `40977a9`. The [inputs](inputs.sha256) pin the evidence and criteria.

The claims apply to the stated uniform finite laws, each constructed for its rate. One joint sender chooses a triple from fixed finite real books. The charge counts all $ahq$ triples. Decoder entries may have either sign and have no uniform magnitude bound. The budget $\mathcal B$ limits the mean squared Frobenius error on the second product. Negative budgets are infeasible. At every nonnegative budget the first infimum is zero. The question is whether an exact first output is feasible there.

## Checks common to the six cases

Write $A_i=B_iR_f$ and $Z_i=C_iT_f$ for the nominal product and tail before mode scaling. Here $s=d-r$, $c=k-s$ and $c\ge r\ge s\ge1$. The nominal second targets are all distinct. The first entry identifies the mode, the ordered nodes distinguish high groups in the second row, and the low row space differs from the high one. The normalized functional on $D_H$ gives the same group separation for first targets. For each $D_f$, normalize one row by a nonzero functional on its space. Add $r-1$ independent variations in that functional’s kernel to copies of this row, and repeat rows as needed. With a positive anchor, small variations preserve positivity.

The positivity change is consistent with the tail choices. First fix the tails, including the relative scales below. For small positive $Q$, the first block of $E[D_f;0]$ is $(I-PQ)D_f$ and the second is $QD_f$. The same argument applies to $R_f$. At $\eta=0$ the transformed shared matrix has positive blocks $B_i,B_iP$. Fix small $\eta>0$ and then let $\delta$ be small compared with $\eta$. Finitely many strict inequalities suffice. This preserves the products exactly. Positivity here depends on both prescribed spaces containing a strictly positive row. Arbitrary real spaces allow the untransformed real source.

Each $[D_f;J_f]$ has the row space of $V$, so an invertible left change exists even for $d<k$. The approaching split $(p,1,l+1)$ makes every second product exact and adds only $\epsilon C_iJ_f$ to the corresponding first product. Dropping the tail in both books gives exact first output and total second loss
$$
  N B_{\rm rank}=\delta^2 K,\qquad K=\sum_{i,\lambda}\lambda^2\|Z_i\|_F^2.
$$
For a converse, zero mean first error forces every positive-probability message on each atom to be exact there. Selecting the cheapest such second prediction separately on each atom preserves feasibility. This uses joint access. With total second loss at most $\delta^2 K$, each prediction lies within $2\delta\sqrt K$ of its nominal target. Hence $4\delta\sqrt K$ bounds perturbations of pairwise differences and horizontal or vertical stacks. All required nominal distances and positive singular values are fixed before taking $\delta$ small. This gives $ah\ge p$ and $aq\ge N$ and preserves the rank exclusions below, including when some book entries diverge.

If $h=1$, the first word has rank at least $d$. Each used shared matrix kills at least $d-r=s$ dimensions in the image of the first word, forcing every second prediction to have rank at most $c$. Orthogonality on both sides and a strict singular gap give the squared norm of the discarded tail as the least loss. Thus $B_{\rm rank}$ is sharp for this split.

## Exhausting other splits

- When $n=k$ and $p\ge4$, $N=3p-2$ and $2N>4p$ exclude $h\ge2$.
- When $n>k$, $N=p$ and capacity is $2p$. For $h\ge2$, $aq\ge p$ forces $h=2$ and $aq=p$. Since $ah\ge p$, either $q=1,a=p$ or $q=2,a=p/2$. If $2c>k$, any low and high nominal second matrices stacked vertically have rank above $k$. Their second words must differ. Then $q=2$ leaves one second word for all highs, requiring $a\ge p-1$. Only $p=2$ survives that count. In this case $m>k$ and the horizontal stack has rank above $k$, forbidding $a=1$.
- When $n=k,p=2$, four distinct second cells leave $h=2,aq=4$ as the only alternatives to $h=1$. If $2c>k$, the horizontal stack precludes using one shared word for a low and a high. Three high modes then exclude $a=1,2$. With $a=4,q=1$ a high private pair repeats. On a repeated pair $(V,W)$ the difference of the shared matrices kills the image of $V$ of dimension at least $r$. The second difference therefore has rank at most $k-r$. If $s<r$ the nominal difference has rank $c>k-r$, a contradiction.

These arguments give the first three rows of the budget table.

## The two projection costs

When $2c=k$, necessarily $c=s=r$. Any two distinct first targets together span $k$ column dimensions. A shared word producing both is injective. In particular, on a mixed low and high row the low first label has row space $A$. It cannot serve a high on any row because $B$ has the same dimension and differs from $A$.

For $n>k$ and $q=2,h=2$, all first cells are occupied. Each shared word is injective, so the low label would give a low target on every row. This leaves $a=1,p=2$. A single shared word then has column space exactly $\mathcal C$. Projecting every second target there attains its necessary cost $B_{\rm col}$ using $(1,2,l+1)$.

For $n>k$ and $q=1$, every second prediction has rows in a common space of dimension at most $k$. In the stacked second Gram matrix, $B_i^\top C_i=0$ removes the dominant-tail cross terms. Orthogonal columns of $C_i$ decouple the single exterior row of $T_f$ from the other rows. The resulting block on $\mathcal R$ is already positive definite at $\delta=0$ while the exterior block vanishes there. Projection onto $\mathcal R$ thus has optimal cost $B_{\rm row}$ for small $\delta$. Taking $W$ with rows a basis there and $L_f=R_f^\top(R_f R_f^\top)^{-1}D_f$ gives $T_f P_{\mathcal R}L_f=0$ and $R_f L_f=D_f$. Consequently $V_f=WL_f$ works with the projected second targets at $(p,2,1)$. Both projection costs, when available, are at most $B_{\rm rank}$. The specified exterior components make them positive.

For $n=k,p=2$, $(1,2,4)$ still attains $B_{\rm col}$. The $(2,2,2)$ split must mix one high with the low because three high modes need both shared indices. The high first word is then unique and a high private pair repeats. A pair also repeats at $(4,2,1)$. The difference of its predictions has rank at most $k-r=c$, so the two squared errors sum to at least
$\frac12(\lambda-\mu)^2\delta^2\|Z_1\|_F^2\ge2\delta^2\|Z_1\|_F^2$.
Start with the $C_i$ inside $\mathcal C$ perpendicular to $B_i$, then perturb one column in $\mathcal C^\perp$. The column loss coefficient tends to zero while the high tail stays full rank. The prescribed strict comparison is attainable and leaves the column split optimal.

**Small example.** In the [independent check](check.py), $m=n=5,k=4,p=2$. Use the same four Vandermonde vectors for columns and rows. Let $e$ be perpendicular to all four and $x_i,y_i$ an orthogonal pair in their span perpendicular to the two vectors of group $i$. Choose
$$
  Z_i=x_i e^\top + (y_i+\gamma e)x_i^\top.
$$
Projecting rows discards $x_i e^\top$ and projecting columns discards $\gamma e x_i^\top$. Thus $B_{\rm col}/B_{\rm row}=\gamma^2$. The [replay](check.txt) gives $4,1,1/4$. Either allocation can win and equality can occur.

## Why the last endpoint is open

Here $n=k,p=2,s=r,2r<k$. At total cost at most $35\delta^2\|Z_1\|_F^2$, the scaled low tail forces the low prediction to have rank $k$ by its smallest singular value. Choose this scale before $\delta$ so that the low tail still lies below the dominant block. The preceding count leaves $(4,2,1)$. The low shared word is injective and $W$ is invertible. All highs use the other first word. On the span of $r$ columns of $W^{-1}V_H$ mapping to independent columns of $F_1$, their second predictions agree as a map $L$ of rank $r$. Extend $L$ by zero on the orthogonal complement. This holds even if $V_H$ has rank above $r$.

Use $Q$ for projection onto that span and $P$ for projection onto the columns of $F_1$. With $Y=A_1+\delta Z_1$, the high loss restricted to that span equals
$$
 \operatorname{tr}\!\left(QY^\top(35I-27P)Y\right)+3\|L-3PYQ\|_F^2.
$$
The weights follow from $\sum\lambda=9$ and $\sum\lambda^2=35$. The row spaces of $R_H,T_H$ are complementary orthogonal spaces in $\mathbb R^k$. Since $P C_1=0$, the weighted form splits across them. On the first space its least eigenvalue is at least $8\sigma_c(A_1)^2$. On the second its largest is at most $35\delta^2\|Z_1\|_F^2$. The lowest $r$ eigenvalues therefore sum to $35\delta^2\|Z_1\|_F^2$. Strict separation forces equality in the trace bound only on the second space. There $PYQ=0$, making the remaining term strictly positive. Hence the total cutoff is impossible.

Conversely, with the stated $H,D,T_H^+$, the extra high term $\epsilon H T_H$ gives exact first outputs. It is orthogonal to $Z_1$ because the columns of $H$ span those of $F_1$. The excess total loss is exactly $3\epsilon^2\|H T_H\|_F^2$. Every strictly larger budget works. The $(m,n,k)=(4,3,3)$ fixture checks the weighted gap by exact positive definiteness on the complementary plane. Its low tail has squared norm $3{,}211{,}264$, exceeding $35\|Z_1\|_F^2=1{,}317{,}260$. Halving $\epsilon$ quarters the excess.

## Vector lift and scope

I used [the reviewed vector budget proof](../shape-core/review.md) for [shape-rate.md](../../shared/theory/shape-rate.md) at `af4434e1e932bff75d6432bd95db0f6af4315f88ad23066591b4c64cc713de0d`. The common projection vector avoids two proper annihilators. Right multiplication by it recovers each original vector and maps every competing first book to a vector book at no greater charge. The second loss is unchanged. The projected source inputs recover the vector law, and one may condition on the projected input triple if needed.

The lift has $r-1$ free coordinates since $r+1\le k$. The added columns are independent of the old first column by full rank of the source factors. They agree exactly throughout the approach, truncation and three-word upgrade. The high change of basis fixes them, and the first upgraded word is shared for label 1. A positive anchor times the positive transformed vector inputs has a strictly positive entrywise minimum on this finite set. Small basis perturbations preserve it. Thus the vector cutoff $4\delta^2/N$ is attained and sharp for the lift. My two fixtures use the all-ones projection in four dimensions and have $d=2,4$ with $k=3$. Here the nominal vector tests have common denominator 16, Frobenius norm at most 60 and rank at most four. The minor bound $16^{-4}60^{-3}$ and the same denominator for separations suffice for the chosen $\delta=10^{-18}$.

The attaining and approaching splits fit separately rounded fields at their indicated integer rates. The open case uses joint information to select the high shared word. This review covers the constructed integer-rate budget laws. Sharp first capacities, the general linear test, arbitrary positive optima and separate encoders lie outside this verdict. The result addresses factor reuse for a particular finite-book regime in [GF](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The broader converse remains open. The [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) sketch cost comparison and [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) gradient cutoff requirements also remain outside this result. A follow-up is whether the open cutoff persists under separate encoders.

## Reproduction

I ran the [supplied script](../../shared/theory/check_matrix_threshold.py) and matched its [transcript](../../shared/theory/check_matrix_threshold.txt) byte for byte. My [script](check.py) uses exact fractions, including Schur complements to check strict spectral gaps. It enumerates candidate splits for powers of two $p=2$ through $64$. For the exceptional four draws with $h=2$ it enumerates every second-cell permutation and, after excluding impossible mixed rows, every binary first-label assignment. The counts are necessary conditions on assignments. The proofs provide the general quantifiers. Both checks use standard-library Python 3.11.15. Run from the project root.

```sh
set -o pipefail
review=artifacts/tc-overnight/reviews/mat-budget
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
python3.11 -B "$theory/check_matrix_threshold.py" | diff -u "$theory/check_matrix_threshold.txt" -
```

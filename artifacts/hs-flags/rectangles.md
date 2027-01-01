# A sparse bank with errors in several unknown rectangles

A single large rectangle need not contain the changed entries. For example, a row and a column have total area $2n$ before taking their intersection out, but a rectangle covering both whole lines has area $n^2$. We extend the [test of the largest predicted outputs](hot.md) to a bounded number of rectangles, allowing different scales and unlabelled additional changes. The support exponent can become very small. All the work bounds use deterministic [charged operations](../kh-sprint-2026-12-19/h1/scan.md).

Fix integers $q,b\ge1$. There are constants $\alpha,\epsilon>0$ depending only on them with the following property. At dyadic order $n$, suppose that a sign predictor $B$ is obtained as a circuit in $\widetilde O(n)$ as in [scalar correction](orthogonal.md), and the actual $A$ is a supplied sign Hadamard. Assume that

* all but at most $\epsilon n$ wrong cells lie in the union of $q$ arbitrary rectangles, each of area at most $bn$,
* each input in a bank of size $m$ has support at most $(mn)^\alpha$ times a fixed logarithmic power.

Then [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) holds in $\widetilde O(mn)$ work. No rectangle, error location or bound on an individual degree need be supplied. Overlaps are harmless. There is no requirement that a partial change on a rectangle itself preserve orthogonality.

In particular this covers **bounded real rank** of $A-B$ with total distance at most a fixed multiple of $n$. Indeed a rank-$r$ ternary matrix $(A-B)/2$ has at most $3^r$ distinct rows by looking at a basis of its columns. For each nonzero row type take the product of its row set and its column support. If $B$ itself is Hadamard, the distance bound at fixed rank is automatic since $\|(A-B)/2\|_{\rm op}\le\sqrt n$. The result for arbitrary predictors uses the original rectangles even if patching some errors increases the rank.

## An inequality on a group of rows

Write $C$ for any genuine sign Hadamard obtained by patching a subset of the errors. Put
$$
 D=(C-A)/2,\qquad X=DC^\top/n=-AD^\top/n,\qquad e_i=\|D_{i,:}\|^2 .
$$
Use $K=qb+1$ and $\epsilon\le1$. Then $|X_{ij}|\le\min(e_i,e_j)/n$ and the absolute row sums of $X$ are at most $K$. Orthogonality of $I-2X=AC^\top/n$ gives
$$
      \|Xw\|^2=\langle w,Xw\rangle=\|D^\top w\|^2/n .             \tag{1}
$$

Suppose $w$ has peak at most one and is supported on a row set $H$. Assume $\|(Xw)_H\|_\infty\le\delta$. If the nonzero entries of $D$ on these rows are confined to $c$ columns except for $\epsilon n$ entries, then
$$
                      \|Xw\|_\infty
           \le \|D^\top w\|_1/n
           \le \sqrt{c |H|\delta/n}+\epsilon .                    \tag{2}
$$
Indeed apply Cauchy–Schwarz on the $c$ columns using (1), and sum the absolute contributions of the other entries. A small response **on the group** can control the response everywhere.

## Separating widths

Partition $H$ according to a widest rectangle containing the row, resolving ties consistently. A row contained in none goes to a discarded set. For an assigned group of nominal width $c$ all the errors on those rows inside the cover are confined to a common set of at most $qc$ columns. This is the union over all rectangles of width at most $c$. Move to the discarded set also any row with more than $qc$ errors outside the cover. Thus the discarded rows have total degree at most $2\epsilon n$. Each remaining group of width $c>0$ has at most $bn/c$ rows, each of degree at most $2qc$. We may assume nonempty rectangles.

For a union $G$ of at most $r$ remaining groups and $v$ of peak at most one supported there, we claim
$$
             \|(Xv)_G\|_\infty\le d\quad\Longrightarrow\quad
             \|Xv\|_\infty\le F_r(d,\epsilon),                     \tag{3}
$$
where $F_r\to0$ as $d,\epsilon\to0$ for each fixed $r\le q$. Use positive $d$, and take $F_r=K$ for $d>1$. For $r=1$ take $\sqrt{qb d}+\epsilon$ at $d\le1$, by (2). Empty groups are harmless.

For $r\ge2$ and $d\le1$ order the groups in $G$ by width. If the ratio of the last to the first is at most $d^{-1/2}$, use (2) on the whole list. There are at most $qb n/c_{\min}$ rows and at most $qc_{\max}$ columns inside the cover. This gives $q\sqrt b\,d^{1/4}+\epsilon$.

Otherwise split at a gap where the successive widths have ratio at least $d^{-1/(2(r-1))}$. Write $G_1,G_2$ for the narrower and wider groups, with $c_1$ the largest width in the former and $c_2$ the smallest in the latter. Split $v=v_1+v_2$ on these sets. Since $|X_{ij}|\le e_i/n$,
$$
        \|(Xv_2)_{G_1}\|_\infty
               \le 2qc_1 |G_2|/n\le 2q^2 b\,d^{1/(2(r-1))} .
$$

First apply (3) for $r-1$ to $v_1$, then subtract its contribution on $G_2$ and apply (3) there. Thus with
$$
  u=F_{r-1}(d+2q^2 b\,d^{1/(2(r-1))},\epsilon)
$$
a valid choice is
$$
       F_r(d,\epsilon)=\max\{q\sqrt b\,d^{1/4}+\epsilon,\
                          u+F_{r-1}(d+u,\epsilon)\}.
$$
This proves the limit by induction. The order of the two applications matters. A row with small degree feels few rows of large nominal width, while no such estimate in the reverse direction is needed.

## Using the hot outputs

Choose $\epsilon=\vartheta>0$ sufficiently small that
$$
  (1+2K)\vartheta+
    2\left(2\epsilon+F_q(K\vartheta+2\epsilon,\epsilon)\right)<1,
               \qquad \alpha=\vartheta^2 .                        \tag{4}
$$
The choices may be fixed dyadic constants. Use [the two exponential weights](hot.md#two-exponential-weights-for-one-bank) with $T=\vartheta\lambda$, $\lambda=\sqrt{2\ln(4mn)}$. Only the ratio $T/\lambda\le1$ enters that signing argument. For each normalized bank row choose $H$ to be the predicted outputs above $T$ in absolute value and compare actual and predicted cells there on the input support. Over all inputs the number of such row positions is at most $24mn(4mn)^{-\alpha}$. Thus the work including comparisons fits the stated bound. A hit starts a [paid retry](prediction.md#one-bank-on-one-supplied-table). Use $K$ as the budget throughout.

To see why a miss suffices, write $z=C\operatorname{diag}(s)u/\lambda$ and use subscripts on vectors to zero coordinates outside a set. Then $\|z\|_\infty\le1$ and the scaled actual output is $z-2Xz$. On $H$ the two agree. Hence $(Xz)_H=0$. Now $\|Xz_{H^c}\|_\infty\le K\vartheta$ and for the discarded set $E\subset H$ we have $\|Xz_E\|_\infty\le 2\epsilon$ by the degree sum. Apply (3) with $G=H\setminus E$, $v=z_G$ and $d=K\vartheta+2\epsilon$. Off $H$ the scaled actual peak is at most the left side of (4). This proves the claim.

Only the errors in the rows of $H$ had to admit the cover. One may instead assume total distance at most $Kn$ and the stated cover property on **each** set of up to $24mn(4mn)^{-\alpha}$ rows, with a different cover allowed for each such set. For example, at bounded $m$, errors on a whole row and a whole column together with any one extra error per row have distance at most $3n$. On each such set of rows the extra errors cost $o(n)$ for fixed $\alpha>0$. Take $q=2,b=1$ and handle the finitely many small orders directly. The predictor need not be orthogonal. The [skew example](skew.md) tests the limits of the much larger specific threshold $T=\lambda/3$.

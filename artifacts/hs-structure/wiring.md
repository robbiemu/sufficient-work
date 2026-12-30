# One list for every output half

Fix normalized sign Hadamards $U,V$ of order $n$ with constant first
columns. Keep the two input blocks and the two output blocks in the
displayed order. For a permutation matrix $P$ let
$$
 d=2n,\qquad H=2^{-1/2}\begin{pmatrix}U&PV\\ U&-PV\end{pmatrix}.
$$
Neither factor nor the permutation needs to be given. Fix any input
half $J$ independently of $P$. For each fixed $h\ge1$, at sufficiently
large $d$ a deterministic list succeeds for all but a $d^{-h}$ fraction
of $P$. On each such table the **same list works for every output
half $R$**, even if chosen after seeing the table. It can also be
trimmed to any input half $J'$ with $|J\setminus J'|\le\sqrt n$.

For the [two cubes](halves.md) with inverse-polylogarithmic
$0<\nu\le1$, the selected vector on $J'$ satisfies
$$
 \|v\|_\infty,\sqrt2\|Hv\|_\infty\le1,\qquad
 \|v\|^2=\Omega_h(d/\ln d),\qquad
 (Hv)^\top(I-2P_R)Hv\ge-2\nu\|v\|^2.
$$
The cost is $O(\nu^{-2})$ bounded products and $O(d\nu^{-2})$ other
work. The [slice result](halves.md) allows arbitrary tables but varies
one half at a time. Here the averaging is over internal wiring.

## Columns from the other block

Use the input block containing more of $J$, preferring the left on ties.
Write $S$ for its live indices, $\alpha=|S|/n\ge1/2$ and
$t=\lceil(128/\nu)^2\rceil$. For the first $t$ noninitial columns $i$
of the opposite block take the restriction to $S$ of
$$
                  H^\top\operatorname{diag}(I_n,-I_n)H e_i.
$$
Pad by zero off $S$. Two raw products give $d$ times each candidate
as an integer vector. A third measures its outputs. All arguments
are polynomial integers. The rule uses no randomness.

For a left target these candidates and their two output copies, before
the output factor $1/\sqrt2$, are
$$
        x_i=P_S U^\top P y_i,\qquad w_i=K P y_i,\qquad
        K=U P_S U^\top,\qquad y_i=V e_i
$$
using local column indices. For a right target swap $U,V$, replace $P$
by $P^\top$, permute both output copies by $P$ and negate the second.
The permutation has no effect on a simultaneous guarantee for all $R$.

For a uniform permutation, each $P y_i$ is a uniform balanced sign
vector divided by $\sqrt n$. With failure at most $d^{-h}/2$ all
candidates satisfy
$$
 \|x_i\|_\infty,\|w_i\|_\infty\le L/\sqrt n,\qquad
 \|x_i\|^2\ge1/4,\qquad L=\sqrt{2(h+6)\ln(2d)}.
$$
Indeed all linear tests have row norms at most one. Apply a sign tail
bound and condition on balance at cost at most $n+1$. For the squared
length use $K-\alpha I$, a zero-diagonal contraction. The
[random subset argument](halves.md#varying-the-inputs) gives probability
at most $\exp(-n/512)$ of a downward error above $1/4$ before conditioning.
Union bound over the list. No independence between columns is needed.

## Mean squares under a common permutation

We claim that except with probability $\exp(-\Omega(\nu^4 n))$,
$$
       f(P)=\sum_p\left|t^{-1}\sum_i w_i(p)^2-\alpha/n\right|
                        \le\nu/4.                                  \tag{1}
$$
Let $Q=\sum_i y_i y_i^\top$. This projection has diagonal $t/n$
and kills the constant vector. With $\mathbf J$ the all-ones matrix,
$$
        Z=Q-(t/n)I+\frac{t}{n(n-1)}(\mathbf J-I)
$$
has zero diagonal, zero row sums and $\|Z\|_F^2\le t$, since we
removed the diagonal and the mean off-diagonal entry.

For $a=K e_p$ the summed square is $a^\top P Q P^\top a$.
Here $\|a\|^2=\alpha$. The expected absolute contribution of the $Z$
term is at most $5\sqrt t/n$ for $n\ge8$. To see this, expand the
second moment. For two ordered off-diagonal pairs with the same
unordered indices, exactly one common index, or no common index, the
expected products of permuted entries of $Z$ are respectively
$$
        c,\quad -c/(n-2),\quad 2c/((n-2)(n-3)),\qquad
        c=\|Z\|_F^2/(n(n-1)).
$$
The second identity follows from the zero row sums. After removing
indices $i,j$, the remaining principal submatrix has sum $2Z_{ij}$,
giving the third. In these three cases the sums of absolute products
of coefficients are at most $2\|a\|^4$, $4\|a\|^2\|a\|_1^2$ and
$\|a\|_1^4$. Thus the second moment is at most $25t/n^2$.
For the $\mathbf J-I$ term, summing over $p$ costs at most
$t(\|K\mathbf1\|^2+\operatorname{tr}K)/(n(n-1))$.
Consequently $\mathbb Ef\le5/\sqrt t+2/(n-1)\le\nu/16$.

At least half the permutations have $f\le\nu/8$. Let $D$ be the
Hamming distance to this set. A transposition changes $D$ by at most
two. Exposing the images successively pairs completions for two choices
by one transposition. The centered conditional increments are bounded
by two, giving either one-sided tail at distance $u$ from the mean
at most $\exp(-u^2/(8n))$ by the exponential moment bound.
Since $D=0$ with probability at least half, $\mathbb ED\le\sqrt{8n\ln2}$.
Permutations differing at $b$ positions change each $w_i$ by at most
$2\sqrt{b/n}$ in norm. Their squared coordinates therefore change by
at most $4\sqrt{b/n}$ in total by Cauchy–Schwarz. A failure of (1)
requires $D>\nu^2 n/1024$, proving the claim.

## Selecting and trimming

Average the two diagonal output signs for each pair of copies. The
result has entries in $[-1,1]$ and sum zero. Thus (1) gives mean score
at least $-\nu/4$ for every half at once. Select a highest scoring
candidate for the requested $R$. Removing the positions outside $J'$
changes the norm by at most $L n^{-1/4}$ and the score by at most
$2L n^{-1/4}=o(\nu)$. The squared norm stays at least $1/5$ and the
score at least $-\nu/3$. Each scaled output changes by at most
$L/\sqrt n$ by flatness. Multiply the trimmed vector by $\sqrt n/(2L)$
to obtain the stated result.

When $U=V$, $P=I$ and $J$ is the left block, every candidate is one
coordinate. This is a failure of the list on a particular wiring.
Arbitrary wiring and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
remain open.

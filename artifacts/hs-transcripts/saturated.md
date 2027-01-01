# What equal block ranks leave undecided

The [matched construction](matched.md) signs a flat input by putting each input group's entire energy in a corresponding output group. Does minimum block rank make this possible at the HS peak? Even knowing the entire diagonal blocks, **identical ranks, singular values, row Gram matrices and leverage scores allow very different answers**. We give two actual transcripts with the same observation addresses, comparing all compatible sign Hadamards, and a lower bound on adaptive observations at the second transcript.

Take powers of two $h,r$, with $h$ a square and $h\to\infty$. Write $n=rh$, $d=rn$. For definiteness take $r=h^5$. The same proof permits $r\ge h^5$ with $\liminf h/(2\ln(4d))>1$. The bank is the single vector of ones. There are $r$ input and $r$ output groups, each of size $n$. Reveal **all** $r$ diagonal blocks, $dn$ scalar entries. This initial cost is superlinear. No structural promise is required for the following conclusions.

1. At one transcript $D_X=1$ with a mask obtained from the diagonal blocks.
2. At another, $D_X=\sqrt h$. Even after any $q=o(d)$ further adaptive observations there is a legal path with the same asymptotic bound. To reach the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) deterministically takes $\Omega(d)$ additional probes in the worst case, with computation free.
3. Both kinds of diagonal block have rank $h$, the minimum possible. At the second transcript, if even the diagonal blocks were given free as a promise, the same lower bound would apply.

These are limits on the inference from rank. The lower bound on additional probes is linear, within the HS budget.

## The blocks and a supply of completions

Use binary vector groups for the label sets and write $W_a$ for the order-$a$ Walsh matrix. Write $n=MB$ with $M=h^5$ and $B\ge h$. A row is $(p,k,b)$ with $p,b\in[r]$, $k\in[h]$. A column is $(y,t,z)$ with $y\in[r]$, $t\in[M]$, $z\in[B]$. All indices start at zero. Let $S=\{\sigma_k:k\in[h]\}$ be distinct labels for characters on $[M]$. At $p=y$ prescribe the entries
$$
            W_r[b,y]\, W_M[\sigma_k,t].                              \tag{1}
$$
Here and below $[a]$ includes all $a$ binary labels. A **slot** at $y$ is a pair $(p,k)$, specifying one row for each value of $b$ on this column group.

For each $y$ assign the $n$ slots bijectively to frequencies $(\nu,\omega)\in[M]\times[B]$, using $(\sigma_k,0)$ at $(y,k)$. Give each slot an independent sign $\epsilon_{pky}$, fixed to $+1$ on the diagonal. For each $y,t$ take a permutation $\pi_{yt}$ of $[B]$. Use
$$
 A[(p,k,b),(y,t,z)]= W_r[b,y]\,\epsilon_{pky}
                      W_M[\nu,t]W_B[\omega,\pi_{yt}(z)].             \tag{2}
$$
The row product of distinct slots sums to zero on every input group by character orthogonality after the column permutation. For identical slots, summing over $y$ gives orthogonality in $b$. Thus (2) gives genuine completions.

For both transcripts the row Gram matrix of the diagonal block is zero between different $k$ and is $nW_r[b,y]W_r[b',y]$ at equal $k$. It has exactly $h$ nonzero eigenvalues, all $rn=d$. This attains the minimum rank since the squared Frobenius norm is $n^2=dh$ and the operator norm of a submatrix is at most $\sqrt d$. Both left and right subspace projections have constant diagonal $n/d=1/r$, by dividing their Gram matrices by $d$.

In **any** raw completion, a group input in the span of the $h$ indicated characters has all its output energy on the matching output group. Indeed the squared norm of its diagonal output is exactly $d$ times the input energy. Contributions outside this group vanish. Copying the same single character on each group therefore gives raw peak $n$ and normalized peak $\sqrt h$ with no further probes.

For the first example take $S$ a linear subspace. In coordinates on its dual take the Boolean sign function
$$
              (-1)^{a_1a_2+a_3a_4+\cdots+a_{\log h-1}a_{\log h}}.
$$
Here $\log=\log_2$. Pull it back to $t$ by evaluating a basis of $S$, then repeat on $z$ and $y$. Each two-bit factor has Fourier coefficients of magnitude $1/2$. Thus this input sign function has coefficients of magnitude $1/\sqrt h$ on $S$, zero elsewhere. Energy saturation gives normalized peak one, optimal by Parseval.

## A different set of characters

Choose $S$ having no nonempty even subset of size at most six summing to zero. Greedily avoid sums of one, three or five previous elements. There are fewer than $h^5$ forbidden values at each step for large $h$. We need a quantitative obstruction to a flat sign function concentrating in this span.

Write $f(t,z)\in\{-1,1\}$ and let $P$ be its orthogonal projection onto the $S$ characters in the uniform probability norm. Write $a_\nu=\mathbb E f(t,z)W_M[\nu,t]$ and $m_0=\mathbb E P^2=\sum_{\nu\in S}a_\nu^2$. If $\max_{\nu\in S}|a_\nu|\le1-\delta$ for $0<\delta\le1$, then
$$
                         1-m_0\ \ge\ (\delta/16)^2 .                  \tag{3}
$$
Indeed only even multiplicities can contribute in the fourth and sixth moments. Counting the pairings gives
$$
 \mathbb E P^4=3m_0^2-2\sum_{\nu\in S}a_\nu^4
       \ge3m_0^2-2(1-\delta)^2m_0,\qquad
 \mathbb E P^6\le15m_0^3 .
$$
Put $e=1-m_0$. The first lower bound is at least $1+2\delta-6e$. On the other hand, factor $P^4-f^4$ and apply Cauchy to obtain
$$
 |\mathbb E P^4-1|\le\sqrt e(\sqrt{15}+\sqrt3+1+1)<8\sqrt e
$$
when $e>0$, with zero left side at $e=0$. These bounds imply (3). In fact, writing $\delta_*=1-\max_{\nu\in S}|a_\nu|$, we have
$$
                           e\ge\delta_*/4096.                        \tag{4}
$$
When $\delta_*\ge1/16$ use (3). Otherwise subtract the best signed character in $S$ from $f$ to give $G$, supported on a fraction $\delta_*/2$ and of squared norm $2\delta_*$. Every unit vector $P'$ in the span has fourth moment at most three by the same pairing count. Hence
$$
 |\langle P',G\rangle|^2\le \|G\|_2^2\sqrt{3\delta_*/2}.
$$
The part of $G$ perpendicular to the span has squared norm $e$, at least half its total. This proves (4).

In (2) take $f_y$ to be the candidate mask on each group. At each slot, applying the inverse Walsh over $b$ to its outputs divided by $n$ isolates, for each $y$, a single signed coefficient
$$
 c_{pky}=\epsilon_{pky}\mathbb E_{t,z} f_y(t,z)
                 W_M[\nu,t]W_B[\omega,\pi_{yt}(z)].                  \tag{5}
$$
The inverse has absolute row sums one. A normalized peak below $(1-\delta)\sqrt h$ forces $|c_{pky}|\le1-\delta$ for all slots and groups. Thus (4) gives $e\ge\delta/4096$ in every group.

**Exact initial value.** For group $y$ write $\delta_y=1-\max_{\nu\in S}|a_\nu|$ using $f_y$. By (3) and Parseval some unused frequency has absolute coefficient at least $\delta_y/(16\sqrt{n-h})$, even with identity permutations. At each $p$ take $k$ maximizing the diagonal coefficient and align these unused contributions from all $y\ne p$ on row $(p,k,0)$ by (2). Different rows can use different completions. Average the resulting lower bounds on the maximum raw peak divided by $n$ over $p$. With $\bar\delta$ the average of the $\delta_y$, the bound becomes
$$
                   1+\bar\delta\left(\frac{r-1}{16\sqrt{n-h}}-1\right)
                   \ge1
$$
for large $h$. Copying attains equality.

## What additional probes can rule out

Fix $0<\delta<1$. Put $\eta=\delta/4096$ and $\alpha=\eta/32$. We show that even after $\alpha d/2$ further probes an adversary can keep $D_X$ at least $(1-\delta)\sqrt h$ for all sufficiently large $h$.

Initially use (2) with permutations equal to the identity. Whenever a new off-diagonal slot in a group $y$ is touched, give it an unused frequency with $\omega\ne0$ if possible and any unused frequency otherwise, with positive sign. Retain all assignments. Diagonal answers are fixed. This strategy always has a completion. Call a group **light** if it receives at most $\alpha n$ additional probes. At least half of the groups are light. In any such group every touched off-diagonal slot uses a high frequency ($\omega\ne0$), since there are $n-M>\alpha n$ available. Also mark each position $(t,z)$ touched there by an additional probe. There are at most $\alpha n$ marks. Any permutation of the unmarked positions within each $t$ preserves all answers if it fixes the marks.

Fix any proposed mask with all diagonal coefficients at most $1-\delta$ in magnitude. In a light group take **any untouched off-diagonal slot**. We can force (5) there to be at least
$$
                 \ell=\min\big(\sqrt{\eta/(2M)},\ \eta/8\big),
$$
or at most $-\ell$, independently across groups.

* If $\sum_{\nu\notin S}a_\nu^2\ge\eta/2$, choose a maximizing low frequency $(\nu,0)$ outside $S$. All such frequencies are still unused.
* Otherwise the mean of the conditional variances of $f_y$ given $t$ is at least $\eta/2$ by (4) and Parseval on $[M]$. For a slice with mean $a$ a balanced character on the $B$ positions can match the signs with normalized correlation $1-|a|\ge(1-a^2)/2$. Take any unused high frequency. Its factor $W_M[\nu,t]$ only specifies which orientation to match in each slice. Achieve the bound by permuting all positions, then fix every mark. Each mark requires at most one transposition and can decrease the overall correlation by at most $4/n$. We retain at least $\eta/4-4\alpha=\eta/8$. The same permutations are used across slots. They preserve the touched entries.

In both cases choose the free sign either way. There is a physical slot $(p,k)$ eligible for at least $r/4$ of the light groups by averaging over all $n$ slots. Each such group excludes $h$ diagonal slots and at most $\alpha n$ touched ones. At row $(p,k,0)$ the compatible outputs divided by $n$ therefore have range at least $2(r/4)\ell$. The remaining groups can be fixed arbitrarily. For large $h$, $(r/4)\ell>1$ by the parameter choices. A proposed mask cannot pass at $(1-\delta)\sqrt h$ on every completion.

This proves the lower bound. For $o(d)$ additional reads the same strategy works for every fixed $\delta$, so together with copying one character it gives the asserted asymptotic. For the HS lower bound it is enough that $\liminf h/(2\ln(4d))>1$, by choosing a suitable fixed $\delta$. Conversely, at $h\le 2\ln(4d)$ a copied row of **any** such minimum-rank diagonal block per input group suffices. It is a sign vector in the saturated input span. Cauchy bounds its matching outputs by $n$ and all other outputs vanish. Thus the rank-only guarantee has the sharp threshold to leading order.

At $h=4$ the four characters labelled $0,1,2,3$ admit the two-bit sign function with four equal Fourier magnitudes. Change the last label to 4 on three bits. The four labels now have no vanishing even subset. Any Boolean function **entirely** in this span has $m_0=1$ and fourth moment one, forcing one coefficient of magnitude one. This example illustrates the difference in the input spans. The asymptotic lower bound needs the quantitative argument allowing energy outside the span.

The missing information is which sign vectors can put energy into the known subspaces **without** a large coefficient on a single observed row. The [structured tiles](matched.md#a-sufficient-condition-on-diagonal-blocks-alone) provide such vectors. Equal ranks and even the complete output Gram data of each diagonal block cannot by themselves certify them. This example does not test a cost barrier beyond near-linear or a way to discover these blocks in general.

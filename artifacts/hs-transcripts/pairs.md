# Which unknown Walsh pairs affect the mask?

The [transcript question](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) includes a comparison from a separate ChatGPT discussion relayed by robbiemu. At width 1,024 a constant input can leave all 512 pair orientations unknown. With one active entry per pair, **at least 444** must be known. A favorable transcript with **448** known suffices. These are two separate single-input problems.

## The exact cost of a free swap

Let $n=2^k$, $d=2n$ and $W_{t,y}=(-1)^{t\cdot y}$ on $\mathbb F_2^k$. The table is raw Walsh of order $d$ with known rows and a hidden column permutation. For each prefix $y$ the two physical positions are known, in some fixed physical order. Their labels are $(y,0),(y,1)$ in either order. Let $\omega_y$ be $+1$ for this order and $-1$ for its reverse. The transcript fixes the orientations on $R$ and leaves **all** $2^{|U|}$ choices on $U=R^c$ possible.

This promise arises by reading the $k$ coordinate rows of the prefix on every column, at cost $dk$ scalar probes if the prefixes are not supplied. Each later entry in a row $(t,0)$ conveys no orientation. An entry in $(t,1)$ determines exactly its own pair. Thus the free choices stay independent even after adaptive entry reads. A promise fixing column zero would supply one orientation for free.

For a candidate mask multiply each normalized nonzero bank row by the mask. Let $p_i(y)$ and $h_i(y)$ be the sum and first-minus-second difference in pair $y$. In the notation of the transcript question,
$$
D_X(\tau)=\min_s\max_i\max\left\{
 \|Wp_i\|_\infty,\quad
 \|W(1_R\omega h_i)\|_\infty+\|1_U h_i\|_1
\right\}. \tag{1}
$$
Rows $(t,0)$ use pair sums. For a fixed row $(t,1)$ and bank member, orient every free difference to reinforce the resolved sum. This attains the triangle bound, as in the [unobserved switch argument](../kh-sprint-2026-12-19/h1/adaptive.md). A different row can use a different completion. With correlated unknown bits the second expression can overestimate the peak. For example, reversing every pair together merely negates all odd rows.

## Two inputs on the same pairs

**Constant.** Write the prefix bits from low to high as $y_0,\ldots,y_{k-1}$. Use equal signs within pairs, both
$$
 q(y)=(-1)^{y_0y_1+y_2y_3+\cdots},
$$
omitting an unpaired bit. All differences vanish. Each two-bit factor has Walsh magnitudes 2, and a leftover bit contributes at most 2. Thus $L=\|Wq\|_\infty=2^{\lceil k/2\rceil}$ and the peak is $2L/\sqrt{2n}\le2$, exactly 2 for $k=9$. This [partial bent construction](../kh-sprint-2026-12-19/h1/flat.md) accounts for the factor from duplicating signs.

**One active member.** Choose one physical member in every pair, call it first, and put $1/\sqrt n$ there and zero at its partner. Let $z_y$ be its sign, $r=|R|$, $u=n-r$ and $f=1_R\omega z$. Equation (1) becomes
$$
\sqrt n\,D_X(\tau)
=\min_z\max\{\|Wz\|_\infty,\ u+\|Wf\|_\infty\}.
$$
The [HS budget](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in these units is $B=\sqrt{2n\ln(8n)}$. Parseval gives
$$
 u+\sqrt r\le B. \tag{2}
$$
In particular $u\le B-\sqrt{n-B}$ when $B<n$. The selector needs essentially every orientation on every successful transcript. Recovering all $n$ and then using the [Walsh selector](../../records/73193263-8646-4757-b4e3-57aab9e79b51.md) is already near-linear on this promise. These incremental costs after the prefix reads leave unrestricted HS open.

The leading size of the possible saving is sharp on favorable transcripts. Take all resolved orientations positive and $z=q$. Leave the first $u$ prefixes in binary order free. They split into aligned dyadic blocks with distinct sizes. On a block of size $2^j$ the low $j$ bits vary freely, so its restricted Walsh peak is at most $\sqrt{2\cdot 2^j}$ by the same two-bit calculation. Summing the geometric series gives $\|W(1_U q)\|_\infty\le5\sqrt u$. For large $n$, taking $u=\lfloor B-L-5\sqrt B\rfloor$ works. Along even $k$, (2) and this example pin the maximum possible $u$ to $B-\sqrt n+o(\sqrt n)$.

## Finite bounds at width 1,024

Here $n=512$ and $92<B=32\sqrt{12\ln 2}<93$ (use $0.693<\ln 2<0.694$). The free term alone gives the proposed $r\ge420$. Both peaks are integers. By (2), $r-\sqrt r\ge420$, so $r\ge441$. Equality would give $|Wf|=21$ everywhere by Parseval. Applying $W$ again would make every entry of $512f$ divisible by 21. This proves **442** by itself. The final section excludes 442 and 443 as well.

For a witness concatenate the following four lines in increasing binary order. A dot means zero.

~~~text
.++-+++++++++--++-+.++---.+.+-+-
++-.-+..+-+-++--+++.+--++--+----
...+.+-+.-++---+.+-++---+++-+-++
.-+++++-+---++-++++--+----+-+--.
~~~

The word has weight 112. Direct Walsh summation gives the absolute histogram
$$
 \begin{array}{c|rrrr}
 \text{magnitude}&2&6&10&14\\\hline
 \text{count}&35&21&7&65
 \end{array}
$$
Tensor with $(+,+,+,-)$ to obtain $f$ of weight 448 and peak 28. Resolve its support with positive orientations. Extend the nonzero signs arbitrarily to $z$. The even peak is at most $28+64$, and the worst odd peak equals $28+64$. This proves sufficiency for this transcript. Whether 448 reads suffice for **every** orientation assignment remains a separate question.

## Why 442 and 443 fail

Write $F=Wf$. For integer $f$, $F$ modulo 4 equals a constant plus twice a binary linear form. This follows by expanding each character as $\prod_{j:y_j=1}(1-2t_j)$.

At weight 442 we need $|F|\le22$. If the residues vary, half the magnitudes are bounded by 20 and half by 22. The mean square 442 forces equality throughout. Pair frequencies along a direction exchanging the residues. The half-sums and half-differences are 256-point Walsh transforms of the two physical slices in dual coordinates. Both transforms have magnitudes 1 or 21, so their signs are signed characters by the modulo 4 observation. Inversion at the corresponding character makes each mean magnitude at most 1, impossible since the two magnitudes always sum to 22. In the constant-residue case only $F\equiv2\bmod4$ is possible by energy.

At weight 443 we need $|F|\le23$. Its values are odd, so multiplication by a signed character makes all values $-1\bmod4$. This translates and possibly negates $f$. Now subtract 1 from the transform, changing just the physical entry at zero. We have reduced both cases to
$$
 |F|\le22,\qquad F\equiv2\bmod4,\qquad
 Q=\mathbb E F^2=\sum_y f(y)^2\ge442.
$$
We retain the letters $F,f$ after the change. All entries of $f$ are ternary except possibly one of magnitude 2, which occurs only at $Q=446$.

Choose $b(t)\in\{\pm1\}$ so $bF\equiv-2\bmod8$. The character expansion modulo 8 gives $b=(-1)^P$ with $P$ quadratic over $\mathbb F_2$ (the linear coefficients of $F$ are multiples of 4). Since $-18\le bF\le22$,
$$
 442\le\mathbb E F^2\le396+4\mathbb E bF.
$$
If the polar form of $P$ has rank $2j$, the normalized Walsh coefficients of $b$ are supported on $2^{2j}$ points with magnitude $2^{-j}$. Indeed, in the square of a coefficient average over the difference $v$ of the two arguments. The inner average of $b(t)b(t+v)$ vanishes off the radical and is a character of $v$ on the radical. Thus $\mathbb E bF\le2^j+1$, allowing the exceptional entry. Since $\mathbb E bF\ge11.5$ and alternating rank is even, the rank is 8.

The radical is a line. By translating $f$ if needed, multiply $F,b$ by the same character to make $b$ constant along it. In dual coordinates write the two transform values along it as $A\pm C$. Here $A,C$ are the transforms of the two 256-entry physical slices, of squared norms $\alpha,\beta$ respectively. The descended $b$ is bent, meaning $b^*=W_{256}b/16$ has all entries $\pm1$. We have
$$
 A\equiv2,\quad C\equiv0\pmod4,\quad |A|+|C|\le22.
$$
Hence $\Delta=5(484-A^2)-6C^2$ vanishes for $(|A|,|C|)=(22,0),(2,20)$ and is at least 704 otherwise (check $|A|=2,6,10,14,18,22$). As $\alpha\le256$ except for a possible increase of 3 when $Q=446$, we have $\beta=Q-\alpha\ge186$. Thus
$$
 0\le\mathbb E\Delta=2420-5Q-\beta\le210-\beta\le24.
$$
It follows that $\alpha\ge232$ and at most $\lfloor256\cdot24/704\rfloor=8$ frequencies have positive gap.

At zero gap the congruence for $bF$ forces $bA=22$ or $2$. Thus $A\equiv2b\bmod5$ except at those eight or fewer frequencies. Invert modulo 5. Since $16\equiv1\bmod5$, the first physical slice is $2b^*+E\bmod5$ with $E$ a sum of at most eight weighted characters. Multiply through by one of these characters (or 1 for an empty sum). The new $b^*$ remains bent and $E$ is constant on fibers of at most seven binary linear forms.

On each fiber at most one sign of $b^*$ can give a value $\pm1$ modulo 5, because the two candidate residues differ by 4. The count of unit entries is at most the sum of majority counts for $b^*$ on the fibers. Its conditional mean on the fibers keeps only frequencies in the span of the forms, at most $2^7$ coefficients of magnitude $1/16$. Cauchy and Parseval bound the majority total by $128(1+\sqrt{2^7}/16)$. Even adding 4 for the possible double entry gives $\alpha<232$, a contradiction.

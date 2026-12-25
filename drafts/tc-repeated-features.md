# Two extensions of the three-feature example

Take ordinary rows $(a_i,b_i,c_i)$ for $1\le i\le N$, public special rows $W_t=0,W_j=(2,0,0)$, $v=(1,0,0)$ and $x_s=(1,s,s^2+z)$ with $s\in\{1,\ldots,N\}$ and $|z|\le1/40$. The candidate label can be any ordinary class. Use the head-gradient inner product with strict cutoff $1/4$. All validation logits are public. Only $b_i,c_i$ are free. Count the rank of exact scalar linear measurements, including setup, on the deterministic reader's run at the head in question. Each decision claimed before fallback must be sound on every compatible head in the stated domain.

The public ideal rows are $(4-8i^2,16i-3\pi_i/i,-8)$ for fixed bits $\pi_i$. A checked head has errors at most $1/4$ in each of the three centered coefficients $a_i+ib_i+i^2c_i$, $b_i+2ic_i$, $c_i$ relative to their ideal values. The quadratic budget implies this. The [template proof](tc-template.md) gives two facts used below.

* A checked head accepts exactly when $\pi_s=1$. At a rejecting index, lowering the selected logit by three forces acceptance even if every other ordinary logit changes by up to three in either direction. Keep validation and special logits fixed.
* If the public validation logits satisfy $a_i\le-3-7(i-1)$, multiply the excess over $1/4$ by the positive candidate denominator. The result is at most $(3/4)e^2-(11/48)\sum_i e^{\alpha_i}$, where $\alpha_i=a_i+sb_i+(s^2+z)c_i$. This follows from the ordinary validation probabilities being below $1/48$ and the negative coefficient at $t$. In particular any ordinary logit at least $7/2$ forces rejection, regardless of the other ordinary logits.

## Repeated rejecting features

Let $R$ be $r\ge1$ distinct indices with $\pi_s=0$. Request one or more features at each such index. Their slopes are $w=s+z/s$. On a checked head, **more than $r$ distinct slopes require rank at least $r+1$**. In the smaller intervals $|w-s|\le\eta=1/(4096N^2)$ this lower bound is sharp for arbitrarily many slopes. The argument works over the reals and over the rationals with rational measurements. The set of requested indices is public.

**Lower bound.** Freeze the adaptive transcript. Restrict perturbations to the $r$ rows in $R$. The second-coordinate block must have rank $r$. Otherwise take a nonzero kernel vector on those entries, choose $s$ maximizing the absolute entry, and rescale to lower the selected logit at a requested feature of $s$ by three. All changes there have magnitude at most three, contradicting the first fact.

If the whole rank were $r$, every change $u$ to the third coordinates would admit a unique compensating change $Fu$ to the second coordinates, with $F$ linear. This follows because the second block already spans the restricted transcript image. At slope $w$ the logit change is $s(F+wI)u$. If $F+wI$ were invertible, set this vector to $-3\mathbf 1$, forcing acceptance. Thus every requested slope is a root of the monic degree-$r$ polynomial $\det(F+wI)$. More than $r$ slopes contradict this. Exactly $r$ slopes need only the $r$ own logits.

**Upper bound on the smaller intervals.** Define polynomials, with products over $j\in R$,
$$
 L_i(w)=\prod_{j<i}(w-j-\eta)\prod_{j>i}(w-j+\eta).
$$
Query the $r+1$ coefficients of $Q(w)=\sum_{i\in R}L_i(w)(b_i+w c_i)$. They are linear forms. On $|w-s|\le\eta$, the value $L_s(w)$ is nonzero. For $i>s$,
$$
 \frac{L_i(w)}{L_s(w)}
 =\frac{w-s-\eta}{w-i+\eta}
 \prod_{s<j<i}\frac{w-j-\eta}{w-j+\eta}.
$$
For $i<s$ reverse the signs of $\eta$ and take the product over $i<j<s$. Both ratios are nonnegative. The leading factor is at most $4\eta/|i-s|$. Each intermediate factor is at most $1+4\eta$, and $(1+4\eta)^r\le e^{4r\eta}<2$. Therefore $p_i=L_i/\sum_{j\in R}L_j$ are probabilities with $p_i\le8\eta/|i-s|$ for $i\ne s$.

The measured coefficients and public validation entries give
$$
 m=\frac{\sum_{i\in R}L_i(w)a_i+sQ(w)}{\sum_{i\in R}L_i(w)}
 =\sum_{i\in R}p_i\alpha_i.
$$
For $s\in R$ and $|w-s|\le\eta$, reject if the validation bounds hold and $m\ge7/2$. Abstain in all other cases. Indeed $\sum_i e^{\alpha_i}\ge\sum_{i\in R}p_i e^{\alpha_i}\ge e^m$ by convexity, and $e^{7/2}>4e^2$. This rule is universally sound.

On checked heads $\alpha_s\ge4-73/160$. At another rejecting index $i$, the ideal logit at $z=0$ is $4-8|i-s|^2$. The centered errors and $z$ contribute at most $(1+|i-s|+|i-s|^2)/4+33/160\le |i-s|^2$. Hence $\alpha_s-\alpha_i\le10|i-s|^2$. Consequently
$$
 m\ge\alpha_s-80\eta\sum_{i\in R}|i-s|
 \ge4-73/160-80\eta N^2>7/2.
$$
This counts measurements. Constructing and evaluating the polynomials and storing their rational coefficients have separate costs. The upper bound uses the smaller intervals, while the lower bound holds throughout $|z|\le1/40$.

## Finite rational inputs and bounded exact answers

Now use the ideal head, $z=0$ and at most one feature per index. Let $a$ requested examples accept and let $R$ index the $r$ requested rejections. Set $d=r$ for $a=0$, $d=N+r$ for $a=1$, and $d=2N$ for $a\ge2$.

Fix an integer $M\ge1$. Give the reader the promise that each rational weight has absolute reduced numerator and positive denominator at most $32N^4M$. If each exact scalar probe has at most $L$ possible answers conditionally on prior answers, then at the ideal head
$$
 L^k\ge(M+1)^d,
$$
where $k$ is the rank on the free coordinates. A sufficient alternative hypothesis is that the free coefficients of each probe can be rescaled by a single nonzero factor to integers of magnitude at most $P$. In that case take $L=1+MPN(N+2)$ in this inequality. With $M=N\ge2$ and $P$ polynomial in $N$ this gives $k=\Omega(d)$ on inputs with $O(\log N)$ bits per coordinate.

**Integer directions.** Write $e_{2i},e_{3i}$ for the coordinate axes corresponding to $b_i,c_i$. Form an injective matrix $B$ of $d$ columns as follows.

* With no acceptance use $e_{2i}$ for $i\in R$.
* With one acceptance at $s_0$ use all $N$ second axes, then $e_{3i}-s_0e_{2i}$ for $i\in R$.
* With at least two acceptances use all $2N$ axes.

For distinct $x,x'\in\{0,\ldots,M\}^d$ let $h=B(x-x')$. The second changes have size at most $(N+1)M$ and the third changes at most $M$. Suppose $h$ belongs to the kernel of the ideal transcript.

If an accepted feature sees any nonzero ordinary-logit change, that change is integral. Orient and multiply $h$ by $8N^2$. The affected logit becomes at least 4 because every ideal ordinary logit is at least $4-8(N-1)^2-3N\ge4-8N^2$. That feature must reject.

Otherwise two distinct acceptances are impossible since they would force $h=0$. With no acceptance, write $h=\sum_{i\in R}u_i e_{2i}$. With one acceptance the coefficients on the first $N$ columns vanish, leaving $h=\sum_{i\in R}u_i(e_{3i}-s_0 e_{2i})$. Choose $s$ maximizing $|u_s|$. Scale by $-3/(s u_s)$ in the first case and $-3/[s(s-s_0)u_s]$ in the second. The chosen logit decreases by three and the remaining changes there have magnitude at most three. This feature must accept.

These alternatives remain inside the promised domain. After the integral scaling, a second weight has magnitude at most $16N+8N^2(N+1)M\le32N^3M$ and denominator at most $N$. Third weights stay integral with magnitude at most $8+8N^2M$. After the rational scaling, the scale denominator is at most $N^2M$, the second weights have magnitude at most $19N$ and denominator at most $N^3M$, and the third weights have magnitude at most 11 and denominator at most $N^2M$. The unscaled grid differences also fit. The first weights never change. Thus a hidden difference would give an admissible opposite decision with the identical transcript.

**Adaptive counting.** Start with the whole grid as a set $A$. Maintain that all pairwise differences mapped by $B$ annihilate the ideal transcript prefix. At each step choose $x_0\in A$. The admissible heads $W^*+B(x-x_0)$ for $x\in A$ all reach this prefix. Keep a largest subset giving the same next answer. This answer need not be the ideal answer. Linearity ensures the new pairwise differences annihilate the longer prefix, and recentering on the next step restores the ideal answers. A dependent probe leaves all points. Each independent probe reduces the cardinality by a factor at most $L$. With scaled integer coefficients, the probe values on this translated grid lie in a translate of an integer interval of length at most $MP[N+N(N+1)]$, giving the alternative $L$ above. At the end at most one point survives by the kernel argument. This proves the inequality.

The cardinality bound refers to exact answers, including any values used internally before branching. A rounded response has a different kernel argument. Merely placing the inputs in a finite rational set does not suffice. With unbounded coefficients and unbounded answers one can clear a common denominator and pack the finite grid into a single positional sum.

## Small checks

Run `timeout 10 python3.11 -B artifacts/tc-decision-sprint/template/supplement.py` from the root. The [standalone controls](../artifacts/tc-decision-sprint/template/supplement.py) use the [rational replay](../artifacts/tc-decision-sprint/template/review.py). The script checked 740 repeated-rejection cases and 36 finite-height collisions. The repeated cases compare the polynomial reconstruction to a direct weighted average. The finite cases search for a collision in the frozen transcript and check both the height of the alternate head and equality of the actual adaptive answers. The general arguments above are separate from these controls.

# A linear number of rows can be ambiguous in other cyclic cores

For every $b\ge2$ there is an exact dephased cyclic core of size $q=8^b-1$ with a panel of
$$
 m=8^{b-1}+6=(q+1)/8+6
$$
distinct rows admitting two inequivalent ordered labelings. **The $q$ observed column patterns are pairwise distinct.** The same two copies of the template can even agree on $m$ whole rows and $m$ whole columns simultaneously.

The cyclic word is supplied. The border is marked and positive. The only hidden operations are independent permutations of the core rows and columns. Call two ordered row lists equivalent if a pair of permutations $\rho,\pi$ satisfying
$$
 A_{\rho(r),\pi(x)}=A_{r,x}\qquad\text{for every core row and column}
$$
sends the first list to the second by $\rho$. We allow *all* such pairs. A matching on a panel alone requires the equality only for its rows. The distinction matters even when the matching forces a unique $\pi$.

## The template

Use $E=\mathbb F_8=\mathbb F_2[w]$ with $w^3=w+1$, and write $\operatorname{tr}(z)=z+z^2+z^4$. In the basis $1,w,w^2$ this trace extracts the constant coefficient. Put
$$
 h(t)=(-1)^{\operatorname{tr}(t^3)},\qquad A_{r,x}=h(r\cdot x),\qquad r,x\in E^b .
$$
The zero row and column are the positive border. Cubing permutes $E$ since $\gcd(3,7)=1$, so $h$ is balanced. Two independent rows are orthogonal since their two dot products range uniformly over $E^2$. For two distinct nonzero proportional rows $r,ar$, their product is $(-1)^{\operatorname{tr}((1+a^3)(r\cdot x)^3)}$, also balanced. Every nonzero row sums to zero, proving the Hadamard property.

To see the cyclic order, identify column vectors with elements of $F=\mathbb F_{8^b}$ in an $E$-basis. Choose any nonzero $E$-linear functional $\ell:F\to E$. Identify a row with the field element $R$ for which $r\cdot x=\ell(RX)$, where $X$ represents $x$. Indeed, different $R$ give distinct functionals by invertibility of multiplication by a nonzero field element, and there are $8^b$ functionals. With a generator $g$ of $F^\times$, the row $R=g^{-i}$ and column $X=g^j$ have entry
$$
 f(j-i),\qquad f(k)=h(\ell(g^k)),\qquad k\in\mathbb Z/q\mathbb Z .
$$
This is a case of the [Gordon–Mills–Welch construction, §§5–6 and Theorem 4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9C377AE31ED76315C26280B65F0C9F30/S0008414X00017995a.pdf/some-new-difference-sets.pdf#page=11). The negative signs in $E^\times$ have exponents $\{0,1,2,4\}$ in base $w$. The argument here needs no classification of difference sets or their symmetries.

## A symmetry on the panel

Let $L$ swap the coefficients of $w,w^2$ and keep the constant coefficient. It preserves the binary pairing $\operatorname{tr}(uv)$, which in these coordinates is $u_0v_0+u_1v_2+u_2v_1$. Define the permutation $\theta$ by $\theta(t)^3=L(t^3)$. Then
$$
 h(\theta(u)\theta(v))=h(uv).
$$
Indeed the two exponents are the pairings of $L(u^3),L(v^3)$ and of $u^3,v^3$. Explicitly $\theta$ interchanges $w,w^2$ and $w^3,w^5$, fixing $0,1,w^4,w^6$.

Write a vector as $(a,v)\in E\times E^{b-1}$. On both axes use $\tau(a,v)=(\theta(a),v)$. Take as panel $P$ all nonzero vectors with $a=0$ or $v=0$, giving $(8^{b-1}-1)+7=m$ rows. If the row or the column belongs to $P$, at most one of $a x$ and $v\cdot z$ is nonzero. Therefore
$$
 A_{\tau(a,v),\tau(x,z)}=A_{(a,v),(x,z)}
$$
on the whole union of the indicated rows and columns.

The rows $(0,v)$ determine $z$ from the column pattern. For distinct $z,z'$ choose $v$ with $v\cdot(z-z')\ne0$. Some scalar multiple of $v$ separates them since the functions $s\mapsto h(su)$ are distinct for distinct $u$, by the same balance argument as for proportional rows. The rows $(a,0)$ similarly determine $x$. Thus all patterns are singletons and the column matching for these two ordered lists is forced to be $\tau$.

## Why the matching stops

In fact **no core row outside $P$ has a partner** under this forced column permutation. Such a row has $a\ne0$ and $v\ne0$. A partner $(c,u)$ would require
$$
 h(a x+v\cdot z)=h(c\theta(x)+u\cdot z)\qquad\text{for all }x,z .
$$
We may include the zero column since both signs there are positive. Setting $x=0$ forces $u=v$ by distinctness of the rows in dimension $b-1$. Now $v\cdot z$ ranges over $E$. The function $h$ has no nonzero additive period. Indeed its four negative arguments $1,w,w^2,w^4$ sum to $1$, whereas a period would pair them into two pairs with the same sum, giving total zero. Consequently $a x=c\theta(x)$ for every $x$. Taking $x=1$ gives $a=c$ and taking $x=w$ gives a contradiction.

This also gives an [extension collision](completion.md#how-many-correct-labels-suffice) with $8^{b-1}+2$ **correctly labeled** anchors. Take the fixed rows of $\tau$ in $P$. The two unused rows $(w,0)$ and $(w^2,0)$ have equal plus counts inside each anchor block since $\tau$ preserves every block and exchanges those rows. Adding just the first of these rows, matched to the second, already forces the same column permutation. The first-coordinate labels $1,w^4,w$ have cubes $1,1+w+w^2,1+w$, a binary basis. Their three signs determine $x^3$ by the nondegenerate trace pairing, hence determine $x$. The failure to extend therefore holds even for this single disputed label.

## Order 64 and the cost of whole rows

For $b=2$ the two coordinate axes give 14 rows in a core of size 63. Ten are fixed. With those ten and the disputed row all 63 column patterns are distinct. The missing row $(1,1)$ illustrates the obstruction. Evaluating a putative partner on columns along the two axes forces the partner to be $(1,1)$ since $h(\theta(t))=h(t)$. On column $(w,w)$ the old entry is $h(0)=+1$ and the partner would give $h(w^2+w)=h(w^4)=-1$.

For a check in cyclic indices take $F=E[\eta]$ with $\eta^2=\eta+1$. This quadratic has no root in $E$ since $E^\times$ has order seven. Put $\ell(x+z\eta)=x$, so $\ell((a+v\eta)(x+z\eta))=ax+vz$. The element $g=1+w\eta$ generates $F^\times$ since $g^9=w^5$ and $g^{21}=1+\eta$ are both different from one. With row indices $i$ for $g^{-i}$, the panel consists of $i\equiv0,3\pmod9$. The second labeling exchanges $9,36$ and $45,54$. The failing entry above is row 42, column 48, with column 48 sent to 14.

For any prescribed $m$ physical rows an adversary can place $P$ there. A deterministic algorithm using only whole-row reads to recover the column order up to full symmetry can also be answered adaptively. Assign each new physical row the next unused label of $P$ in the first copy and its $\tau$ image in the second. Use column orders differing by $\tau$ throughout. Both partial row assignments extend arbitrarily to permutations. The responses agree through $m$ distinct reads and the column orders are inequivalent by the missing-row argument. This forces $\Omega(q^2)$ scalar probes for this whole-row strategy, even with unlimited computation.

The example limits a generalization of [Paley panel rigidity](rigidity.md) to arbitrary supplied cyclic words. It leaves open the prime Paley case, algorithms mixing partial probes on both axes, and [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), which asks for a mask and does not require identifying the orders.

## Replay

Run `python3 -B artifacts/h-paley/other_cores.py`. The [replay](other_cores.py) takes the degree-two example above and a degree-three extension defined by $X^3+wX^2+1$ with generator $wX^2$. It checks the full multiplicative orbit, the cyclic and dot-product descriptions of the signs, orthogonality, the two panels and the absence of a matching row off the panel under the forced column permutation. At core sizes 63 and 511 the panels have sizes 14 and 70, with 10 and 66 fixed anchors. This finite replay supplements the argument for arbitrary $b$.

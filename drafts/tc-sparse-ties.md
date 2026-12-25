# An exact head-score tie needs few distinct logit pairs

An apparent quadratic step in the [rational tie test](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md) is avoidable. Here a class pair means **a distinct candidate logit value and a distinct validation logit value**, independent of whether those values occur at the same class. At a nontrivial exact tie there are at most as many such pairs as classes.

## Statement

Use finite rational logits $a_i,b_i$ over $C\ge2$ classes, labels $y,t$, nonzero rational feature dot $H$, and rational cutoff $\tau$. Put $p=\operatorname{softmax}(a)$ and $q=\operatorname{softmax}(b)$. Let $r,s$ be the numbers of distinct values of $a,b$. Let $g_a,g_b$ denote the greatest common divisors of the positive multiplicities in each histogram. If $H(p-e_y)^\top(q-e_t)=\tau$, then

$$
 \tau=H(\mathbf 1_{y=t}-1/C),\qquad C\mid g_a g_b,\qquad rs\le C.
$$

Consequently the existing coefficient grouping needs at most $C$ distinct cross-sum **operations**, apart from its linear terms, if the multiplicities are checked first. A strict comparison rejects an exact tie. For one class or $H=0$, the score is identically zero and one should compare directly.

## Why the number of pairs is bounded

Shift by the two cross-label logits, $u_i=a_i-a_t$ and $v_i=b_i-b_y$. Choose any common denominator $D>0$ for all shifts. Use integer Laurent polynomials

$$
 A=\sum_i X^{D u_i},\qquad B=\sum_i X^{D v_i},\qquad
 L=\sum_i X^{D(u_i+v_i)} .
$$

As in the earlier result, $e^{1/D}$ is transcendental since $e$ is. Clearing the two positive denominators, equality at that point forces a polynomial identity over the rationals. Evaluating at formal base one gives the necessary cutoff above. At that cutoff the identity becomes

$$
 AB+C L=C(A+B). \tag{1}
$$

Thus every coefficient of $AB$ is divisible by $C$. Their gcd is exactly $g_a g_b$. To see the reverse divisibility after factoring these two numbers out, reduce the remaining two polynomials modulo any prime. Neither vanishes since each has coefficient gcd one. Their product is nonzero since the product of their highest surviving terms survives. This also works for negative exponents. No prime divides all coefficients of the remaining product.

Each occupied bin in the first histogram has count at least $g_a$, so $r g_a\le C$. Similarly $s g_b\le C$. Multiplication and $g_a g_b\ge C$ give the conclusion. This reasoning uses nonnegative integer counts. It gives a size bound specific to the tie identity, beyond the general observation that a partition function is a positive sum.

A further necessary condition concerns the geometry of the supports. Apart from the two constant vectors, the shifts must have opposite weak signs. If both have positive maxima, their sum is larger than any exponent on the right of (1), and the left has no cancellation. The same applies to two negative minima. A constant vector forces the other to be constant by (1). After exchanging sides if needed, write the supports as $P$ and $-N$, where both sets contain zero and otherwise only positive values. For every $x\in P$, $z\in N$, the difference $x-z$ belongs to $P\cup(-N)$. Let $h$ be the least positive member of either set, say $P$. Repeatedly subtracting $h$ from each positive member of $N$ forces a multiple of $h$ and all smaller positive multiples in $N$. In particular $h\in N$ and the same reasoning applies to $P$. Thus both supports are complete progressions from zero with a common step. The implementation only needs the multiplicity condition.

## Work, example and limit

[Reference implementation](../scripts/exact_tc_t2_sparse_ties.py) · [Output](../artifacts/tc-decision-sprint/t-ties.json)

Run `python3.11 -B scripts/exact_tc_t2_sparse_ties.py`. After checking the trivial cases and the required cutoff, form the two histograms and test $rs\le C$ and $C\mid g_a g_b$. On a pass use the original identity checker, which groups the paired terms, the two linear terms and the histogram cross-sums. This costs $O(C)$ dictionary operations and rational additions or multiplications, plus the count gcds, and $O(C)$ entries. A deterministic ordered map gives $O(C\log C)$ comparisons. Python dictionaries need not give worst-case linear time. Count gcds use $O(\log C)$-bit operands. Rational bit costs, arbitrary precision needed to separate non-ties and the expense of obtaining all logits remain. Neither factoring $C$ nor forming $D$ is needed.

Take $C=4$, $a=(0,0,1,1)$, $b=(0,-1,0,-1)$, $y=0,t=1$, and $H=-4$. Here $r=s=g_a=g_b=2$ and $\tau=1$. We have $A=2+2X$, $B=2+2X^{-1}$, $L=2+X+X^{-1}$, and (1) holds. This attains $rs=C$. With $b=(0,0,-1,-1)$ the two histograms and cross-label logits are unchanged but $L=4$ and the scores no longer tie. Testing the histogram alone would be wrong.

The script checks 1,639 anchored ternary cases through four classes and 512 seeded rational cases against the earlier grouping, exercises replicated nonuniform ties through 151,936 classes and tests examples with up to nine distinct levels on one side. The wide checks are symbolic constructed cases. At cutoff zero and $H\ne0$, the first condition already rules out equality. The new test addresses the exceptional cutoff and does not change the measured zero-cutoff comparisons.

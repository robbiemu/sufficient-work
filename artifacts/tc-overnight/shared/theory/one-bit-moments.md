# One bit on a ternary grid defeats every fixed order of moments

For each finite moment order there are two scalar laws matching all those moments whose **minimum values** differ. The grid, dimensions and bit count stay fixed. The number of source atoms can grow with the order. No unbounded decoder entries, high message rate or limiting grid are needed. We can solve the whole error curve.

Use scalars $X=RZ,\ Y_1=S,\ Y_2=1$, where $3/4\le Z\le1$, $S=\pm1$ and $R$ is an independent fair sign. Require
$$
                \Pr(S=-1\mid Z)\le 3/64 \quad\text{almost surely}.
$$
The shared sign of a large weight is useful for both products, but one input may reverse the intended sign. The targets are $F=XS$ and $G=X$. This is a controlled scalar source, with no empirical frequency claim. A finite law can be checked by checking equal mass for the two signs of $R$ within every $(Z,S)$ cell and counting the negative conditional masses of $S$ at each magnitude.

## Rate, grid and answer

Use three nonempty public books of sizes $a,d,e$ whose entries are in $\{-1,0,1\}$, the integer grid with unit step and endpoints $-1,1$. Allow all allocations $ade\le2$, counting unused triples. The decoder outputs $UV,UW$, reusing the exact same $U$. The books are fixed before the draw. Allow no changes of scale, offsets, side channels or clipping of the targets. Book storage costs at most four ternary entries plus the split. There is one bit per draw. Index selection is optimized. The separate construction also uses nearest lookup within each chosen book.

Write $D_1,D_2$ for expected squared errors. Put
$$
       d_0=\mathbb E(1-Z)^2,\qquad C=4\,\mathbb E[Z\,\mathbf1_{S=-1}]\le3/16.
$$
Budgets $B<d_0$ are infeasible. At every $B\ge d_0$ the minima under $D_2\le B$ are

| Information at the sender | Minimum $D_1$ |
|---|---:|
| Joint access to all inputs, randomized | $d_0+\max(0,C-(B-d_0))$ |
| Each index sees just its own factor, even with independent-of-source shared coins | $d_0+C$ |

The second answer also holds with deterministic separate senders. These are hard constraints on the **mean** squared errors. No random change of books is used.

**Converse for joint access.** Every product is ternary, so each individual mean loss is at least $d_0$. We show $D_1+D_2\ge2d_0+C$.

* If $a=1$, at least one prediction is constant. Both targets have mean zero. The constant costs at least $\mathbb E Z^2\ge d_0+1/2$, enough.
* If $a=2$, both private words are constant. A zero private word also costs at least $\mathbb E Z^2$. If either sign is missing from the shared book, one of the signs of the first prediction is unavailable. Conditional on $Z,S$ the first target has that sign with probability $1/2$. On those draws the extra loss is at least $Z^2-(1-Z)^2\ge1/2$, giving at least $1/4$ in expectation.
* Otherwise the shared book is $\{-1,1\}$ and both private words are signs. With equal private signs and $S=-1$ the predictions agree and the targets disagree. Exactly one wrong sign costs an extra $4Z$. With opposite private signs the same charge occurs on $S=1$, whose conditional mass is at least as large. This proves the lower bound for every randomized choice.

**Attainment.** Take the two shared signs and constant private words $+1,+1$. Send $R$ except on $S=-1$, where with probability $\alpha$ send $-R$. The error pair is $(d_0+(1-\alpha)C,d_0+\alpha C)$. Use $\alpha=\min(1,(B-d_0)/C)$ if $C>0$, else zero.

**Separate senders.** When $a=1$, even a varying first private index observes only $S$ and independent coins. The conditional mean of $F$ remains zero, so the loss is at least $\mathbb E Z^2$. When $a=2$ the first prediction depends only on $X$ and coins. Its conditional target mean is $X\mathbb E[S\mid Z]$ with sign $R$ and magnitude at least $(3/4)(1-6/64)>1/2$. The best ternary choice is therefore $R$, costing $d_0+C$. The same construction at $\alpha=0$ has second loss $d_0$. The shared lookup is simply the nearest of the two signs. In particular at $B=d_0$ even requiring nearest lookup within the selected books under separate access leaves the separation below intact.

## Two sources invisible to all moments through a chosen order

Choose any integer $s\ge1$, put $n=\lfloor s/2\rfloor+2$, and select $n$ distinct rational magnitudes $z_i\in[3/4,1]$. Let
$$
 x_i=z_i^2,\qquad w_i=\frac1{\prod_{j\ne i}(x_i-x_j)},\qquad
 L=\sum_i|w_i|,\qquad \Pr(Z=z_i)=|w_i|/L.
$$
For $\eta=\pm1$ choose
$$
               \Pr_\eta(S=-1\mid Z=z_i)=(2+\eta\,\operatorname{sign}w_i)/64 .
$$
The weights satisfy $\sum_i w_i x_i^j=0$ for $0\le j\le n-2$ by taking the leading coefficient in Lagrange interpolation on the $n$ nodes. Hence $S$ has the same marginal on the two laws. The individual input laws, both target marginals, and the joint law of the singular values of $X,Y_1,Y_2,F,G,[F,G]$ agree. Indeed $R$ is fair and the magnitudes depend on $Z$ alone.

Every monomial in the entries of $(X,Y_1,Y_2,F,G)$ of total degree at most $s$ reduces to $(RZ)^j S^l$ for $j\le s$. An odd $j$ gives zero. At even $j$ and odd $l$ the difference vanishes by the weight identity at exponent $j/2$. The remaining cases only see the unchanged $Z$ distribution.

But the difference of the two $C$ values is
$$
                   C_+-C_-=\frac{1}{8L}\sum_i w_i z_i\ne0 .
$$
The sum is the leading coefficient of the degree-at-most-$n-1$ interpolant to $\sqrt x$. If it vanished, subtracting a polynomial of degree at most $n-2$ from $\sqrt x$ would give $n$ distinct zeros. Repeated Rolle's theorem would force a zero of the $(n-1)$st derivative of $\sqrt x$ on a strictly positive interval, impossible. Thus even at the shared floor $B=d_0$ the two optimal values differ, for **both** information contracts.

For $s=2$ take magnitudes $3/4,7/8,1$. The signed weights normalized by $L$ are $(15,-28,13)/56$. The common second floor is $11/448$. The first minima there are $477/3584$ and $479/3584$. A single additional statistic, the signed mass $C$ above, gives the entire answer on this class when the marginal of $Z$ is available. It is not a fixed-degree polynomial moment. Computing both numbers from $n$ magnitudes takes a linear scan of a supplied conditional table, including checking the assumptions. Source construction by the product formula takes quadratic arithmetic. There is no asserted constant separation as $s$ grows or training-time saving.

The conclusion concerns exact values under arbitrary **dependence**. It is consistent with [conditional encoder moment sets](source-moments.md) and complements the [matrix construction](moment-budgets.md), which permits prescribing many independent missing optima. Allowing a free decoder table or more transmitted bits changes the admissible class.

[Exact checks](check_one_bit_moments.py) · [Transcript](check_one_bit_moments.txt)

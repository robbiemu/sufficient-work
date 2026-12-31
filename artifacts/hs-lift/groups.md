# Opposite private groups can share the entire first reply

The [previous comparison](../hs-flags/identification.md#two-independent-groups) took two groups of private pairs. One group was equal throughout, the other differed in at least half its pairs. In the general kernel problem a population test could identify the active group on every legal reply. Can one force that bit by encoding the private cells in an actual supplied Hadamard and asking for the first signing trial?

**No for any fixed one-cell encoding at the stated scale.** The obstruction holds even if the decoder of the word has no restrictions at all. It applies to the two private groups, not just to a particular population statistic. The proof uses rank of a whole matrix difference, not merely equality on one measured input. It does not prove that every pair of supplied Hadamards has a common reply.

## Model and claim

At growing dyadic $t$, each group has $B$ pairs of private order-$t$ raw sign Hadamards $(P_b,Q_b)$, with $3\le B\le t^{O(1)}$. The two promises are those above. In particular $B=t^3$ is allowed. Consider a fixed public list of constructions of dyadic order $d$ (which may vary along the list). A supplied scalar is public or a signed copy of one source cell at a public address. This covers every deterministic construction querying at most one private bit per output entry. Each constructed table must be a sign Hadamard on the two promises. It need not be one when neither promise holds.

Fix also a list of raw addresses to observe in the sources or the constructed tables. Take the total of the constructed orders **plus** this count to be $O(Bt^{1+\sigma})$ for fixed $0\le\sigma<1/2$. Then there are two opposite instances agreeing on all the listed observations such that on **each** construction of order $d$ the two raw tables differ by a matrix of rank at most $4d/t$. In fact the changes have a common kernel of codimension at most $4d/t$ throughout a cube of choices of minimum-area private switches.

Consequently, at every sufficiently large constructed width, on any common promised [initial flat packet trial](marginals.md#the-physical-request) the two extensions admit **one identical complete physical word, with no additional errors**. This includes all scales, edges and test halvings. The public input signs and bin can even be chosen later. The result extends to the stated initial flat banks and diffuse trials below. A decoder can choose trials and process their complete replies adaptively on the fixed list. The result does not allow arbitrary new adaptive raw addresses, or new encodings chosen after the observations. It gives no probe upper bound for producing the word.

## A derivative of the affine product argument

For one construction, fix one group and treat all its $Q_b$ as independent variables. Fix the other group equal and keep all $P_b$ fixed. The construction is a sign Hadamard for **every** assignment of the variables. To see why, take a reference point where every $Q_b$ differs from its partner. Varying any two variables freely still leaves $B-2$ different pairs. This is enough for $B\ge4$. For $B=3$ use the argument below instead.

In detail, a scalar orthogonality identity after subtraction of the target is a sum of functions involving at most two of the variables $Q_b$. When $B=3$, for two selected $Q$ variables we may also choose their partners to avoid either of two prescribed values and set the last pair unequal. Their mixed second difference therefore vanishes. The mixed second difference is independent of the partners, because each product of entries involving both selected variables uses neither partner. Thus with any fixed partners the identity is a sum of single-variable terms and a constant. Varying one variable while keeping the other two different from their partners makes its term constant. The resulting constant is zero. For $B\ge4$ the expansion about the all-different reference through mixed second differences already proves the assertion.

Consider the linear contribution of one variable
$$
             \Phi(X)=\sum_{i,j=1}^t X_{ij}C_{ij}.
$$
For real $z\in\mathbb R^d$ the Gram matrix of the $C_{ij}z$ is
$$
                 G(z)=P(z)\otimes I_t+I_t\otimes Q(z)+E(z).
$$
Here $P,Q$ are symmetric with zero diagonal, $E$ is diagonal, and these letters now denote Gram factors. Their entries are quadratic polynomials in $z$. This is the [affine Gram identity](../hs-transcripts/affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns). Put $r=\max_z\operatorname{rank}G(z)$ for this variable. The $r$ sum to at most $d$ over one group, since at generic $z$ the output spans for the variables are mutually orthogonal. They sum to at most $2d$ over both groups.

We will prescribe $O(r/t)$ integer directions of polynomial magnitude on the rows and columns of the private table, and at most $7r$ forbidden private cells. If signed indicators $x,y$ avoid those cells in the rectangle of their supports and annihilate the respective directions, then
$$
                      \operatorname{rank}\Phi(xy^\top)\le 2r/t.       \tag{1}
$$

For $P$ let $k$ be the largest rank of any submatrix with disjoint row and column sets over all $z$. Then $kt\le r$. Fix disjoint $I,J$ of size $k$ whose corresponding determinant is not the zero polynomial. On the open set where this minor is invertible put
$$
       L=P[:,J]P[I,J]^{-1}P[I,:].
$$
Use zero if $k=0$. By [the disjoint minor calculation](../hs-transcripts/affine-lift.md#extracting-the-bounded-product-directions), outside $I\cup J$ the off-diagonal entries of $L$ agree with those of $P$. Replacing rows $J$ and columns $I$ of $L$ by those of $P$ gives $P'$ of rank at most $3k$ agreeing off the diagonal everywhere. Likewise construct $Q'$ with $k'\le r/t$. The diagonal
$$
            E'=G-P'\otimes I_t-I_t\otimes Q'
$$
has rank at most $7r$. Thus at most $7r$ of its diagonal rational functions are nonzero as functions. Forbid these cells. Indeed all nonzero rational functions in a finite list are nonzero simultaneously at a generic point.

Choose an integer $z_0$ with both minors invertible and entries between zero and $4t+1$. The determinant product has degree at most $2k+2k'\le4t$, so such a point exists by repeated univariate interpolation. Require $x$ to vanish on $I\cup J$ and be orthogonal to the rows $P(z_0)[I\cup J,:]$. These are at most $4k$ directions, including the coordinate restrictions. Use the corresponding directions for $y$ from $Q$. Their coefficients have polynomial magnitude by the one-cell hypothesis, the bound on $z_0$ and polynomial $d$.

For any real direction $h$ restrict $z$ to $z_0+s h$ near $s=0$. On $x$ the repaired quadratic form is
$$
                x^\top P'(z)x=x^\top P(z)[:,J]\ P(z)[I,J]^{-1}\ P(z)[I,:]x.
$$
Both outside factors vanish at $s=0$. Impose on $h$ the vanishing of the first derivative of the left outside factor, at most $k$ **linear** equations. Then the entire expression is $O(s^3)$. Similarly impose at most $k'$ linear equations for $Q'$ and $y$. Avoiding the forbidden cells now gives
$$
 \|\Phi(xy^\top)(z_0+s h)\|^2
    =\|y\|^2x^\top P'(z)x+\|x\|^2 y^\top Q'(z)y=O(s^3).
$$
The left side is a quadratic polynomial in $s$, so its quadratic coefficient vanishes. Thus $\Phi(xy^\top)h=0$ on a subspace of codimension at most $k+k'$. This proves (1). The extra differentiation is what turns a product collision into a rank bound.

## Many independent minimum switches

Sum $r$ for each private variable over the list and add the number of listed observations touching that variable. In either group this total summed over variables is $O(Bt^{1+\sigma})$. Keep the $\lceil B/2\rceil$ least expensive variables of each group. Each costs $O(t^{1+\sigma})$. Collect all of its forbidden cells, including observations, and directions over the list. There are $O(t^{1+\sigma})$ cells and $O(t^\sigma)$ directions. A listed raw read of a constructed cell translates to at most one private cell.

For each kept variable choose $w$ the largest power of two at most $\sqrt t$. The $4w$ least obstructed rows touch at most $O(w t^\sigma)=o(t)$ forbidden columns, leaving at least $4t/w$ available columns. On these two sets select signed indicators of weights $w,t/w$ annihilating their respective directions. Here is [the elementary subset argument](../hs-actions/mixed.md#a-minimum-switch-surviving-the-list). For either weight $v$ on $a\ge4v$ available positions, color the $(v-1)$-subsets by all their direction sums. There are $\exp(O(t^\sigma\ln t))<3^{v/2}$ colors. If no two subsets of a color meet in $v/2-1$ places, then $\binom{|X\cap Y|}{v/2-1}$ modulo two gives the identity matrix there by binary expansion of the binomial polynomial. It factors through containment of $(v/2-1)$-sets. Thus the color has size at most $\binom a{v/2-1}$, contradicting the ratio of binomial counts. Subtract the two indicators to get the required signed word.

In the raw Walsh product $W_w\otimes W_{t/w}$ the rows $(i,0)$ and columns $(0,j)$ form a positive rectangle of area $t$. Negating it preserves row orthogonality by summation over $j$. Permute and sign the axes to give the rectangle its chosen support and values $xy^\top$. Take this baseline as $P_b$ and allow $Q_b$ either choice. Keep the other pairs equal. The change in one constructed table is $-2\Phi(xy^\top)$, independent of the other choices. By (1), even intersecting the kernels of **all** these changes loses at most
$$
                         \sum_{\rm kept} 2r/t\le4d/t
$$
dimensions for this construction. Turn on every kept switch of just the first group, or of just the second. The two inputs have opposite promises and preserve the observations.

## Paying for a single witness

For one flat input restrict $v$ so its publicly signed version belongs to that common kernel. For a bank of $m=\operatorname{polylog}(d)$ flat inputs at the [initial layout](bank.md#the-flat-bank-really-reaches-this-call), or normalized diffuse inputs of peak at most $4/\sqrt d$ at the [same full-support trial](blind.md#inputs-and-the-initial-call), impose the restriction on $\operatorname{diag}(V_l)v$ for each **actual rounded multiplier** $V_l$. Take the public bank size a power of two as there. This costs at most $4md/t=o(d)$ dimensions. The residual is scalar, the offsets vanish and all other main measurements are public.

Write $\Pi$ for the orthogonal projection onto the resulting subspace. Set $v=\sqrt2 a\Pi g$ with standard Gaussian $g$ and $a^2=s_0/(MW_N)$. Then $\|v\|^2\ge da^2$ with probability tending to one by the rank bound, enough for the packet with the free vector zero. Every test signal is now **identical** on both extensions. Its variance is at most $2a^2$, so all tests fit by the same union bound as in the [flat trial](marginals.md#a-common-transcript-of-counts). The input and residual variances are at most $2a^2\max(1,f^2)$, so the same tail bound holds at any common promised bin for one flat input. On the stated banks the bin containing $2\mu$ has $|f|\le5/8$ and always qualifies. Thus one draw works. Copy the common main bits with common gray choices and clear every tiny internal bit. Different internal signal values do not matter at this scaling.

For dyadic $B$ the elementary lift $(W_B\otimes I_t)\operatorname{diag}(A_b)$ changes by rank at most one per switched private table. The proof permits overlapping public wirings with no visible private block partition. The result addresses the original proposal to **force** the comparison, even by a nonlinear function of all flags. It does not cover a general nonlinear encoding, a family chosen adaptively using further private probes, or a comparison on later scored states. In particular constructing the flags in the first place may take informative probes.

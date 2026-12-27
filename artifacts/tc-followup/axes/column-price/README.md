# Pricing many singular values with a pairwise test

For a weight used twice, the cost of assigning each reducing plane to one of its two uses gives an attainable polygon. Could mixing the planes beat it? Here is a finite test ruling this out **at every budget**, with no bound on the number of distinct singular values, angles or slopes. It also identifies the points on the polygon that need randomization. The test uses the two output Grams alone.

[Model and question](../../plans/weighted-planes.md) · [Threshold argument](../../plans/column-price.md) · [Earlier two-group bound](../../reviews/dual-price/matching.md) and [its check](../../reviews/match-price/review.md) · [Rational replay](certificate.py)

## What to check

Let the two target products have singular values $a_i,b_i>0$ along unit left singular vectors $u_i,v_i$. Assume the pairs span mutually orthogonal planes, with no further active directions. Sign for $u_i^\top v_i=c_i\in(0,1)$, and put $s_i=\sqrt{1-c_i^2}$, $w_i=c_i+s_i-1$. The planes may have different ordinary angles including complementary ones. Verify the decomposition by checking the two spectral expansions and $U^\top V=\operatorname{diag}(c_i)$ for the frames of directions. Repeated eigenspaces allow a choice of these frames.

Put $\alpha=\min_i a_i$, $\beta=\min_i b_i$. Require that **on each plane at least one of the two amplitudes is at its own minimum**, so $a_i=\alpha$ or $b_i=\beta$. This includes one flat product against a multilevel spectrum. For a quick sufficient test impose the following on each list separately. For two different levels $A>B$ and any planes at them require
$$
               2B w_A\ \ge\ (A+B)w_B .                                \tag{1}
$$
Subscripts indicate the charges of the chosen planes. There is no ordering condition within a level. The exact scalar test below can be easier to meet. In particular, if no plane has both amplitudes minimal and the smallest above-minimum value in **each nonconstant list** is at least $(1+\sqrt2)$ times its minimum, check (1) only *among the above-minimum levels*. The two products may have arbitrarily many of those levels.

Use [the free-axis ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula). The targets $C_i=AB_i$ are contractions, $A$ is $m$ by $k$, and the input widths are $n_1,n_2$. One orthogonal output map, private orthogonal input maps and an invertible inner change are free. Round all entries in range to adjacent members of $\{-1,0,1\}$ with prescribed scalar means, one weight draw, and correct product means **given each mode**. Arbitrary coupling is allowed under these assumptions.

## The price

Write $E_i$ for the expected squared Frobenius error above the individual floor $\|C_i\|_*-\|C_i\|_F^2$. Use $(E_2,E_1)$ in this order.

1. A ceiling below the second floor is infeasible. Subtract that floor from every feasible ceiling.
2. Start at $(0,\sum_i a_iw_i)$. In descending $a_i/b_i$ order add $(b_iw_i,-a_iw_i)$ once per plane. At the ceiling interpolate between neighboring points and continue at height zero after the end. Add the first floor to the height.
3. On the declining part deterministic transformations attain exactly the whole-plane points, allowing any subset within the current ratio tie. Strictly between such points there is a positive gap to the best deterministic price. The formula here is for conditional mixtures. It does not give that larger deterministic price.

At a vertex use output axes aligned with one task on each plane and isolate the directions on separate private columns. The [partial-identity construction](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) lifts these axes through $A$ at its original inner width. Complete inside the shared image first, with sufficient finite kernel scaling to keep private centers in range. The common weight is deterministic, and each nonzero column of the oriented target product has absolute sum its singular scale times one or $1+w_i$. Private kernel rows can be nonzero and have no effect on the product. Adjacent rounding attains the stated error. A supplied bit mixes adjacent assignments, giving an expected ceiling which can be exceeded in an individual realization. Charge $2k(m+n_1+n_2)$ scalar bits even for deterministic fields. Table design, computing the transforms, forming the Grams and finding or verifying the decomposition are separate work. After the spectra and pairing are given, (1) takes at most quadratically many comparisons, the full test at most cubically many, and the polygon one sort. No speedup for a deployed matrix product is claimed.

## One switch

A price $\lambda>0$ on the second error asks for the lower bound
$$
           E_1+\lambda E_2\ \ge\ \sum_i \min(a_i,\lambda b_i)w_i.         \tag{2}
$$
It suffices to prove it at each distinct switch $\lambda=a_i/b_i$. It interpolates between them, includes zero by nonnegativity and has a constant right side past the last switch. Integer outputs of correct means have second moments at least the absolute values of those means. Thus it suffices to bound the two entrywise excesses $e(X)=\|X\|_{1,e}-\|X\|_*$ of the oriented targets. Absorb prices by homogeneity. None of the auxiliary spectral scalings change the physical grid.

If $\lambda\beta\ge\alpha$, divide the two priced lists by $\lambda\beta$, writing $d_i=a_i/(\lambda\beta)$, $h_i=b_i/\beta$. Otherwise exchange the roles and divide by $\alpha$, so $d_i=\lambda b_i/\alpha$, $h_i=a_i/\alpha$. In either case $h_i\ge1$ and $\min(d_i,h_i)=\min(d_i,1)$. Call the resulting matrices
$$
                   M=U\operatorname{diag}(d)R^\top,\qquad
                   N=V\operatorname{diag}(h)S^\top,
$$
renaming the frames if exchanged. Both private frames have orthonormal columns. Put $P=VV^\top$ and $D(P)=\sum_j\sqrt{P_{jj}}-\operatorname{rank}P$. The row-length bound gives $e(N)\ge D(P)$. For a row with $p=P_{jj}>0$ its length is at least $\sum_i h_i V_{ji}^2/\sqrt p$ by Cauchy. Subtract its contribution $\sum_i h_i V_{ji}^2$ to the nuclear norm and use $h_i\ge1$. Zero rows do not matter.

We will prove
$$
                      e(M)+D(P)\ge\sum_i \min(d_i,1)w_i .                \tag{3}
$$

### Paying only the excess above one in a dual matrix

Put $Z_i=(u_i-c_i v_i)/s_i$. These are orthonormal in the complement of $P$. Define $G=(V+Z)R^\top$ and $\delta_k=\sum_j(|G_{jk}|-1)_+$. By orthogonality $\|G\|_{\rm op}=\sqrt2$. Its entries of magnitude strictly above one occupy distinct rows and columns. The [matching proof](../../reviews/dual-price/matching.md#a-dual-bound-for-one-projection) gives
$$
                \sum_k\delta_k\le F(P,P_J)\le D(P),                      \tag{4}
$$
where $J$ is the set of their rows and $P_J$ the coordinate projection there. Indeed pairing $G$ with their signed mask and subtracting $|J|$ gives the left side. The two parts of $G$ along $P,I-P$ are contractions. The projected nuclear norms of the mask are the sums of cosines and sines of its angles with $P$, with unit padding. The same two-block split on the rows of $V$ gives the last inequality.

For column $k$ of $M$ write $x=M e_k$, $g=G e_k$, $z_i=R_{ki}^2$, $L=\|x\|_2=(\sum z_i d_i^2)^{1/2}$ and $A_0=\sum z_i d_i$. Pad the $z_i$ to a probability vector by an extra zero amplitude and zero charge. Then
$$
                   \langle g,x\rangle=\sum_i z_i d_i(1+w_i).
$$
If $L\le1$, $\|x\|_1+\delta_k\ge\langle g,x\rangle$. If $L>1$, apply the same inequality to $x/L$, and use $\|x\|_1\ge L$ on the rest. This gives
$$
                   \|x\|_1+\delta_k\ge L-1+\langle g,x\rangle/L .
$$
Both estimates will imply
$$
                   \|x\|_1+\delta_k\ge A_0+\sum_i z_i\min(1,d_i)w_i       \tag{5}
$$
provided that for $L>1$
$$
             (L-1)(L-A_0)+\sum_i z_i w_i(d_i-L\min(1,d_i))\ge0.           \tag{6}
$$
Summing (5) and using (4) proves (3) since the squares on each private singular direction sum to one.

### The exact scalar test

Fix $L>1$. The left side of (6) is affine in the probabilities, with only their sum and second moment prescribed. An extreme point has at most two positive weights, since three columns of the two equations are dependent. In the one-level case (6) is equality. For levels $a>L>b\ge0$, the mass on $a$ is $(L^2-b^2)/(a^2-b^2)$. Multiply (6) by $(a^2-b^2)/[(a-L)(L-b)]$ to obtain
$$
 (L-1)(a-b)+w_a(L+b)-w_b(a+L)
 \begin{cases}
   1& b\ge1,\\
   b(L-1)/(L-b)& b<1 .
 \end{cases}                                                          \tag{7}
$$
Thus at each switch check every pair $a>1,\ a>b$ in the $d$ list with its extra zero. Require (7) nonnegative for $\max(1,b)<L<a$. Clearing $L-b$ in the second case leaves at most a quadratic. Check the endpoints by continuity and the minimum at any interior vertex. This condition is necessary and sufficient for the **scalar step** for all private row mixtures. For the deterministic contact assertion require strict positivity throughout each open interval. A zero endpoint is allowed.

For (1), the multiplier of $w_b(a+L)$ is at most one and $(a+L)/(b+L)\le(a+b)/(2b)$ for $b>0$. This gives strict positivity from the first term. If $b\le\sqrt2-1$, then
$$
     \frac{w_b b(a+L)}{L-b}\le\frac{(\sqrt2-1)b(a+1)}{1-b}\le a-b.
$$
The ratio $(a+L)/(L-b)$ decreases in $L$ and $L>1$. For the last inequality use $(a-b)/(a+1)\ge(1-b)/2$ and $2(\sqrt2-1)b\le(1-b)^2$. Thus the first term alone pays for the negative part, and strictness follows from $w_a>0$. The padded zero also passes. When no plane is minimal on both sides, every switch divides one original list by one of its above-minimum levels. This proves the relaxed quick test in the introduction.

### Which points need a mode bit?

Use the strict test. Equality at a switch forces (5) column by column, equality throughout (4) and $e(N)=D(P)$. As in the [two-group contact proof](../../reviews/dual-price/matching.md#equality-at-a-switch), $N$ must have at most one nonzero per row. Its normalized nonzero columns form a disjoint singular frame. A column using more than one coordinate has scale one. Splitting each column on $J$ and its complement preserves orthogonality in each block. Equality of the row sum and nuclear norm on each block requires at most one entry per column there. Thus the tilted columns each use exactly two axes, one from $J$.

If $L>1$, strictness in (7) forces a single amplitude on the support of $z$, including padding. Indeed a nontrivial mixture with second moment $L^2$ uses some mass above and below $L$, so a convex decomposition must put positive weight on a two-level extreme point. Also $\|x\|_1=L$ is necessary. Thus $x$ is axial and its column right axis is a unit singular vector at $d_i=L$. Its unique magnitude is $L$, and the corresponding entry of $G$ has magnitude $\sum z_i(1+w_i)>1$. If $L\le1$ and $\delta_k>0$, equality requires a magnitude one in $x$ and therefore $L=1$. No $d_i>1$ with positive weight is then possible by the first estimate for (5), since $w_i>0$. The same singular-vector conclusion follows. In particular every $d_i>1$ direction is accounted for by the columns of length above one.

For each exceptional row $j\in J$ let $v=U^\top e_j$, a unit vector supported at the corresponding single scale. Here $R^\top e_k=\pm v$. Then
$$
  |G_{jk}|=\sum_i v_i^2(c_i+s_i)\le\sqrt{p_j}+\sqrt{1-p_j},
       \qquad p_j=\sum_i v_i^2 c_i^2 .
$$
Every $p_j$ here is strictly between zero and one. Hence these rows meet exactly the two-entry columns of $N$. The right sides minus one sum to $D(P)$ so equality is necessary in each. Strict concavity forces one cosine on the support of $v$. Now $Pe_j/\sqrt{p_j}=Vv$ is the corresponding normalized column up to sign. It has scale one for $N$. The vectors $v$ for distinct exceptional rows are orthogonal, and each lies in a single common group of the cosine and both scales. They therefore spend exactly the charges of a subset of actual plane indices with $d_i\ge1,\ h_i=1$, including every $d_i>1$.

When $D(P)=0$ the same conclusion holds with an empty subset, as no $L>1$ is possible. This identifies the cost split at contact and gives precisely the claimed assignments after undoing any exchange. Compactness of the orthogonal axes also precludes a deterministic sequence approaching the polygon elsewhere. Equality of the positive supporting cost would force both entrywise lower bounds to be attained in the limit.

## A worked example

Take $m=k=16$, $A=I_{16}$, $n_1=n_2=8$. Use the first coordinate direction on each plane for task one and the vector $(c_i,s_i)$ for task two. Set
$$
 a=(1,1,4/5,3/5,1/5,1/5,1/5,1/5),\qquad b=\operatorname{reverse}(a).
$$
Use $(c_i,s_i)=(3,4)/5,(4,3)/5,(12,5)/13,(7,24)/25$ on the first four planes. Reverse the list and exchange the components on the other four. The corresponding first four charges are $2/5,2/5,4/13,6/25$. The above-minimum levels satisfy (1) and the smallest is three times the minimum.

Each individual floor is $26/25$. The scalar packet has 1,024 bits. With the supplied mode bit the excess vertices in units of $1/1625$ are
$$
 (0,2372),\ (260,1072),\ (360,672),\ (438,438),\
 (672,360),\ (1072,260),\ (2372,0).
$$
The switching prices are $5,4,3,1/3,1/4,1/5$. The price at second excess $1/25$ is first excess $2047/1625$. It uses the first and second vertices with probabilities $3/4,1/4$. The only deterministic second spends on that face are $0,2/25,4/25$. The [replay](check.txt) enumerates the 256 whole-plane assignments at every switch. Excluding all other fixed axes uses the proof.

**Just beyond the test.** Take a flat partner and three priced levels $(r,1,1/4)$ at the middle switch with charges $(4/13,6/25,2/5)$. Realize these with the cosine-sine pairs above and divide both lists by two for physical amplitudes. At $r=61/39$ the closest inequality in (1) on the upper two is equality. Test (7) passes including the third level. Increase $r$ by $1/1000$. At $L=10001/10000$ the mixture on the upper two levels in (6) now has negative margin. This defeats the scalar step. It provides no cheaper joint policy. Can relationships between different private columns fill this deficit for arbitrary spectra?

**Correction.** The [first version](first.md) incorrectly bounded $a+L$ from above by $a+1$ after (7). For $a=2,b=2/5,L=3/2,w_b=2/5$ its left side $14/25$ exceeds $6(\sqrt2-1)/5$. Retaining the denominator $L-b$ gives the monotone ratio above. The conditions and the replay are unchanged.

## Replay

Run from the repository root with Python 3.11 and assertions. The program uses rational data in both examples. The proof uses exact real comparisons. Near thresholds, rounded estimates of singular values or angles alone do not certify the tests.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/column-price
python3.11 -B "$p/certificate.py" | cmp - "$p/check.txt"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~

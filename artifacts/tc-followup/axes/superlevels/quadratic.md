# A support test without a rank bound

Use [the weighted target](../../plans/weighted-planes.md). In each plane independently let $a$ denote the larger objective-weighted scale and $b$ the smaller, with $b>0$. Put $c=\cos\alpha$, $s=\sin\alpha$, $w=c+s-1$, $t=\tan(\alpha/4)$ and

$$
 r=\frac{1+t^2}{1+t},\qquad
 \rho=r+(1-r)\min\left(1,\frac{a/b-1}{s}\right).
$$

For $0<\alpha<\pi/2$ in each plane, the two entrywise excesses satisfy

$$
 e(M)+e(T)\ge\sum_i b_i^{\rm smaller}w_i\rho_i .
$$

In particular this proves the full support inequality at prices with $a/b\ge 1+s$ on every plane. In general it gives at least $2(\sqrt2-1)$ times the target since $r$ decreases on $[0,\sqrt2-1]$. Zero contributions can be omitted. This partial result is provisional pending independent review.

## Reducing to the unit circle

For each common output coordinate project its axis onto every reducing plane. The squared lengths $p_i$ sum to at most one. On each nonzero projection write the normalized coordinates as $(x_i,y_i)$ with the larger-scale line first and the smaller-scale line $(c_i,s_i)$. The Euclidean length of each output row is the root of a sum of squares of the corresponding signed amplitudes times $\sqrt{p_i}$. By Cauchy, the two row lengths together dominate

$$
 \sum_i p_i\left(a_i |x_i|+b_i |c_i x_i+s_i y_i|\right),
$$

where the larger scale can belong to either task. Replacing each scalar expression by a smaller quadratic form on the unit circle and summing over the output coordinates yields the sum of its traces. This uses the identity resolution by the projected coordinate axes. Entrywise norms dominate row lengths.

## Two scalar forms

Divide by $b$ and write $A=a/b$. For $A\ge 1+s$ the form

$$
 q(x,y)=(A+c)x^2+sxy+sy^2
$$

has trace $A+1+w$ and lies below $A|x|+|cx+sy|$. By sign symmetry assume $x\ge0$. When $cx+sy\ge0$, the difference is

$$
 (1-x)\big[(A+c-s)x+sy-s\big].
$$

For $y\ge0$ this is nonnegative by $x+y\ge1$ and $A+c-s\ge s$. For $y<0$ one has $x\ge s$ and $y\ge-c$, which suffice. When $cx+sy<0$, $0\le x<s$ and $y=-\sqrt{1-x^2}$. At $x=0$ there is equality. Otherwise set $z=x/(1-y)$. Dividing the difference by $x(1-x)$ gives

$$
 A-\left(\frac{1+z}{1-z}\right)^2(c-s+sz).
$$

The subtracted term is increasing wherever positive and at $z=s/(1+c)$ equals $1+s$, proving the claim.

For $A=1$ rotate to the bisector coordinates $(X,Y)$, in which the two absolute values sum to $2\max(C|X|,S|Y|)$ with $C=\cos(\alpha/2)$ and $S=\sin(\alpha/2)$. A lower form is

$$
 2C X^2+2S(1-S)Y^2/C .
$$

Indeed as a function of $X^2$ the sum is concave separately on $[0,S^2]$ and $[S^2,1]$. The form agrees at $S^2$ and $1$ and lies below at zero. Its trace is $2+rw$ by the half-angle formulas. Linear interpolation of the two forms between $A=1$ and $A=1+s$ proves the stated bound.

## Limits of the test

For any quadratic minorant to give the full trace $A+1+w$, it must agree at both coordinate axes. Its angular derivative at $(1,0)$ is then $s$, so it must equal $q$. Testing $(s,-c)$ forces $A\ge1+s$. Thus the threshold is exact for these individual plane tests. At $A=1$ the lower form is best in trace. Reflection in the bisector permits a diagonal form, and the trace is twice its value at $X^2=1/2$, between the two contact points $S^2$ and $1$.

For example use $c=7/25$, $s=24/25$, so $C=4/5$, $S=3/5$ and $r=5/6$. At $A=1$ the best trace is $11/5$, below $2+w=56/25$. At $A=49/25$ the first form gives the full trace. The [two-plane theorem](README.md) recovers the full price even at a tie. The loss here comes from treating the projections of each axis one plane at a time.

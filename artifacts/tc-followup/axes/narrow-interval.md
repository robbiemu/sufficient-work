# The exact width-two threshold on a nonzero angular interval

Keep the [width-two contract and notation](narrow-lines.md). For every $0<\rho\le1/100$, not just in the limit, the endpoint of simultaneous attainment can be computed from **two scalar equations**. The same endpoint applies to any finite mode count of at least two. The exact condition on the common length is $d\le d_{\max}(\rho)$ with equality included.

Let $z_0=(\sqrt7-1)/2$, $h_0=z_0^2=2d_*$, $\sigma=\sqrt{1-\rho^2}$. For $0<z<1$, set $l=1-z$ and
$$
 G(z,h)=\frac{\sigma h}{z}+2h-3+z-\frac{\rho^2}{l}
              -\frac{\rho^2 z(1-h)^2}{l^2\sigma h}.                     \tag{44}
$$
There is a unique pair $0.82<z<0.84,\ h_0<h<0.681$ solving
$$
             G(z,h)=0,\qquad G_z(z,h)=0.
$$
**The endpoint is $d_{\max}(\rho)=h/2$.** It is strictly higher than $d_*$ on this interval. At $\rho=0$ the endpoint is one, because the same left axes work for the two perpendicular lines. All finite decimals in the proof are exact rationals.

## Necessity

It suffices to consider $d\ge d_*$. In a mode as in (40) of [the limiting proof](narrow-lines.md#why-one-mode-must-do-a-large-amount-of-work), use $h$ for its success probability, with $h\ge2d\ge h_0$. In particular $d\sigma>1/3$ so the sign reduction applies. Use $x_i,y_i,p_i,t$ from (41) and (42). Write $p=(h/2+\xi,h/2-\xi)^\top$, $J(y_1,y_2)^\top=(y_2,-y_1)^\top$. Before taking absolute bounds in (42), the two pointwise inequalities give, coordinate by coordinate,
$$
      p+(1/t-1)y+(\sigma t-1)x+\rho Jy\le (1-h)\mathbf1.            \tag{45}
$$
We have $p\le x,y\le\mathbf1$ and $x^\top y=d$. Put $z=\min(t,1/t)$.

### Locating every possible improvement

Multiply (45) by $p$ and sum. Replacing $\sigma$ by one on the left and dropping the skew term costs at most $h\Delta$, where
$$
  \Delta=(1-\sigma)(1+\rho)/\sigma+\rho\,p_2(1-p_1)/h .
$$
Indeed $t x_i\le(1+\rho)/\sigma$ and $-p^\top Jy\le p_2(1-p_1)$. Lower bound the positive coefficient term using $p_i$ and the negative coefficient term using $x^\top y=d\le h/2$. This gives
$$
   \frac{h^2/2+2\xi^2}{z}-(1-z)h/2\le h(1-h+\Delta),
$$
or equivalently
$$
   (z-z_0)^2+(1+2z)(h-h_0)+4\xi^2/h\le2z\Delta.                     \tag{46}
$$
Use $\sigma>0.99994$. First $\Delta\le0.0101$, so $h<0.684$, $|\xi|<0.059$, $0.279<p_i<0.402$. These bounds imply $\Delta<0.0044$. A second use of (46) gives
$$
        0.72<z<0.92,\qquad h_0\le h<0.681,\qquad 0.299<p_i<0.38 .    \tag{47}
$$

### Keeping the skew term

Suppose first $t=z$. Multiply (45) by $y$. The skew term cancels, so
$$
      (1-\sigma z)d \ \ge\
      \sum_i y_i\big[p_i+(1/z-1)y_i-(1-h)\big].
$$
Each summand is increasing for $y_i\ge p_i$, since $(2/z-1)p_i>1-h$ by (47). Replacing $y_i$ by $p_i$ and using $\sum p_i^2\ge h^2/2$ gives
$$
                h/z+2h-3+\sigma z\le0 .
$$
This implies $G(z,h)<0$ since $(1-\sigma)(z-h/z)<\rho^2/l$.

In the other case $t=1/z$ write $c=\sigma/z-1>0$. Equation (45) is
$$
       (l I-\rho J)y\ge p+c x-(1-h)\mathbf1.
$$
Both entries of $(l I-\rho J)x$ are positive by (47). Multiply by this vector and sum. Since $J^\top=-J$ and $J^\top J=I$,
$$
       (l^2+\rho^2)d
        \ge ((l I-\rho J)x)^\top(p+c x-(1-h)\mathbf1).
$$
The right side is increasing in each $x_i\ge p_i$. In fact, the term in $(Jx)^\top x$ vanishes and each partial derivative is at least
$$
       l\big[(1+2c)p_i-(1-h)\big]-\rho|p_{3-i}-(1-h)|>0
$$
by (47). Set $x=p$ to obtain the lower bound
$$
       l\Big[\frac{\sigma}{z}(h^2/2+2\xi^2)-h(1-h)\Big]
                    -2\rho(1-h)\xi .
$$
Minimizing this quadratic in $\xi$ sets
$$
                    \xi=\frac{\rho(1-h)z}{2l\sigma}.                   \tag{48}
$$
Using $d\le h/2$ gives exactly $G(z,h)\le0$. Thus **both** orientations are covered by this one necessary test.

## The unique scalar threshold

On the rectangle in (47) compare (44) with $G_0=h/z+2h-3+z$. Since $(1-h)^2/(\sigma h)<0.155$,
$$
        0<G_0-G<0.0036 .
$$
At $h=h_0$, $G_0=(z-z_0)^2/z$. Hence every feasible $z$ at $h\ge h_0$ is in $[0.76,0.89]$. For fixed $z$ the function $G$ increases strictly with $h$ there, with derivative at least two. Its minimum on this fixed $z$ interval is negative at $h_0$ and positive at $0.681$. For $h_0\le h\le0.681$ write $a=(1-h)^2/(\sigma h)$. Differentiation gives
$$
   G_z=1-\sigma h/z^2-\rho^2/l^2-a\rho^2(1+z)/l^3,\qquad
   G_{zz}=2\sigma h/z^3-2\rho^2/l^3-a\rho^2(4/l^3+6z/l^4).
$$
On $[0.76,0.89]$ the last expression is positive, using $l\ge0.11$ and $a<0.155$. The derivative is negative at $0.82$ and positive at $0.84$. This proves the asserted unique solution $(z,h)$ and excludes all higher success probabilities. Equivalently one can use two nested monotone bisections. For algebraic $\rho$ the equalities and isolating rectangle give an exact algebraic description.

## Construction with two modes

Take that solution, $t=1/z$, $d=h/2$ and $\xi$ in (48). Set
$$
                 x=p,\qquad
     y=(lI-\rho J)^{-1}\big[(\sigma/z)p-(1-h)\mathbf1\big] .          \tag{49}
$$
Undoing the quadratic calculation at equality gives $x^\top y=h/2$. Use (41) for the centers. They have the intended product since $x^\top y=d$, and solve (45) with equality. We now verify the signs, range and realizability by an actual coupling.

We have $0<\xi<0.009$, using $l>0.16$, $z<0.84$. Write $D=y_1-y_2$ and $\bar y=(y_1+y_2)/2=1/2-\xi D/h$. Subtract the two equations of (49) to get
$$
         D=\frac{\rho(1-h)}{l^2}+\frac{2\rho}{l}\bar y .
$$
After substituting for $\bar y$ this gives $0<D<0.19$. Hence $0.402<y_i<0.595$, and $p_i<y_i<h$. In particular
$$
     0<R:=y_1+y_2-h<0.323,\qquad z y_i>R .
$$
The inactive input magnitudes $v_i=\sigma p_i/z+\rho(Jy)_i$ on the **opposite** channel are positive. They satisfy
$$
               z y_i+v_i=1-h+y_i                                 \tag{50}
$$
by equality in (45). Thus $v_i=1-h+l y_i<1$. All other entries are in range as well.

Use the binary magnitudes from the limiting proof. The active pair consists of first-row weight entries $A_i$ and first-column input entries $F_i$, signed positively. Inactive entries $J_i,K_i$ refer to the second row and second input on channel $3-i$. Their signs are those of (41), with opposite signs across each row or column. The subscripted $J_i$ are binary entries distinct from the operator $J$.

* Choose success at $i$ with probability $p_i$, and failure with probability $1-h$. On success set $A_i=1,A_{3-i}=0,F_i=1$. On a subevent of absolute mass $y_{3-i}-p_{3-i}$ set $F_{3-i}=1$ too. On the remaining mass $h-y_{3-i}$ set $F_{3-i}=0$. On failure use $A=F=0$.
* When both $F_i$ are one, set both $J_i$ to one and both $K_i$ to zero. This happens with probability $R$. The active input cancels on the second row.
* On success with only $F_i=1$, set $J_{3-i}=K_{3-i}=0$ and choose exactly one of $J_i,K_i$ to be one. On failure make such a choice for each $i$. Across these eligible events choose $J_i$ with probability
$$
            \frac{z y_i-R}{1-h+y_i-R}
$$
and $K_i$ otherwise. The denominator is the eligible mass $1-h+(h-y_{3-i})$. Equation (50) and the strict bounds above put the fraction in $[0,1]$.

This gives $\mathbb E J_i=z y_i$ and $\mathbb E K_i=v_i$. The active means are $p_i,y_i$ as prescribed. The decoded product is exactly (40). In particular the choices on failure do not create an inactive product because $J_i K_i=0$ for both indices. Swap the active task in the other mode and use equal probabilities. This attains both floors. Thinning gives every smaller length.

## Verification and limits

Only a scalar root solve, construction of the real tables, and a fixed finite set of joint outcomes are needed for the threshold. The 17-bit payload and uncharged real axes are as in the [original contract](narrow-lines.md#contract-and-exact-statement). Real-valued probabilities, observation of both factors and correct means averaged over modes are essential assumptions. The result decides attainment on the stated interval. It does not price the frontier above the individual floors or settle the rest of [OP4](https://arxiv.org/html/2609.05641v1#S10).

[Exact inequality and interval checks](narrow_interval.py) · [Transcript](narrow_interval.txt)

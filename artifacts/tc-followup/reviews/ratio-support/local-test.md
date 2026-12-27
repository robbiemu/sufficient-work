# When the mixed row inequality holds

Additional deduction from the [review](review.md), for independent checking. Use the notation of [the price proof](../../axes/ratio-support/README.md#mixing-the-tied-group-with-one-other-plane). Fix the tied cosine $0<c<1$ and require (5) for every direction in the tied group, every $p\in[0,1]$ and **every** other plane with arbitrary $0<c'<1$ and $a\ge Rb>0$, in either task order. Take $R>3$ and put
$$
 r=1/R,\qquad u=\frac{c}{1+s}=\frac{1+c-s}{A},\qquad
 B(y)=\frac{(1-r/y)^2}{2(1+r^2/y)}.
$$
Then the exact condition for this uniform version of (5) is
$$
                         c>r,\qquad B(c)\ge u.                     \tag{L}
$$
The same test suffices at each switch for the support, polygon and contact conclusions. Necessity here concerns only this particular row bound with the given $Q,W$. Failure can involve an angle $c'$ outside a prescribed list and says nothing decisive about the summed support.

For fixed $R$, it suffices to test the ends of a cosine interval. Indeed (L) is equivalent to
$$
 c-r\ \ge\ \sqrt{2}\,c\sqrt{c+r^2}/\sqrt{1+s}.
$$
Both $c\sqrt{c+r^2}$ and $(1+s)^{-1/2}$ are positive increasing convex, so their product is convex. The first factor has second derivative $(3c+4r^2)/(4(c+r^2)^{3/2})$. The second follows by composition with the concave function $1+s$. Thus $[1/5,3/5]$ works for $R=10$, and $[1/10,71/100]$ for $R=17$. For endpoint arithmetic one can compare $s$ with $2c^2(c+r^2)/(c-r)^2-1$ by squaring when the latter is positive.

## Necessary by approaching a tied line

Use one tied plane, $\xi=\cos\theta$, $\eta=c\cos\theta+s\sin\theta$ for $\theta\downarrow0$. For small positive $\theta$ we have $z>1+c$, $t>c$. Take $p=c/t$ and $q=1-p$. Because $z^2=s^2+2(1+c)t$ here,
$$
 \frac{Q(p)-pz}{pqt}=\frac{2(1+c)(z-s)}{A(z+1+c)}\longrightarrow u.
$$
Choose $0<\delta<r$, $b=ra$, $c'=\delta/r$ and $\chi=1$. Then $(x,y)=(a,\delta a)$ and $W=x+y$. Rationalize the two square roots in (5) after subtracting $pz+qW$ and divide by $pqt$. For instance the first contributes
$$
 \frac{(\xi-a)^2}{t(\sqrt{p\xi^2+qa^2}+p\xi+qa)}.
$$
The limit of the sum is
$$
 \frac{(1-a)^2+(c-\delta a)^2/c}{2c}.
$$
At $a=c(1+\delta)/(c+\delta^2)$ this is $(1-\delta/c)^2/[2(1+\delta^2/c)]$. Letting $\delta$ approach $\min(c,r)$ proves (L), since $u>0$. In particular $c\ge4/5$ makes (5) impossible uniformly for any finite $R$, as then $u\ge1/2$.

## Sharper allowance for the tied charge

Suppose (L). It implies $c\le(1-r/c)^2$ by $u\ge c/2$, so $r\le c(1-\sqrt c)\le4/27<1/6$. Only $0<p<1$ and $z>1+c$ need a new argument. Put
$$
 \Delta=z-1-c,\quad v=1-c/\eta,\quad q_0=1-c/t,\quad g(q)=q/(4+q).
$$
Here $\eta$ is on the lighter task of the other plane. We have $0<q_0\le v<1$, $\Delta\le t-c$, $\Delta\le\eta-c$ and $t\le (1+c)/2$. We claim
$$
 \frac{Q(p)-pz}{pqt}\ \le\
 u+\min\left(g(q),\frac v4,\frac{cv}{2(1+c)(1-v)}\right).          \tag{A}
$$
At $q=q_0$ the left side is at most
$$
 \frac{2(1+c)(z-s)}{A(z+1+c)}
 =u+\frac{\Delta}{2(1+c)+\Delta}
$$
by $z^2\le s^2+2(1+c)t$. This bound holds for all $q$ by the piecewise affine argument in (3). The last fraction is bounded by $g(q_0)$ using $\Delta\le q_0t$, and by $(\eta-c)/(2(1+c))$. This gives the last two bounds in (A), and the first for $q\ge q_0$.

For $q<q_0$ put $F(q)=q(u+g(q))$. The cap subtracts $2t(q_0-q)/A$, so
$$
 \frac{Q(p)-pz}{pt}\le F(q_0)-\frac{2(q_0-q)}{pA}\le F(q).
$$
Indeed $F'(q)\le u+q_0/2\le u+(1-c)/(2(1+c))\le 2/A$, using $A\le2(1+c)$.

## Paying the allowance

Use (6) on both tasks. If $\chi\le1/(R-2)$ choose $d=3r$, $e=1$. Inequality (4) gives $dx+ey\ge W$. The increment above $pz+qW$, divided by $pqt$, is at least
$$
 \frac{1-9r^2}{\eta(\sqrt{p(1-9r^2 q)}+p)}
 \ \ge\ \frac{1-9r^2}{2-3q/2}
 \ >\ B(c)+g(q).
$$
Here $1-9r^2\ge(1-r)^2\ge2B(c)$ and $1-9r^2\ge3/4$, so the tangent slope of the middle bound at zero exceeds $1/4$. This includes unused mass.

Otherwise (4) gives $x+y-W\ge(y-rx)_+$ as in the price proof. For $y_0\ge c$ write
$$
 k(y_0)=\frac{1-r/y_0}{1+r^2/y_0},\qquad k=k(c),\qquad K=k(\eta).
$$
Then $0<k\le K<1$. Use $d=1+pj$, $e=1-pK$, with $j=rK$. This again gives $dx+ey\ge W$. Put
$$
 a_0=j+j^2/2,\quad b_0=K-K^2/2,\quad
 H=\sqrt{1-2qa_0+q^2j^2},\quad J=\sqrt{1+2qb_0+q^2K^2}.
$$
The two tied coefficients from (6) are $pH,pJ$, with $H\ge\sqrt{1-2j}$ and $J>1$. Rationalizing both remainders gives the following lower bound on the normalized increment.
$$
 \begin{aligned}
 \frac{H-1}{q\eta}+\frac{J-1}{q\xi}
 &\ge B(\eta)+qK^3\left[
 \frac{1-K/4}{J+1+qb_0}
 -\frac{r^3(1+j/4)}{\eta(H+1-qa_0)}
 \right]\\
 &> B(\eta)+K^3g(q).
 \end{aligned}
$$
Indeed $\xi\le1$ and $b_0-a_0/\eta=B(\eta)$. Use $J\le1+qK$, $K+b_0\le3/2$, $H+1-qa_0\ge1$, and $r^3/\eta=r^2(1-K)/(1+rK)\le(1-K)/36$. The bracket is at least
$$
 \frac{4-K}{8+6q}-\frac{25(1-K)}{864}\ \ge\ \frac3{8+6q}\ >\ \frac1{4+q}.
$$

It remains to compare $B(\eta)-B(c)$ with the allowance in (A). Completing the square in $l-l^2/2-(rl+r^2l^2/2)/y_0$, maximized at $l=k(y_0)$ with value $B(y_0)$, gives
$$
 B(\eta)-B(c)
 = k(1-k)\frac{1+rk/2}{1+rk}\,v
 +\frac{(1-k)^2}{2(1+r^2/\eta)}v^2.                              \tag{B}
$$
For $k\ge1/2$ the first coefficient is at least $7k(1-k)/8\ge(1-k^3)/4$. Thus the increase plus $K^3g(q)$ covers $\min(v/4,g(q))$.

For $k\le1/2$, (L) gives $c\le 2B(c)=k^2(1+r^2/c)\le7k^2/6$. Divide (B) by $v$ and bound it below by the line
$$
 \frac67\left(k(1-k)+\frac{(1-k)^2}2 v\right).
$$
This line covers $\min(1/4,c/[2(1+c)(1-v)])$. The target is convex up to $v_*=(1-c)/(1+c)$ and constant thereafter. At zero use $6k(1-k)/7\ge7k^2/12$. At $v_*$ the line is
$$
 \frac67\left(\frac{1-k^2}2-\frac{c(1-k)^2}{1+c}\right)
 \ \ge\ \frac67\left(\frac38-\frac7{96}\right)>\frac14
$$
by $k^2(1-k)^2\le1/16$. This pays (A) in both cases.

The inequalities used for $0<p<1$, $z>1+c$ are strict. The other rows use the original proof, including strictness at $p=1$ for $z>1+c$. Its equality argument needs $c>1/R$, already in (L).

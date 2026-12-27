# The correction at one pivot

Use [the notation of (2)](README.md#proof-of-the-support-price). We prove that estimate including its strictness and the reserve $h_j$. At $L\le\beta$, $gL-|L|\le\beta(g-1)$, with strictness if $L<\beta$. No ordinary slack is needed. For $L>\beta$, each dual tail has norm at most $\sqrt{2-g^2}<2-g$. Thus if $\theta\|x\|+(1-\theta)\|y\|\ge L-\beta$, the tail terms give (2) strictly, with $C_j=h_j=0$.

It remains to consider an active pivot. Divide $M,a,b,\beta,x,y,W_j,C_j,h_j$ by the original $L$, using the same letters temporarily for the normalized quantities. Also write $\sigma=\sigma_{\pi(j)}/L$ in original units divided by $L$. Thus $0\le\sigma\le.001$ since the original $L>1$. We have
$$
 L=1,\quad q=1-\beta>0,\quad t=\|x\|,\quad r=\|y\|,\qquad
 \theta t+(1-\theta)r<q,\quad p=f^\top Ye .
$$
For this local calculation complete $R$ to a square orthogonal matrix and map the extra directions by $Y,G$ isometrically to fresh left coordinates with zero singular scales. Pad $f$ by zeros. This preserves $M$, the tails, the pairings, $G-Y$ and the operator bounds, and makes $\|Ye\|=1$. All sums involving $V,Z,c_i,\kappa_i$ use the original columns only. Put
$$
 A=(I+\sqrt{MM^\top})^{-1},\qquad
 D=U\operatorname{diag}((1+a_i)^{-1})R^\top .
$$
Then
$$
                  Ye-f=A x-D y,\qquad \|Ye-f\|\le t+r .             \tag{3}
$$
On $u_i$ the first identity reads $[(a_i\alpha_i-u_i^\top f)-(a_i u_i^\top f-\alpha_i)]/(1+a_i)=\alpha_i-u_i^\top f$. Off $\operatorname{im}U$ both sides equal minus the corresponding component of $f$.

## When $q\ge1/10$

First give every direction the common threshold $\beta$ and use the credit $W^\beta=\sum_i(a_i-\beta)_+w_i\alpha_i^2$. By the [common-threshold proof](../../column-coupling/README.md#the-local-estimate) in the [quantitative form (6)](../../layer-pivots/README.md) checked [here](../../../reviews/layer-prices/review.md#checking-the-pivot-inequality), the tail terms exceed $q(g-1)-W^\beta$ by at least
$$
 \theta q(2-\sqrt{34}/3)t+
 (1-\theta)(2-\sqrt3-5(\sqrt2-1)/8)r .
$$
Indeed after scaling the threshold to one the normalized pivot there is $1/\beta$. The second column endpoint has weight $1-\beta=q$, and the row bound is $\sqrt3+5(\sqrt2-1)/8-p$. The unused $(1-p)(q-\theta t-(1-\theta)r)$ is nonnegative. Both coefficients displayed here are strictly above $.003$.

All the normalized $b_i$ are below one. The loss of credit is at most $\sum_i(b_i-\beta)_+w_i\alpha_i^2$. Since $w_i\le\kappa_i c_i$,
$$
 W^\beta-W_j-C_j
 \le\sum_i(b_i-\beta)_+\kappa_i\alpha_i(c_i\alpha_i-\xi_i)
 \le\epsilon(t+r)
$$
by (3) and orthonormality of $V$. Also $\|\operatorname{diag}(c_i)\alpha\|\,\|\kappa\alpha\|\le.82$ by taking half the sum of squares, since $c_i^2+\kappa_i^2\le1.64$. Thus $x_j\|\kappa\alpha\|\le.82+t+r$ by (3), and $h_j\le\sigma(t+r)$. The two costs together are at most $.003(t+r)$, proving the result in this case.

## When $q<1/10$

Write
$$
 \tau_i=(\min(1,b_i)-\beta)_+,\qquad q_i=q-\tau_i=\min(q,(1-b_i)_+).
$$
In particular $0\le q_i\le q$. Relative to the $i$th plane write $f_i$ for the projection of $f$ and take a unit perpendicular partner $n_i$ to $u_i$ such that
$$
 v_i=c_i u_i+s_i n_i,\qquad z_i=s_i u_i-c_i n_i,\qquad
 d_i=w_i u_i+(s_i-c_i)n_i.
$$
Set
$$
 k_i=
 \begin{cases}
 q_i d_i & c_i\le4/5,\\
 q d_i-\tau_i\kappa_i v_i & c_i>4/5 .
 \end{cases}
$$
We have
$$
 q(g-1)-C_j\le\sum_i \alpha_i f^\top k_i .                          \tag{4}
$$
In fact $g-1=\sum_i\alpha_i f^\top d_i-\|f-Ye\|^2/2$. For $c_i\le4/5$ use $\kappa_i=1$ and
$$
 \alpha_i f^\top d_i-\|f_i-\alpha_i u_i\|^2/2-\alpha_i\xi_i
 =-\|f_i-\alpha_i z_i\|^2/2 .
$$
Use this identity with weight $\tau_i$ and drop the remaining nonpositive squares. For larger $c_i$ drop the square directly. This gives (4) even when some terms of $C_j$ are negative.

In either case $u_i^\top k_i=q_i w_i$. Hence (4) and $Me=f+x$ give
$$
 q(g-1)-C_j-W_j
 \le-\left\langle x,\sum_i\alpha_i k_i\right\rangle+
 \sum_i\alpha_i^2 w_i\left(q_i a_i-(a_i-b_i)_+\right).
$$
Use
$$
 b'_i=\begin{cases}
 w_i\min(q_i a_i,(1-q_i)(1-a_i))/(1-a_i^2)&a_i<1,\\
 0&a_i\ge1 ,
 \end{cases}
 \qquad H'=R\operatorname{diag}(b'_i)R^\top
$$
with zero coefficients on the added directions. Then
$$
 0\le b'_i\le w_i/2,\qquad a_i b'_i\le(1-q_i)w_i/2,\qquad
 w_i(q_i a_i-(a_i-b_i)_+)\le b'_i(1-a_i^2).
$$
The first bound maximizes the minimum at $q_i=1-a_i$ below one. The second uses $a_i/(1+a_i)\le1/2$ there. For the third, if $b_i\le1$ use $q_i\le1-b_i$, and for $b_i>1$ use $q_i=0$. The resulting sum satisfies
$$
 e^\top H'e-\langle Me,MH'e\rangle
 =-\langle y,H'e\rangle-\langle x,MH'e\rangle .
$$
Thus the margin in (2) before subtracting $h_j$ is at least
$$
 \theta(t-\langle x,Ge-T\rangle)+(1-\theta)(r-\langle y,K\rangle),
 \quad T=\frac{\sum_i\alpha_i k_i+MH'e}{\theta},\qquad
 K=G^\top f-\frac{H'e}{1-\theta}.                                    \tag{5}
$$

The key property is that in the basis $u_i,n_i$ **each coordinate of $T$ lies between zero and that of $v=(G-Y)e$**. On $u_i$ this follows from $q_i w_i+a_i b'_i\le(1+q_i)w_i/2\le\theta w_i$. On $n_i$ below or at $4/5$ it uses $q_i\le\theta$. For $c_i>4/5$ the coefficient of $n_i$ in $k_i$ is
$$
          q_i(s_i-c_i)-\tau_i c_i/(1+s_i).
$$
It is nonpositive, of magnitude at most $q<1/10$, while $\theta(c_i-s_i)>3/25$. This proves the property for either sign of $\alpha_i$. It implies $\|T\|\le\|v\|\le1$ and every nonnegative diagonal weighting of $v-T$ pairs nonnegatively with $T$.

### Quantitative margin

We have $t<1/6$ and $t+r<1/4$. For the row, using $G^\top Y=I+R\operatorname{diag}(w_i)R^\top$ on the completed space,
$$
 K=G^\top(f-Ye)+e+R\operatorname{diag}(w_i-5b'_i/2)R^\top e .
$$
The last coefficients lie in $[-d/4,d]$ for $d=\sqrt2-1$. Center this interval and use $y\perp e$ to obtain $r-\langle y,K\rangle\ge r(1-5d/8-\sqrt2/4)$.

Put $n=x/t$ if $t>0$, and zero otherwise. Write $J_0=n-Ge+f+T$. When $t>0$ completing a square gives
$$
 1-\langle n,Ge-T\rangle\ge
 \tfrac12\|J_0\|^2+g-1+\tfrac12\|T\|^2+\langle Ye-f,T\rangle.
$$
The difference is $1-\|Ge\|^2/2+\langle v-T,T\rangle\ge0$. From (3) and $n=J_0+Ye-f+v-T$,
$$
 Ye-f=(I-tA)^{-1}\big[tA(J_0+v-T)-Dy\big].                          \tag{6}
$$
The term from $v-T$ pairs nonnegatively with $T$ by the coordinate property. Thus the last pairing is at least
$$
            -\frac{t}{1-t}\|J_0\|\|T\|-\frac r{1-t}.
$$
Since $t/(1-t)\le1/5$, the two half squares leave at least $.4\|J_0\|^2$. Also
$$
 (1-\theta)(1-5d/8-\sqrt2/4)-\theta/5>.03.
$$
Consequently (5) is at least
$$
              .24 t\|J_0\|^2+\theta t(g-1)+.03r .                 \tag{7}
$$
For $t=0$ the same conclusion follows from the row bound.

### Paying the reserve

In (6) the terms from $J_0,y$ have combined length at most $1.2(t\|J_0\|+r)$. Hence $\xi=V^\top f$ is within this distance of the vector with entries $m_i\alpha_i$, where
$$
 m_i=c_i-\frac t{1-t}
      \big[c_i u'_i w_i+s_i v'_i(s_i-c_i)\big],\qquad
 0\le u'_i,v'_i\le1 .
$$
Indeed the remaining term in (6) multiplies each coordinate of $v-T$ by a nonnegative factor at most $t/(1-t)$.

For $s_i\ge c_i$ the coefficient lies between $c_i-(1-c_i)/5$ and $c_i$, using $c_iw_i+s_i(s_i-c_i)=1-c_i$. For $s_i<c_i$ it is positive and at most $c_i+1/20$ since $s_i(c_i-s_i)\le c_i^2/4$. Thus $|m_i|\le.85$ when $c_i\le4/5$. Above this cutoff $|m_i|\le1.05$ and $\kappa_i\le1/2$. In both cases
$$
          m_i^2+.85^2\kappa_i^2\le2(.85)^2 .
$$
Multiply by $\alpha_i^2$, sum and use the arithmetic-geometric mean inequality. It follows that
$$
 x_j\|\kappa\alpha\|\le.85+1.2(t\|J_0\|+r).
$$
Use $1.2\sigma t\|J_0\|\le.1t\|J_0\|^2+3.6t\sigma^2$ and $3.6t\sigma^2\le.01\sigma$. Taking the positive part after subtracting $.86$ gives
$$
            h_j\le .1t\|J_0\|^2+.0012 r .
$$
This fits inside (7), strictly when $t+r>0$. Restoring the original units completes (2).

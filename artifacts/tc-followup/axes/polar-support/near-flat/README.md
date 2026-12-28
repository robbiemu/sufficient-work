# A dimension-free range for varying all the amplitudes

This is a separate partial answer to [the support question](../../../plans/weighted-planes.md). Independent checking is pending. It uses row lengths and the [flat common-angle argument](../../row-cost/notes.md#restoring-a-rank-constraint-for-a-common-angle) with the [extra-row correction](../../../reviews/row-cost/review.md#repair-of-the-common-angle-step). The [leading-line estimate](../README.md) addresses a different restriction on the lists.

Suppose the ordinary angle is the same in all $h$ reducing planes, with $0<c=\cos\alpha<1$, $s=\sin\alpha$, $w=c+s-1$, $A=1+c+s$ and $k=1+c-s$. Write $a_i,b_i>0$ for the two scales **including** any fixed positive objective prices. Set $m_i=\min(a_i,b_i)$. For any $0<\theta<1$ let
$$
 z_0=s+\theta k,\qquad
 C_L=\frac{1}{(1-\theta)k}\left[\frac1s+
 \left(2|1-c/s|+w/c\right)\frac{z_0+s}{2(1-c)}\right],
$$
$$
 C_H=\frac{2}{\theta k(1-c)}
 \left[\frac1c+\frac{2s}{c}(c-s)_++2w(1+2s/c^2)\right],
 \qquad C=A\max(C_L,C_H).
$$

Then (P) holds under the single condition
$$
 \boxed{\qquad \max_i m_i\le (1+1/C)\min_i m_i.\qquad} \tag{1}
$$

The other value of each pair can be arbitrarily large. Neither ordering nor repeated values are required. When each unpriced list separately has largest-to-smallest ratio at most $1+1/C$, (1) holds **at every price**, giving the exact conditionally randomized polygon as in the [weighted plane model](../../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula). Indeed the minimum of two positive scalars respects common multiplicative bounds. The entrywise lower bound follows from integral decoded outputs with correct product means. Whole-plane endpoints in the supplied axes attain the support, and their adjacent mixtures use one mode bit beyond the scalar charge, with the same free transforms, operator norms at most one, shared weight and conditional in-range adjacent rounding assumptions.

For $(c,s)=(4,3)/5$, $\theta=5/6$ gives $C=97$. One example with three distinct values on each side is
$$
 a=(400,398,396)/400,\qquad b=(399,397,396)/400 .
$$
The randomized excess vertices, in second then first task order, are $(0,1194),(397,796),(796,396),(1192,0)$ divided by $1000$. The two largest scales occur together. Pricing them by opposite sorting would miss the joint information.

## An operator estimate for the row costs

Let $U,V$ be the left frames in the chosen common output axes with $U^\top V=cI_h$. Write $u_j,v_j$ for their rows as column vectors, of lengths $x_j,y_j$. Use zero for a summand with a zero denominator. Define
$$
 T=\sum_j\left(\frac{u_ju_j^\top}{x_j}+\frac{v_jv_j^\top}{y_j}\right),\qquad
 \Delta=\operatorname{tr}(T-AI_h).
$$
We show
$$
 \Delta\ge0,\qquad
 \operatorname{tr}(T-AI_h)_-\le C\Delta, \tag{2}
$$
where $B_-$ denotes the positive matrix formed from the absolute values of the negative eigenvalues of a symmetric $B$. We use subadditivity and monotonicity in the appropriate order, both immediate from $\operatorname{tr}B_-=\max_{0\preceq K\preceq I}-\operatorname{tr}(KB)$.

This suffices for (P). For $M=U\operatorname{diag}(a)R^\top$ with orthonormal private columns, the length of row $j$ is at least $\sum_i a_i (u_j)_i^2/x_j$ by Cauchy. Subtract $\sum_i a_i(u_j)_i^2$ and use $x_j\le1$ to lower the coefficients to $m_i$. Do the same for the second task $N$. Since entrywise absolute sums dominate row lengths, with $D=\operatorname{diag}(m)$ we have
$$
 e(M)+e(N)-w\sum_i m_i
 \ge \operatorname{tr}D(T-AI_h)
 \ge \big[\min_i m_i-C(\max_i m_i-\min_i m_i)\big]\Delta.
$$
Here $e(M)=\|M\|_{1,e}-\|M\|_*$. The last bound follows by subtracting $\min_i m_i$ times the identity from $D$.

### Scalar slack at each row

Suppress row indices. Write $z=x+y$ and let $p$ denote the squared projection of the coordinate axis into the joint span. The frame $(U,(V-cU)/s)$ gives
$$
 s^2 p=x^2+y^2-2c\langle u,v\rangle,\qquad 0\le p\le1 .
$$
Thus $z\ge s\sqrt p$. Use the flat row slack
$$
 g=z(A-z)-s(1+c)p+2(xy-c)_+ .
$$
The estimates below prove $g\ge0$ in all cases. They also control how far a row can be from the equality cases. We have
$$
 \sum_j g_j\le A\Delta. \tag{3}
$$
Indeed $\sum p_j=2h$, $\sum(x_j^2+y_j^2)=2h$ and $\sum_j\min(c,x_jy_j)\ge hc$. For the latter, in $\sum_j u_jv_j^\top=cI_h$ project off the span of the first vectors with $x_jy_j>c$. Each projected-out term costs the cap $c$, and the remaining nuclear norms cover at least $c$ times the dimension left.

Use $L$ for rows with $z\le z_0$ and $H$ for the others. Locally swap the tasks to take $x\ge y$ when estimating a single row.

* On $L$, put $q=z-s\sqrt p$. Then
$$
 g\ge q(A-z-s\sqrt p)+As\sqrt p(1-\sqrt p)\ge (1-\theta)k q,\qquad
 xy\le \frac{z_0+s}{2(1-c)}q .
$$
The second bound uses $2(1-c)xy\le z^2-s^2p$.
* On $H$ put $\delta=1-x$ and $\nu=y-c$. Then
$$
 \max(\delta,\nu)\le \frac{2g}{\theta k(1-c)}. \tag{4}
$$
For $z\le1+c$, $g\ge \theta k(1+c-z)+2(xy-c)_+$ by factoring at $p=1$. Here $\nu\le\delta$ and
$$
 \delta(1-c)/2\le (1-x)(1-y)\le 1+c-z+(xy-c)_+
$$
since $y\le z/2$. This gives (4) as $\theta k\le2$. For $z\ge1+c$, $xy\ge c$ and
$$
 g\ge -w\delta+(1-c+s)\nu-\delta^2-\nu^2\ge (1-c)\nu.
$$
The last comparison follows by concavity on $0\le\delta\le\nu\le1-c-\delta$. At the three vertices $(0,0),(0,1-c),((1-c)/2,(1-c)/2)$ the middle expression is $0,s(1-c),(1-c)^2/2$, respectively. This proves (4) on the remaining rows.

### Controlling overlap between the two sets of large rows

Partition $H$ into $H_U,H_V$ according to which task has the larger row length, breaking ties in favor of $U$. Take
$$
 W_U=U_{H_U},\quad W_V=V_{H_V},\quad
 Z_U=V_{H_U}-cW_U,\quad Z_V=U_{H_V}-cW_V .
$$
Let $W$ stack $W_U,W_V$ and put $P=W_V W_U^\top$,
$$
 D_U=\operatorname{tr}(I-W_U W_U^\top),\quad
 D_V=\operatorname{tr}(I-W_V W_V^\top),\quad
 D_H=D_U+D_V,\qquad B_L=\sum_{j\in L}x_j y_j .
$$
All $W_U,W_V$ are contractions, and $\|Z_U\|_F^2\le s^2 D_U$, $\|Z_V\|_F^2\le s^2 D_V$ by the orthonormal frames used above. We need
$$
 \|P\|_*\le(1+2s/c^2)D_H+B_L/c. \tag{5}
$$

First $cP$ is the $H_V,H_U$ block of $VV^\top UU^\top$. Its Frobenius norm is at most $\sqrt{D_U}+\sqrt{D_V}$ by subtracting the identity, whose block there is zero. Indeed $VV^\top UU^\top-I=(VV^\top-I)UU^\top+(UU^\top-I)$ and the indicated rows of the first projector deficit and columns of the second have those Frobenius norms.

Next use the **opposite** product order in the middle,
$$
 c(I-W^\top W)=W_U^\top Z_U+Z_V^\top W_V+U_L^\top V_L.
$$
Multiply on the left by $W_V$ and on the right by $W_U^\top$. The new left side is
$$
 c\big[-P+P(I-W_U W_U^\top)+(I-W_V W_V^\top)P\big].
$$
The two correction terms inside brackets cost at most $D_H$ together in nuclear norm. The right side costs at most $\|P\|_F(\|Z_U\|_F+\|Z_V\|_F)+B_L$ by Frobenius Cauchy and row decomposition on $L$. This proves (5) since $(\sqrt{D_U}+\sqrt{D_V})^2\le2D_H$.

### Summing the errors

Compare each summand $T_j$ of $T$ to
$$
 Q_j=(u_ju_j^\top+v_jv_j^\top)/s+(1-c/s)(u_jv_j^\top+v_ju_j^\top).
$$
These sum to $2(c+s)I_h$. On $L$, $\operatorname{tr}(T_j-Q_j)_-$ is at most
$$
 q/s+2|1-c/s|xy .
$$
Indeed $x(x-s)_++y(y-s)_+\le (x+y-s)_+\le q$, using $x,y\le1$. The cross terms each have nuclear norm $xy$ before their scalar coefficient.

On $H$, use $x\ge y$ after a local swap, so $u$ is the corresponding row of $W$. The identity
$$
 T_j-Q_j+w uu^\top
 =(1/x-1)uu^\top+(1/y-1/c)vv^\top
 +(1/c-1/s)(v-cu)(v-cu)^\top
$$
bounds the trace of the negative part by $\nu_+/c+(s/c)(c-s)_+(1-x^2)$ since $\|v-cu\|^2\le s^2(1-x^2)$.

After summation the matrix remaining in $T-AI_h$ is $w(I_h-W^\top W)$. Its negative part has trace at most $w\|P\|_*$. Indeed $W^\top W$ and $WW^\top$ have the same eigenvalues above one, and $WW^\top-I$ is dominated by the symmetric matrix with zero diagonal blocks and off-diagonal blocks $P,P^\top$. Apply (5). On $L$ the resulting bound is
$$
 \sum_{j\in L} q_j/s+(2|1-c/s|+w/c)B_L\le C_L\sum_{j\in L} g_j .
$$
On $H$ it is
$$
 \sum_{j\in H} (\nu_j)_+/c +[(s/c)(c-s)_++w(1+2s/c^2)]D_H
 \le C_H\sum_{j\in H} g_j
$$
by (4) and $1-x^2\le2\delta$. Together with (3) this proves (2).

## Why the matrix bound needs a loss

For $c=4/5$ put $a=3/\sqrt{10}$, $b=1/\sqrt{10}$. Take two frames of columns
$$
 X=(e_1,(e_2-e_3)/\sqrt2),\qquad
 Y=((e_2+e_3)/\sqrt2,e_4)
$$
and form $U=aX+bY$, $V=aX-bY$. Their cross-Gram is $cI_2$. The diagonal of $T$ is
$$
 (2a+2\sqrt2 b^2,\ 2b+2\sqrt2 a^2).
$$
The first entry is below $A=12/5$. At paired scales $(4,1)$ the tangent lower bound $\operatorname{tr}(\operatorname{diag}(4,1)T)$ is below $12$, whereas the actual row lengths sum to $2(13/\sqrt{10}+\sqrt5)>12$. Thus the tangent test alone cannot cover arbitrary scales. All values can be divided by four for contraction inputs. Can the difference between a weighted root mean square and its tangent cover the negative part of $T-AI_h$ outside (1)?

## Replay

Run from the repository root. The Python 3.11 checks cover the constants and examples, using one common uniform rounding draw for the polygon vertices.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support/near-flat
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~

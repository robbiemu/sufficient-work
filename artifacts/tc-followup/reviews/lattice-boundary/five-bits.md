# Five bits can beat the no-wrap product lower bound

One wrapped weight row is enough to bring both expected squared product errors below the constant $\operatorname{tr}(PQ)$ from the no-wrap converse. The two original products are positive and different. The code uses a total of five bits, continuous independent shared dithers and the identity encoder gauge. This example extends the [directional variance calculation](../wrap-challenge/geometry.md).

Use $A=z^\top=(1/4,1/8)$ and two single input columns $b=(t,0)^\top$ with $t=1/64,1/32$. Each target is $t/4$. Give the weight the fine steps $1,2$ and coarse basis $(1,2),(1,-2)$. The index is two. Give both inputs the same orthogonal fine basis $h=(-2,5)^\top$ and $g/32=(5,2)^\top/32$. Double both generators for the coarse basis. Each input has four cosets. The coefficients of $b$ in its fine basis are $-2t/29,160t/29$, both strictly inside $[-1/2,1/2]$. Hence both inputs decode without overload and have covariance

$$
Q=\frac{hh^\top+gg^\top/1024}{12}.
$$

Write $Y=z+U-\ell J$ for the decoded weight as a column, with $\ell=(1,2)^\top$, $P=\mathbb E[UU^\top]=\operatorname{diag}(1/12,1/3)$ and $J$ the upper-right triangle indicator. Its mass is $p=1/32$ and its conditional mean for $U$ is $u=(1/3,11/12)^\top$. Direct expansion gives the uncentered second moment $S=\mathbb E[YY^\top]$ through

$$
S-P=zz^\top+p\big[\ell\ell^\top-(z+u)\ell^\top-\ell(z+u)^\top\big]
   =\frac1{768}\begin{pmatrix}44&19\\19&8\end{pmatrix}.
$$

Thus $h^\top(S-P)h=-1/192$ and $g^\top(S-P)g=63/32$. The narrow input axis gives the latter change a factor of $1/1024$. In particular

$$
\operatorname{tr}(PQ)=\frac{106537}{147456},\qquad
\operatorname{tr}\big((S-P)Q\big)=-\frac{323}{1179648},\qquad
\mathbb E[(Y_1-z_1)^2]=\frac1{12}+p(1-2u_1)=\frac3{32}.
$$

For a decoded input $b+V$, its noise $V$ has mean zero and is independent of $Y$. Expanding $\mathbb E[(Y^\top(b+V)-t/4)^2]$ gives $\operatorname{tr}(SQ)+3t^2/32$. At the two supplied inputs this equals $8875/12288$ and $284027/393216$. Each is strictly below $\operatorname{tr}(PQ)$.

In every no-wrap biased-center construction the covariance product alone contributes $\operatorname{tr}(PQ)$, even after dropping all range constraints. For this field the weight's eroded cell contains only zero, so within the actual no-wrap biased-center model both zero centers attain the respective minima $\operatorname{tr}(PQ)+(t/4)^2$. The wrapped code uses no transmitted basis or transform. A sharp optimum over wrapped encoders or other vector codes remains open. [No-wrap loss formula](../../lattices/shrink.md#proof-and-construction) · [Exact polygon and product replay](geometry.py)

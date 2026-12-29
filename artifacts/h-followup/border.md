# A linear exclusion radius for a bordered sign determinant

Let $d=q^2$, $q\ge8$, and let $X$ be a sign matrix with one distinguished row and column. After moving these first, write
$$
X=\begin{pmatrix}\alpha & y^\top\\ x&D\end{pmatrix},\qquad
D=H+E,
$$
where $H$ is a sign Hadamard of order $d$ and $D$ differs from $H$ in $t$ entries. Then
$$
t\le d/6\quad\Longrightarrow\quad
|\det X|\le d^{d/2}(1+q). \tag{1}
$$
Since $q+2-6/q>q+1$, every deletion at [Colvin's threshold](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean#L107-L126) must leave a block more than $d/6$ edits from every sign Hadamard. His [designated example](cores.md) has distance $3d/4$, giving order $d$ for the minimum over threshold examples for powers of two $q$. We do not determine the optimal constant. We adapt the inverse argument in `SignDistance.estimate` and retain the determinant loss that would be discarded by applying the ordinary row bound directly to $D$.

## Price of the edits in the determinant

Write $\rho=t/d\le1/6$. If $t=0$, use $H^{-1}=H^\top/d$ and Cauchy–Schwarz in the Schur complement. Otherwise index the edits by $e=(i,j)$ and write $H^{-1}E=PQ$ with column $P_e=H^\top e_i/d$ and row $Q_e=-2H_{ij}e_j^\top$, using coordinate vectors $e_i$. Every entry of $QP$ has magnitude $2/d$ and its diagonal is $-2/d$. Sylvester's determinant identity and the row norm bound in dimension $t$ yield
$$
\frac{|\det D|}{d^{d/2}}
=|\det(I_t+QP)|
\le (1-4/d+4t/d^2)^{t/2}
\le \exp(-2\rho(1-\rho))
\le \frac1{1+5\rho/3}. \tag{2}
$$
Here $1-v\le\exp(-v)$ and $2(1-\rho)\ge5/3$.

## Price in the inverse

Let $n=\|E\|_{2\to2}\le\|E\|_F=2\sqrt t<q$, so $D$ is invertible by $\|Hv\|_2=q\|v\|_2$. For the estimate only, replace $y$ by its negative if necessary so that $y^\top D^{-1}x\ge0$. Put $w=qD^{-1}x$, $z=w-y$, $a=\|Ey\|_2$, $b=\|E^\top x\|_2$. Expanding $q^2\|w\|_2^2=\|qx-Ew\|_2^2$ gives
$$
2q^2(y^\top w-q^2)
= -2q x^\top E(y+z)+\|E(y+z)\|_2^2-q^2\|z\|_2^2.
$$
Use $|x^\top Ey|\le2t$, Cauchy–Schwarz and $\|E(y+z)\|\le a+n\|z\|$. Maximizing the resulting quadratic in $\|z\|$ bounds the last display by
$$
4qt+a^2+\frac{(na+qb)^2}{q^2-n^2}
=4qt+\frac{a^2+b^2+2(n/q)ab}{1-(n/q)^2}. \tag{3}
$$

Let $r_i,c_j$ be edit degrees on the two sides and $R=\|r\|_2,C=\|c\|_2$. Then $a\le2R,b\le2C$. Two distinct edits share at most one endpoint, hence $R^2+C^2\le t^2+t$ by counting ordered pairs. Also
$$
R+C=\sum_{(i,j)\ {\rm edited}}(r_i/R+c_j/C)
\le t+\sum_{(i,j)\ {\rm edited}}r_i c_j/(RC)
\le t+\sqrt t .
$$
The first inequality is $p+p'\le1+pp'$ for $p,p'\in[0,1]$. The second follows by Cauchy–Schwarz and $\sum_{i,j}r_i^2c_j^2=R^2C^2$.

Use $k=2\sqrt\rho<1$, which bounds $n/q$. Combining the two degree estimates gives
$$
R^2+C^2+2kRC
=(1-k)(R^2+C^2)+k(R+C)^2
\le t^2+t+4t^2/q.
$$
Divide (3) by $2q^4$ and restore the absolute value to obtain
$$
\frac{|y^\top D^{-1}x|}{q}
\le 1+\rho\left(\frac2q+
\frac{2(\rho(1+4/q)+1/q^2)}{1-4\rho}\right)
\le 1+\rho(1+6/q+6/q^2)
\le 1+\tfrac53\rho(1+1/q).
$$
For the middle inequality substitute $\rho=1/6$ inside the increasing bracket. The last gap after multiplication by $3q^2$ in the coefficient comparison is $2q^2-13q-18>0$ for $q\ge8$. Thus $1+|y^\top D^{-1}x|\le(1+q)(1+5\rho/3)$. Multiplying by (2) proves (1) by the Schur complement formula.

The conclusion bounds total edits from below. It supplies no spread guarantee for those edits. The three-row example in [the companion note](cores.md) attains the determinant threshold with a large change in signed peak. The estimate concerns sign cores of bordered matrices, whereas the supplied table in HS is itself Hadamard.

# Rotated ternary products beyond the three-dimensional cutoff

We use the same two fixed unit-ternary grids, nearest rounding with ties to zero, and free inner and outer transforms as the [GaugeFloors draft](gauge-floors.pdf). For $K=\delta I+3J$, the draft gives a spectral lower bound after removing the unreachable all-maximum product. Write

$$
A=(\sqrt{66},0,0),\quad
B=((9+\sqrt{17})/2,(9-\sqrt{17})/2,0),\quad
E_B=49-9\sqrt{17}.
$$

Among the retained spectra, $A$ wins below $\delta_*\simeq6.35002$ and $B$ above. Their losses are parameterized as excesses above $3\delta^2$. The alignment cutoff for $B$ is

$$
c=\frac94(1+3/\sqrt{17}),\qquad
\delta_c=(c-3/4)^2\simeq9.84149.
$$

## Exact infimum from the cutoff through $23/2$

For $\delta_c\le\delta\le23/2$, put $b=3/4+\sqrt\delta$ and define $\theta_0,\theta$ by

$$
\cos^2\theta_0=2c/9,\qquad
\cos^2\theta=2b/9,\qquad
\theta_0,\theta\in(0,\pi/2).
$$

The global rotated squared error has infimum

$$
3\delta^2+E_B+18\sqrt{17}\sin^2(\theta_0-\theta).
$$

The profile $B$ gives this infimum. Every finite factorization has strictly larger error. At $\delta_c$ the spectral lower bound is approached, and above $\delta_c$ the excess grows quadratically. Its leading coefficient in $\delta-\delta_c$ is $17\sqrt{17}/(36\delta_c)$.

### A necessary inequality for the repeated rows

Normalize a code with profile $B$ to

$$
Z=\begin{pmatrix}3&3&1\\3&3&1\\1&1&3\end{pmatrix}.
$$

The nuclear norm equality in the original proof gives two identical all-positive code rows of the first factor and two identical all-positive code columns of the second, after signed inner changes. A swap of the duplicate rows preserves the code and lets us assume the target representative $T$ has positive determinant.

Write those real factor blocks as $1/2$ entrywise plus positive arrays. Let $a_i$ be the two row sums and $d_j$ the two column sums of the excess arrays. For each retained diagonal, $T_{ii}-1/2\le(a_i+1/2)(d_i+1/2)$, and the opposite entries have strict sum lower bound $T_{12}+T_{21}>3/2+(a_1+a_2+d_1+d_2)/2$. Thus $T_{ii}\ge3/4$ and

$$
F(T):=\sqrt{T_{11}-1/2}+\sqrt{T_{22}-1/2}-(T_{12}+T_{21}-1/2)<0 .
$$

We minimize over the weak inequality first and approach its optimal orientation through strict cells.

### A global bound attaining the relaxed minimum

Let $s=(1,1,0)^\top/\sqrt2$, $a=(1,-1,0)^\top/\sqrt2$, and $h=\cos\theta\,s+\sin\theta\,e_3$. The candidate is $T_*=\delta I+9hh^\top$, with $F(T_*)=0$. Set $L=\sqrt\delta$, $e=\sqrt{b(9-2b)}$, $f=1/(2L+1)$, and let $G$ be the gradient of $F$ at $T_*$. It has top block $\left(\begin{smallmatrix}f&-1\\-1&f\end{smallmatrix}\right)$ and remaining entries zero. Use the supporting matrix

$$
x=\frac{4b-9}{e}-3,\quad
\lambda=\frac{x}{1-f},\qquad
W=Z-\lambda G .
$$

Here $x\ge0$ because $b\ge c$ and $(4b-9)/e$ increases for $b\ge c$. On the $s,e_3$ plane, $W$ has matrix $\left(\begin{smallmatrix}6+x&\sqrt2\\\sqrt2&3\end{smallmatrix}\right)$. Its eigenvalues $p'>q'>0$ have gap greater than four, and the leading vector is $h$. This follows from the eigenvector relation $\tan(2\theta)=2\sqrt2/(3+x)$. Its remaining eigenvalue is $-k$, where $k=x(1+1/L)$.

Write any positively oriented $T=\delta Q+9uv^\top$ with $Q\in\operatorname{SO}(3)$ and $u,v$ unit. In the eigenbasis of $W$, the axis-angle formula for $Q$ gives $1-Q_{33}\le(1-Q_{11})+(1-Q_{22})$. Thus

$$
\operatorname{tr}(W-WQ)\ge\frac{q'-k}{4}\|Q-I\|_F^2 .
$$

The constants below give $q'>k$. Decompose $u,v$ along $h$ and its orthogonal plane. The inequality $\sqrt{(1-\alpha^2)(1-\beta^2)}\le1-|\alpha\beta|$ at $\alpha=u^\top h,\beta=v^\top h$ gives $p'-u^\top Wv\ge(p'-q')(1-\alpha\beta)$. Using the triangle inequality with the two components of $T-T_*$ and weighted Cauchy--Schwarz now gives

$$
\langle W,T_*-T\rangle
\ge\kappa\|T-T_*\|_F^2,\qquad
\kappa=\left(\frac{4\delta}{q'-k}+\frac{18}{p'-q'}\right)^{-1}.
$$

For the scalar square root, its remainder about $D=L^2+b-1/2=(L+1/2)^2$ has exact denominator $2\sqrt D(\sqrt D+\sqrt{T_{ii}-1/2})^2$ multiplying the negative squared deviation. Hence

$$
F(T)\ge\langle G,T-T_*\rangle-C\|T-T_*\|_F^2,\qquad C<256/31581,
$$

since $L>25/8$ and each diagonal is at least $3/4$. Combining the bounds for $F(T)\le0$ proves

$$
\langle Z,T_*-T\rangle\ge(\kappa-\lambda C)\|T-T_*\|_F^2 .
$$

On this interval $L<424/125$, $b<2071/500$, and $e>43/25$. These imply $x<7/5$, $\lambda<203/125$, and $\lambda C<51968/3947625$. Also

$$
q'-k\ge 3-\frac{2}{3+x}-\frac{33}{25}x
>\frac{959}{1375}>\frac{69}{100},
\qquad
\kappa>6/427.
$$

The strict margin establishes unique optimality of $T_*$ in the relaxed positive determinant orbit.

### Strict factorization witnesses approaching the bound

Increase $b$ slightly to $b'$. Form a symmetric $h'$ with $9(h'_1)^2=b'$, $h'_1=h'_2>0$, and $h'_3>0$. Take the target representative $\delta I+9h'h'^\top$. The exact factors have $Y=X^\top$, with

$$
X=\begin{pmatrix}L+\xi&\xi&\xi\\\xi&L+\xi&\xi\\r&r&-t\end{pmatrix},
\quad 3\xi^2+2L\xi=b',\quad
r=\frac{\sqrt{b'(9-2b')}+\xi t}{L+2\xi},\quad
2r^2+t^2=\delta+9-2b'.
$$

At $b'=b$, $\xi=1/2$. The last equation's increasing left side as a function of $t\ge0$ crosses its right side at $t>2$. At $t=2$ the left side is less than $4+2(13/16)^2$, from $e\le9/\sqrt{17}<9/4$ and $L+1>4$. The right side exceeds nine. Then $e>43/25$ and $L+1<22/5$ give $r>1/2$. A sufficiently small increase in $b'$ preserves $t,r>1/2$ and gives $\xi>1/2$. The factors multiply exactly and round to $Z$. They approach $T_*$, where the strict inequality $F(T)<0$ rules out attainment.

The trace loss of this limiting orientation above the aligned loss for $B$ is $18\sqrt{17}\sin^2(\theta_0-\theta)$ by restricting to the $s,e_3$ plane. Since $31/8<c<39/10$, the identity

$$
\sin(\theta_0-\theta)=\frac{2(b-c)}
{\sqrt{(9-2c)2b}+\sqrt{2c(9-2b)}}
$$

bounds the sine by $1/10$ on the stated interval. Thus the excess is less than $0.756$. The other retained profiles besides $A$ have excess at least $12.77-E_B>0.77$ over the spectral loss for $B$, by the exact census. The loss excess of $A$ over $3\delta^2$ is greater than $2\cdot9\cdot7/8$, also excluding it. Differentiating the displayed expression for $\theta$ gives the announced quadratic coefficient.

## The regime at $\delta=16$

From $\delta=225/16$ onward the repeated-row code $B$ requires a nontrivial polar orientation after the determinant normalization. Indeed, in a positive semidefinite representative $T=\delta I+9uu^\top$, set $b_0=9u_1u_2\le9/2$. Positivity of the block gives $b_0>3/4$. By squaring the sum of square roots,
$\sqrt{\delta-1/2+9u_1^2}+\sqrt{\delta-1/2+9u_2^2}\ge2\sqrt{\delta-1/2+b_0}$.
The strict bound on $F$ then forces $\delta<(b_0-3/4)^2\le225/16$.

At $\delta\ge16$, the rank-one profile $A$ is impossible at every orientation. Its sign-normalized code factors have one zero coefficient, which can be put in the bottom row of the first factor. The top two rows of their real product form three positive channels with entrywise products greater than $1/4$. The two-singular-value channel bound of the original draft forces the square-root singular gap of this $2\times3$ row submatrix to exceed one. Its larger singular value is at most $\delta+9$ and its smaller is at least $\delta$ by interlacing. This gives the contradiction $\sqrt{\delta+9}-\sqrt\delta\le1$.

At $\delta=16$, one further profile $C$ is competitive. Take

$$
Z_C=\begin{pmatrix}1&1&3\\1&1&3\\3&3&1\end{pmatrix},
\qquad
X=\begin{pmatrix}3&1&3\\1&3&3\\1&1&-1\end{pmatrix}.
$$

On the $s,e_3$ plane $Z_C$ has eigenvalues $(3+\sqrt{73})/2,(3-\sqrt{73})/2$. Give $T$ the same ordered eigenvectors with eigenvalues $25,-16$, and give it eigenvalue $16$ along $a$. The exact replay checks that $X,X^{-1}T$ round to $Z_C$. Its attained excess over $3\cdot16^2$ is $383-41\sqrt{73}<33$. The census excludes every other profile besides $B$ by a lower excess of at least $2089737/62500>33$, after eliminating $A$ and the all-maximum profile.

A support bound for $B$ gives a certified excess over $3\cdot16^2$ of at least $(687-9\sqrt{3569})/11$. In the normalized block, $3/4\le T_{ii}\le25$, so
$\sqrt{T_{ii}-1/2}\ge1/2+2(T_{ii}-3/4)/11$.
Let $G_0$ have top block $\left(\begin{smallmatrix}-2/11&1\\1&-2/11\end{smallmatrix}\right)$ and other entries zero. Then $\langle G_0,T\rangle\ge27/22$ by the bound on $F$. The symmetric $Z+2G_0$ has positive eigenvalues $p',q'=(117\pm\sqrt{3569})/22$ and negative eigenvalue $-26/11$ with $q'>26/11$. The positive-determinant polar trace bound applied to $T=16Q+9uv^\top$ gives
$\langle Z+2G_0,T\rangle\le16(p'+q'-26/11)+9p'$.
Subtracting the contribution of $2G_0$ and expanding the squared loss gives the lower bound. This improves the original lower bound on the orientation penalty above the retained spectral floor to more than $1.68$. The choice between $B$ under asymmetric orientations and the attained $C$ remains open at this target.

## The early rank-one interval

The extended rational chart for the aligned one-drop product uses the target and angle parameterization from Section 4 of the original draft. Set $r=4221/50000$ and use

$$
X=\frac{1}{10000}\begin{pmatrix}
22799&5001&10008\\5001&33382&5001\\-4999&5001&23760
\end{pmatrix}.
$$

Only the bottom-left coefficient rounds to zero. With $Y=X^{-1}T$, the endpoint replay gives all $Y_{ij}>1251/2500$ at $\delta=81/16$ and $267/50$. The affine target path gives the inequality throughout. Hence the rank-one spectral bound is attained through $267/50=5.34$.

A separate rational interval certificate excludes alignment in the closed cells throughout $[121/20,159/25]=[6.05,6.36]$. To normalize the code, the Frobenius deficit $81-66=15$ forces one zero in a factor and three entries of magnitude two in its product. With a dense pair any sign mismatch costs a deficit of at least eight in each of at least three entries, ruling out that case. After a transpose and signed permutations the code factors are $J-E_{31},J$. For the aligned target, choose a determinant-positive complement isometry using a column swap. Right column cycles change its angle by $2\pi/3$, and simultaneous first-two swaps negate it. Thus $0\le r=\tan(\theta/2)\le1/\sqrt3$. The proof covers $[0,3/5]$.

Write $X=J/2-E_{31}+P,\ Y=J/2+Q$ with nonnegative $P,Q$. If $p_i$ are row sums of $P$ and $q_j$ are column sums of $Q$, the top rows satisfy $R_{ij}=T_{ij}-3/4-(p_i+q_j)/2=(PQ)_{ij}\in[0,p_iq_j]$. The bottom row gives

$$
\begin{aligned}
1/4+(p_3-q_j)/2 &\le T_{3j}\le1/4+(p_3+q_j)/2+p_3q_j,\\
Q_{1j}&\ge1/4+(p_3+q_j)/2-T_{3j}.
\end{aligned}
$$

For every positive lower bound $s_j\le Q_{1j}$, a common $P_{i1}$ must satisfy $p_i-(p_iq_j-R_{ij})/s_j\le P_{i1}\le R_{ij}/s_j$ in all columns simultaneously. The two bounds follow from the channel-one contribution and the identity $p_iq_j-R_{ij}=\sum_k P_{ik}(q_j-Q_{kj})$. The positive-block inequalities give an additional test for any two distinct columns $j,k$:

$$
4(T_{1k}-1/4)(T_{2j}-1/4)
\ge(\sqrt{T_{1j}-1/2}+\sqrt{T_{2k}-1/2})^2.
$$

For this inequality set $A_i=p_i+1/2,\ B_j=q_j+1/2$, bound the diagonal quantities by $A_1B_j,A_2B_k$, and use
$(A_1+B_k)(A_2+B_j)\ge(\sqrt{A_1B_j}+\sqrt{A_2B_k})^2$.
These tests, rational interval enclosures for the three radicals, and subdivisions in $(\delta,r,p,q)$ exclude the two requested intervals. The top rows give $p_1,p_2,q_j<32$ from $|T_{ij}|<16$. The lower bottom-row inequality gives $p_3<64$, supporting the initial search box.

Along any sequence approaching the aligned loss, the top two positive rows bound their factor coefficients and all right factor entries by $2(\delta+9)$. The exceptional left coefficient has magnitude at most $1/2$. The remaining bottom-row coefficients are bounded by $4(\delta+9)$ using the bottom row equation and the right factor bound. A subsequential limit would therefore give a closed-cell factorization at alignment, which the certificate excludes. Before $\delta_*$, every other retained spectrum has strictly larger spectral loss and the all-maximum spectrum is excluded. Thus there is strictly positive excess throughout $121/20\le\delta<\delta_*$. The rank-two chart attains the retained bound at $\delta_*$. The remaining interval $(267/50,121/20)$ for rank-one alignment is open.

## Exact replay

~~~sh
python scripts/exact_gf_ternary_spectra_n3.py > spectra.json
python scripts/exact_gf_followup_examples.py spectra.json
python scripts/exact_gf_rank_one_obstruction.py 121/20 61/10
python scripts/exact_gf_rank_one_obstruction.py 61/10 159/25
~~~

The two obstruction intervals close after 245 and 221 outer boxes and 28,413 and 22,021 inner nodes. [Spark outputs](../artifacts/tc_gauge_floors_followup_spark.json.gz)

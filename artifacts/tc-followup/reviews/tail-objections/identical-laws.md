# One-sided tails for identically distributed residuals

Condition on the observations used for the panel and the two lists. Given these observations let $u,v$ be independent draws from the same centered law on the unit sphere of $\mathbb R^d$, with second moment $I/d$, where $d\ge2$. Write $s=u^\top v$. For $1/\sqrt d<a<1$, integer $k\ge2$, and $\mathbb E(ds^2)^k\le\kappa$, the adverse tail satisfies

$$
 \Pr(s<-a)\ \le\
 \frac{\kappa-1}{(1+a)[(da^2)^k-kda^2+k-1]} .
 \tag{1}
$$

For $k=2$ a smaller upper bound is

$$
 \Pr(s<-a)\ \le\
 \frac{\kappa-1}{(1+a)[(da^2-1)^2+\kappa-1]} .
 \tag{2}
$$

The factor $1/(1+a)$ applies to asymmetric common laws. For a centrally symmetric law, each sign has half of a nonzero absolute tail, so the ordinary two-sided bounds have the stronger factor $1/2$ at an interior threshold. The dimension here is the physical dimension of the isotropic subspace.

## An odd moment forced by the third tensor

Set $U_m=\mathbb E u^{\otimes m}$. Independence and identical laws give $\mathbb E s^m=\|U_m\|_F^2$. Unit length gives $\operatorname{tr}U_{m+2}=U_m$ under contraction of two indices. In particular $A=U_3$ is trace free since the law is centered.

Let $B_0=A$ and $B_j=\operatorname{Sym}(I\otimes B_{j-1})$, using the average over permutations. Its homogeneous polynomial of degree $2j+3$ is $\|x\|^{2j}A[x,x,x]$. The cubic is harmonic. Taking the Laplacian and dividing by $(2j+3)(2j+2)$ gives

$$
 \operatorname{tr} B_j=\ell_j B_{j-1},\qquad
 \ell_j=\frac{2j(2j+d+4)}{(2j+3)(2j+2)}.
$$

Symmetrized multiplication by $I$ is adjoint to this trace under the Frobenius inner product. Hence $\|B_j\|_F^2=\ell_j\|B_{j-1}\|_F^2$ and $\langle U_{2k+1},B_{k-1}\rangle=\|A\|_F^2$. For $A\ne0$, Cauchy–Schwarz yields

$$
 \mathbb E s^{2k+1}\ \ge\
 \mathbb E s^3\prod_{j=1}^{k-1}\ell_j^{-1}
 \ \ge\ k d^{1-k}\mathbb E s^3 .
 \tag{3}
$$

Indeed $\ell_j^{-1}\ge(j+1)/(jd)$ follows from $d(2j+2)\ge2j+4$. If $A=0$, both lower bounds follow from $\mathbb E s^{2k+1}\ge0$.

Take $P(x)=x^k-kx+k-1$. Equation (3) gives $\mathbb E[sP(ds^2)]\ge0$, including the potentially positive third-moment cost of the linear term in $(1-s)P(ds^2)$. Also $\mathbb E P(ds^2)\le\kappa-1$ since $\mathbb E s^2=1/d$. On the adverse event, $(1-s)P(ds^2)\ge(1+a)P(da^2)>0$. The polynomial is nonnegative everywhere on the support. Markov proves (1).

For (2), set $w=da^2-1>0$ and $h=(1-(\kappa-1)/w)/d$. Then $h\le1/d<a^2$. Equation (3) at $k=2$ gives $\mathbb E[s(s^2-h)^2]\ge0$. Bound the expectation of $(1-s)(s^2-h)^2$ by $\kappa/d^2-2h/d+h^2$. Its value on the event exceeds $(1+a)(a^2-h)^2$. Substitution gives (2).

## The finite-dimensional endpoint

Approaching $a=1$ from below in (2) gives

$$
  p_*(d,\kappa)=\frac{\kappa-1}{2[(d-1)^2+\kappa-1]} .
 \tag{4}
$$

The left limit counts antipodal atoms for a fixed law. The strict event at $a=1$ is empty. The effective cap can always be reduced to $d$, since $s^4\le s^2$. The smallest possible cap is bounded below by $3d/(d+2)$. To see this, $G=\operatorname{Sym}(I\otimes I)$ satisfies $\langle U_4,G\rangle=1$ and $\|G\|_F^2=d(d+2)/3$. Apply Cauchy–Schwarz. Uniform spherical directions attain this minimum by rotational invariance and normalization.

For $3d/(d+2)\le\kappa\le d$, equality in (4) is equivalent to existence of a real equiangular tight frame of

$$
 N=1+(d-1)^2/(\kappa-1)
$$

distinct lines in $\mathbb R^d$. Here a tight frame means that the equal-weight average of the unit line projectors is $I/d$. To prove necessity, group the atoms of a common law into antipodal pairs of masses $b_j,c_j$. Then $\Pr(s=-1)=2\sum_jb_jc_j\le\tfrac12\sum_j(b_j+c_j)^2=\tfrac12\Pr(s^2=1)$. Equality requires equal sign masses on every occupied atom pair. For $Y=s^2$, the second-moment bound on $\Pr(Y=1)$ is $2p_*$. It follows directly by bounding the indicator by $(Y-h_*)^2/(1-h_*)^2$ at $h_*=(d-\kappa)/(d(d-1))$. Equality forces $Y\in\{h_*,1\}$ almost surely and saturation of the cap. By continuity, every pair of support lines has squared dot equal to $h_*$ or one. The distinct lines are separated by a positive angle and hence finite. Testing isotropy on each line gives its mass $b_j+c_j=(1/d-h_*)/(1-h_*)=1/N$. Conversely the uniform signed frame law has an antipodal atom of mass $1/(2N)$ and meets the cap.

This equality criterion also applies when a different law is allowed at every threshold. Sphere probability measures with the stated moment conditions form a weakly compact set. For a sequence $a\uparrow1$, take a convergent subsequence of nearly extremal laws. At any fixed $b<1$, the closed event $s\le-b$ bounds the limiting upper probability by its probability under the limiting product law. Letting $b\uparrow1$ gives its antipodal atom. A fixed law with that atom gives the corresponding lower bound. Consequently a noninteger $N$ already forces a strict gap from (4) at fixed dimension.

A small equality example uses the six icosahedral lines in $\mathbb R^3$. Use $(0,1,\pm\phi),(1,\pm\phi,0),(\phi,0,\pm1)$, normalize, and give each sign equal probability, with $\phi^2=\phi+1$. The line projectors average to $I/3$, and every distinct squared dot is $1/5$. The cap is $9/5$ and the adverse probability is $1/12$ for $1/\sqrt5<a<1$, attaining (4). A regular simplex with independent fair signs gives another equality example in every $d\ge2$ at $\kappa=1+(d-1)^2/d$.

## A sharp fourth-moment constant in growing dimension

Take $d=4^m,\ m\ge1$. There exist $L=d/2+1$ orthonormal bases such that the absolute dot between vectors in different bases is $1/\sqrt d$. The construction below gives these real bases. Choose a basis with probabilities $\alpha_j$, then one of its $d$ vectors uniformly and a fair sign. The common law is centered and isotropic. Write $\eta=\sum_j\alpha_j^2$. For independent draws from this law the three possible values of $ds^2$ are $d,0,1$, with probabilities $\eta/d,\eta(1-1/d),1-\eta$. It follows that

$$
 \mathbb E(ds^2)^2=1+(d-1)\eta,\qquad
 \Pr(s<-a)=\frac{\eta}{2d}\quad(1/\sqrt d<a<1).
$$

Varying the weights continuously between uniform and a single basis realizes every $\eta\in[1/L,1]$. For each $3d/(d+2)\le\kappa\le d$, set $\eta=(\kappa-1)/(d-1)$. The attained mass is $(\kappa-1)/(2d(d-1))$, exactly $1-(d-\kappa)/(d(d-1))$ times (4). Thus for every fixed $\kappa\ge3$, along these growing dimensions and any $a\uparrow1$, (2) has sharp leading constant $(\kappa-1)/2$ on the $d^{-2}$ scale. Fixed $\kappa<3$ eventually violates the necessary moment floor. At $d=64,\kappa=3$ the attained probability is $1/4032$. The ratio to (4) is $3971/4032$. The threshold from the original panel gives (2) equal to $0.000253256011$. For $k>2$, (1) supplies an upper bound. The matching lower construction here applies to the fourth moment.

### Construction of the bases

Let $r=2m-1,\ q=2^r,\ F=\mathbb F_q$, and use the binary vector space $V=F\times\mathbb F_2$ of cardinality $d=2q$. Write $\tau$ for the field trace to $\mathbb F_2$. For each $a\in F$ define the alternating bilinear form

$$
 B_a((x,t),(y,z))=\tau(a^2xy)+\tau(ax)\tau(ay)+t\tau(ay)+z\tau(ax).
$$

Alternation follows from $\tau(w^2)=\tau(w)$. For $a\ne b$, put $c=a+b$. If $(x,t)$ lies in the radical of $B_a+B_b$, varying $z$ gives $\tau(cx)=0$. Then $\tau(ax)=\tau(bx)=e$ and varying $y$ gives $c^2x+(t+e)c=0$. The trace pairing is nondegenerate since $\tau(1)=1$ in odd extension degree. Thus $cx=t+e$. Taking its trace gives $t+e=0$, then $x=t=0$.

Choose a binary basis of $V$. For each $a$, form a quadratic $Q_a$ using the upper-triangular coefficients of $B_a$, so its polarization is $B_a$. Take the $d$ real vectors indexed by linear functionals $\ell$ with coordinates $d^{-1/2}(-1)^{Q_a(x)+\ell(x)}$ for $x\in V$. Character orthogonality gives an orthonormal basis. For distinct $a,b$, square the unnormalized cross inner product and write the second summation variable as $x+h$. Summing over $x$ cancels every term with $h\ne0$ by nondegeneracy of $B_a+B_b$. The term $h=0$ gives $d$, hence the normalized absolute dot is $1/\sqrt d$. Adjoining the coordinate basis gives the claimed $q+1$ bases. [Exact finite checks](iid.py)

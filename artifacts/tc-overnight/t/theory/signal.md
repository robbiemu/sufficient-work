# When different top sets give nearly the same centered update

A fixed-checkpoint diagnostic for [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). It uses a shared component of the selected updates and a bound on variation **within the group that can win**. In a tied softmax example, a parameter range alone guarantees centered cosine above $0.90$ before either ranking. Every within-label comparison can reverse. Even all individual scores and gradient norms miss a failure caused by correlations.

## A sharp test

Use Euclidean and Frobenius inner products, nonzero gradients for cosine scoring, and a common fixed tie rule. Write $G=[g_1,\ldots,g_N]$ for the full candidate gradients, $\bar g=G\mathbf1/N$, and $d_A=G\mathbf1_A/k-\bar g$ for a $k$-set $A$. Let $S,F$ be the head and full cosine selections. Suppose the following are guaranteed, with $1\le k\le m<N$.

* Both selections lie in the same $m$-element group $P$.
* There is a unit direction $v$ with $\langle v,d_A\rangle\ge L>0$ for every $k$-set in $P$.
* For every coefficient vector $z$ supported in $P$ with $\mathbf1^\top z=0$, $\|Gz\|\le \sigma\|z\|$.

These summaries suffice without knowing $S,F$. The last condition is an operator norm bound on the columns in $P$ after subtracting their group mean. The mean itself may be large. Put
$$
H=\min(k,m-k),\qquad T=\frac{\sigma^2 H}{2k^2}.
$$

**Theorem.** For $0<\rho<1$, these summaries alone guarantee $\cos(d_S,d_F)\ge \rho$ on all compatible panels iff
$$
L^2\ \ge\ \frac{1+\rho}{1-\rho}\ T.
$$
When $L^2\ge T$ the sharp lower cosine is $(L^2-T)/(L^2+T)$. Sharpness holds even requiring a projected head and an actual full-cosine selection.

**Proof.** Let $d_\pm=(d_S\pm d_F)/2$. The projection implies $\|d_+\|\ge L$ and both updates are nonzero. At most $H$ rows are exchanged. The contrast $(\mathbf1_S-\mathbf1_F)/(2k)$ has squared norm at most $H/(2k^2)$ and zero sum, giving $\|d_-\|^2\le T$. The dot is $\|d_+\|^2-\|d_-\|^2$. The product of the two norms is at most $\|d_+\|^2+\|d_-\|^2$, so a nonnegative dot gives the stated lower bound.

For sharpness take $S,F\subset P$ with $|S\setminus F|=H>0$. In three orthonormal coordinates let $v$ and the full query be the first axis. Use
$$
g_i=(a_i,\ u+\sigma z_i,\ 1),\qquad
z=\frac{\mathbf1_S-\mathbf1_F}{\sqrt{2H}},\qquad
a_i=\begin{cases}L&i\in P,\\ -mL/(N-m)&i\notin P.\end{cases}
$$
Take $\sigma>0$, $u>\sigma/\sqrt{2H}$. Project the query and candidates onto the span of $(1,1,0)$ and $(0,0,1)$ for the head. Head cosine increases strictly with $a_i+u+\sigma z_i$. Full cosine is negative off $P$ and decreases strictly with $z_i$ on $P$. If $H=k$ the two exclusive groups fill the two selections. Otherwise $P=S\cup F$ and the shared rows fill their remaining slots. Thus both cutoffs are strict, with the prescribed sets. Every group update has first coordinate $L$ and the within-group operator norm is $\sigma$. The two updates are $(L,\pm\sqrt T,0)$, attaining the displayed ratio even when it is negative. The cases $H=0$ or $\sigma=0$ give identical updates.

For a shared network realization, rotate to an orthonormal basis with the first two coordinates in the head plane. For a desired gradient $(x,y,t)$ in this basis, give the scalar predictor $\theta(x+\psi t)+\phi y$ the input $(x,y,t)$ and target $x-1$. At $(\theta,\phi,\psi)=(1,0,0)$ half squared error has the desired gradient, including on the query. The readout parameters are $\theta,\phi$. ∎

### Getting the summaries

One route takes $P$ to be the positive full numerators when there are at least $k$, and checks that the head also selects within $P$. A full query gradient and a directional derivative of the vector of candidate losses supply these numerators. With unit $v$ along that query, take the average of the $k$ smallest projected values in $P$ minus the whole-pool average. This is the exact best $L$ along $v$. A different axis costs another directional pass unless structure already supplies its projections. Charge these passes, all forwards, the head work, the group test and fallback. No full candidate norms are needed for these steps. The theorem also permits a certified upper bound on $|S\setminus F|$ in place of $H$ for sufficiency.

The main cost question is $\sigma$. Directly forming a centered Gram can cost more than scoring. An alternative for a trainable affine block with gradient $D_i A_i^\top$ is to use the known input columns $A_i$ and cotangent bounds $\|D_i\|_F\le b_i$. Then
$$
\left\|\sum_{i\in P}z_i D_iA_i^\top\right\|_F
 \le \|[A_i]_{i\in P}\|_{\rm op}
     \left(\sum_{i\in P} z_i^2 b_i^2\right)^{1/2},
$$
by horizontal concatenation. One may subtract a common block on every row before bounding if the differences admit such a factorization. Add bounds for uses of the same parameters before combining disjoint parameter blocks in quadrature. The cost and tightness of getting the cotangent bounds matter. The tied example below obtains $\sigma$ directly because the remaining columns are orthogonal. With only independent row deviations bounded by $D$, summing $2H$ deviations permits $\|d_-\|\le DH/k$. Orthogonality improves this to $D\sqrt{H/2}/k$. Thus when $H=k$ the squared error term decays as $1/k$ even if no row is shared.

## A tied softmax classifier

There are $N=4k$ examples, $k=16$ for the replay, and a distinct query. The $M=N+1$ source tokens and two answer tokens $A,B$ form the vocabulary. Source $i$ has sign $s_i=+1$ on the query and first $2k$ candidates, $-1$ on the rest. The correct answer is respectively $A$ or $B$. Train both the tied embedding $E$ and a dense middle matrix $C$. For token $i$ let $X_i$ be its embedding (row $i$ of $E$ transposed). Use hidden vector $h_i=CX_i$ and cross-entropy on logits $(\log 2)Eh_i$. Divide all gradients by the same positive $\log 2$.

Take mutually orthonormal hidden directions $e,b,v,f,x_i,y_i$ with one $x_i,y_i$ pair per source. Set
$$
X_i=e+s_i b+t_i x_i,\quad X_A=\bar X-2v,\quad X_B=\bar X+2v,\qquad
\bar X=M^{-1}\sum_{\text{sources}}X_i,
$$
$$
Ce=f,\quad Cb=-v/2,\quad Cf=v/2,\quad Cx_i=(a_i/t_i)y_i,
$$
and zero on the remaining directions. Use $1\le a_i\le 11/10$, $9/10\le t_i\le1$. Here $v$ names a hidden coordinate, separate from the diagnostic axis above. The source features $h_i=f-s_i v/2+a_i y_i$ give scaled logits $Eh_i$ of $s_i,-s_i$ on the answers and zero elsewhere. Every correct answer is the unique argmax.

Write $\delta_i$ for a vocabulary basis vector, $d=(\delta_B-\delta_A)/2$, $c=2/(2M+5)$, $\beta=(2M+2)/(2M+5)$ and $r$ for the vector equal to $c$ on sources and $-Mc/2$ on both answers. The softmax residual is $r_i=r+s_i\beta d$. Since $E^\top r=0$ and $E^\top d=2v$, the head and full gradients are
$$
H_i=r_i h_i^\top,\qquad
g_i=(H_i+s_i\beta\delta_i(f-b)^\top,\ 2s_i\beta vX_i^\top).
$$
The readout and lookup terms have inner product $s_i\beta c\ne0$. Dropping this cross term gives incorrect norms.

**Why averaging works.** Expand $g_i=g_*+s_i w+u_i$ with
$$
\begin{aligned}
g_*&=(r f^\top-\tfrac{\beta}{2}d v^\top,\ 2\beta v b^\top),\\
w&=(\beta d f^\top-\tfrac12 r v^\top,\ 2\beta v e^\top),\\
u_i&=(a_i r_i y_i^\top+s_i\beta\delta_i(f-b)^\top,\ 2s_i\beta t_i v x_i^\top).
\end{aligned}
$$
The $u_i$ are mutually orthogonal and orthogonal to $w$. Also $g_*^\top w=0$, $g_*^\top u_i=s_i\beta c$. Put $R=\|r\|^2$, so $R-\beta^2/2=-2/(2M+5)^2$. Then
$$
B_0=\|g_*\|^2=R+33\beta^2/8,\quad W=\|w\|^2=R/4+9\beta^2/2,
\quad D_i=\|u_i\|^2=(R+\beta^2/2)a_i^2+\beta^2(2+4t_i^2).
$$

For the distinct positive query $q$, the head dot is $(R+s_i\beta^2/2)(1+s_i/4)$ and the full dot is $B_0+s_i W+(1+s_i)\beta c$. Both have sign $s_i$ since $B_0-W=3(R-\beta^2/2)/4<0$. Thus both selections must be in the $2k$ positive rows $P$. Every centered selection in $P$ projects to $\sqrt W$ along $w/\sqrt W$ by balance of the signs. For contrasts supported in $P$ the two common terms cancel so one can take $\sigma^2=\max_i D_i<15\beta^2/2$. Since $W>9\beta^2/2$, at $k=16$ the lower cosine exceeds $91/101$ even for disjoint selections. This check uses only the architecture, parameter ranges and counts.

**Why rankings can disagree.** The head squared norm is $(R+\beta^2/2)(5/4+a_i^2)$ and the full squared norm is $B_0+W+D_i+2s_i\beta c$. Therefore the positive class ranks by increasing $a_i$ for the head and increasing $D_i$ for the full model. The negative class reverses each of these rules. With $\eta_i=i/[10(N+1)]$ on candidates $1,\ldots,N$, set $a_i=1+\eta_i$ and use $a_q=t_q=1$. At $t_i=1$ the two rankings agree. At $t_i=1-\eta_i$ the $D_i$ strictly decrease since $R+\beta^2/2<\beta^2$. Each within-class pair reverses. Top-set recall is zero and Kendall $\tau=1/(4k-1)$. In fact at fixed head features the $t_i$ can impose any order within each class. With $\kappa=(R+\beta^2/2)/\beta^2$, the attainable interval for $D_i/\beta^2-2=\kappa a_i^2+4t_i^2$ contains $[4.5,4.8]$ for every $i$. Throughout these changes the query gradient and all full numerators stay fixed.

## Boundary invisible to all individual scores and norms

In the reversal example add a hidden direction $z$ with $Cz=0$. Add $p_i z$ to each $X_i$, with $p_q=0$. In the first setting use $p_i=16s_i$ on the candidates. In the second, in four successive groups of $k$ candidates each, use $+16,-16,+16,-16$. Both sums vanish so the answer embeddings stay fixed. The new gradient component in $C$ is $2s_i\beta p_i v z^\top$, perpendicular to every old component. All hidden vectors $h_i$, logits, head gradients and the query gradient stay fixed. Both settings add $1024\beta^2$ to each candidate squared norm, preserving the two rankings and giving identical full scores across settings.

In the first setting the extra term is common and disappears upon centering. In the second its population mean is zero and the two selections add opposite vectors of norm $32\beta$. Each original squared update norm is at most
$$
W+\max_i D_i(1/k-1/N)<5\beta^2
$$
by orthogonality at $k=16$. Thus the second cosine is at most $(5-1024)/(5+1024)<-0.99$. In particular, identical full-score and per-example norm diagnostics can give opposite answers to the alignment question. The second setting violates the earlier within-group variation bound.

## Scope and replay

Run `python3 -B signal.py` and compare `signal.txt`. The standard-library replay tests 656 sharp examples. For the tied networks it forms the sparse gradients from the two parameter matrices, checks a forward differential, and compares exact signed squared cosines. The only decimal reporting uses integer truncation. No checkpoint or trial results enter.

The tied construction is a structured family with source-specific coordinates and two labels. It demonstrates a mechanism and its failure, with no frequency claim for trained language models. With the parameterization promised, checking the counts and ranges takes $O(N)$ scalar work and zero full probes. A direct full scorer can exploit the same identities in linear work to find its cutoff. Verifying the structure from arbitrary dense matrices would require additional work. The statistic uses full selected means and exact pool centering at a fixed checkpoint. Smaller random minibatches, optimization trajectories and rounded-gradient guarantees are separate questions. A practical follow-up is to estimate how tightly forward activations bound within-label variation after removing shared components, charging all reverse information used to obtain the bound.

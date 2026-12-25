# When a normalized classifier preserves a full-gradient ranking

At one checkpoint, compare the output-layer and full-gradient cosine rankings against the same validation loss. In this family a number available from logits and a label controls both scores. For several answer variants on one input the order can reduce to sorting the answer probabilities. A single additional trainable scalar can break that result and make the centered updates point more than a right angle apart.

This is a structural case of the diagnostic in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). The exact identities require a specified validation geometry. The last test also works without that geometry.

## The model and the query

Let a trainable encoder produce $z=z_\theta(x)\ne0$ in dimension $d\ge2$. Use $h=z/\|z\|$, scores $\ell=Wh$, probabilities $p=\operatorname{softmax}(\tau\ell)$ for fixed $\tau>0$, and hard label $y$. The $C\ge2$ rows of $W$ are a separate trainable readout with no bias. Use Euclidean parameter coordinates, cross-entropy, fixed inputs and a differentiable checkpoint. Divide all gradients by $\tau$. For $r=p-e_y$, $J=D_\theta z$ and $P_h=I-hh^\top$, the two blocks are
$$
 H=rh^\top,\qquad b=J^\top P_h W^\top r/\|z\|.
$$
The head uses $H$ and the full model uses $(H,b)$. In particular the readout parameters are unconstrained during differentiation.

For the exact identities assume
$$
 WW^\top=\lambda^2 P,\qquad P=I-\mathbf1\mathbf1^\top/C,\qquad\lambda>0.
$$
This is a centered regular simplex, requiring $d\ge C-1$. The validation loss is an equally weighted mean with equal counts for each class and normalized feature
$$
 h=u_y=W^\top e_y/(\lambda\sqrt{1-1/C})
$$
for each of its labels. The examples are held fixed during differentiation. These conditions can be supplied by construction or checked in the validation forward pass.

All nontarget probabilities on a validation example are the same number $p_0$ independent of label, since $Wu_y$ is a common multiple of $Pe_y$. Hence $r=-Cp_0 Pe_y$. The vector $W^\top r$ is parallel to $h$ and $P_h$ kills it. The validation gradient has zero encoder block and head block $-p_0 W/(\lambda\sqrt{1-1/C})$, using $PW=W$. Its unit direction in the head is $-W/(\lambda\sqrt{C-1})$.

## The score identity

On a candidate compute
$$
 s=-\frac{r^\top\ell}{\lambda\|r\|}.
$$
As $\|W^\top r\|=\lambda\|r\|$, we have $|s|\le1$ and
$\|P_hW^\top r\|^2=\lambda^2\|r\|^2(1-s^2)$.
When this tangent vector is nonzero, let $n$ be its unit direction and put $\kappa=\|J^\top n\|/\|z\|$. At zero the value of $\kappa$ is immaterial. The two cosine scores are exactly
$$
 R=\frac{s}{\sqrt{C-1}},\qquad
 F=\frac{1}{\sqrt{C-1}}\frac{s}{\sqrt{1+\lambda^2\kappa^2(1-s^2)}}.      \tag{1}
$$
For fixed $\kappa$ the derivative of $\sqrt{C-1}F$ in $s$ is
$(1+\lambda^2\kappa^2)/(1+\lambda^2\kappa^2(1-s^2))^{3/2}>0$.

Thus a common gain $\kappa$ guarantees identical weak orders, including ties, no matter how large the gain. This does not require computing $J^\top n$ on any candidate. Below are conditions on the architecture that give the gain or make its value unnecessary. The sign of each score always agrees, even with varying gains. For a strict cutoff at zero the label and logits alone settle every row.

With a common tie rule, matching top sets give identical updates. For a centered comparison use the mean of the selected **full** gradients minus the population mean. Its cosine with itself is one when nonzero. For example, unequal selected and population means of $\|r\|s$ prove nonvanishing by projection on the validation direction.

## Several answers on one forward input

For a prompt with candidate labels scored on exactly the same forward input, require $\|J^\top n\|/\|z\|$ to be constant across unit tangent directions at this prompt. This holds if $P_h J J^\top P_h$ is a scalar multiple of $P_h$. The scalar may change arbitrarily between prompts. Under this condition **both methods rank the offered answers from highest to lowest predicted probability within each prompt**, with equal probabilities tied.

Indeed, put $Q=\sum p_j^2$ and $E=\sum p_j\log p_j$. Apart from a positive factor the head score at $t=p_y$ is
$$
 \frac{\log t-E}{\sqrt{1+Q-2t}}.
$$
Its derivative has the sign of $1+Q-2t+t(\log t-E)$. Since $E\le\log Q$ by Jensen's inequality, this is at least
$$
 (1-t)+Q\big[1-t/Q+(t/Q)\log(t/Q)\big]>0
$$
on the interval of probabilities. The denominator is positive there, including at the largest probability. Equation (1) transfers the order to full gradients. Equivalently one may sort just the unscaled logits for the offered answers.

This proves a selection rule for separate quotas per prompt. It does not compare two prompts with different gains. For a single prompt with $m$ distinct labels, each offered once, and any proper selection of $k\ge1$ of them, the squared head norm of the centered update is exactly $1/k-1/m$. The shared probability vector cancels and $\|h\|=1$. This certifies centered cosine one without a reverse pass. With several prompts the centered contributions may cancel, so a nonvanishing check is still needed.

### One scalar breaks the prompt rule

Take $C=d=3$, $W=P$, $\tau=\sqrt5\log 2$, and train a scalar $a$ at zero in $z=x+a v$ where $v=(1,-2,-14)^\top/4$. Use the prescribed validation inputs $x=u_y$. Offer all three labels on $x=(2,1,0)^\top/\sqrt5$. The probabilities are $(4,2,1)^\top/7$. Since $v\perp x$ the encoder contribution for each label is $v^\top r$, equal to $0$ and $3$ for labels 2 and 3. The first label has positive score and both others have negative score under both maps.

For labels 2 and 3, respectively, the squared head scores multiplied by $C-1$ are $3/70,5/14$. The corresponding full values are $3/70,20/497$. Since $20/497<3/70$, the second place changes from label 2 to label 3. For $k=2$ the centered head coefficient vectors are $(-1,-1,2)^\top/6$ and $(-1,2,-1)^\top/6$. Their dot is $-1/12$. Their scalar encoder components are $-9/8,3/8$, so the centered full dot is $-1/12-27/64<0$. The inputs, probabilities and readout are identical if $v$ is replaced by zero.

Even an arbitrarily small departure from scalar tangent gain can flip a strict comparison when margins shrink. Start with $x=(1,1,0)^\top/\sqrt2$ at the same temperature, and write $p=(b,b,c)$ at this input. Take $v=\varepsilon(1,-1,-1/c)^\top$ for any $\varepsilon>0$. Then $x^\top v=0$, $p^\top v=-\varepsilon$, and the two tied positive head scores at labels 1 and 2 have respective scalar gradients $-2\varepsilon,0$. Full strictly prefers 2. Perturb the normalized input slightly towards label 1. The head now strictly prefers 1 while the full comparison persists by continuity.

## An exact robustness radius for answer variants

There is also a sharp test when the encoder can stretch different directions differently. At one prompt suppose only $\|J\|_{\rm op}\le c$ is known about the derivative. Allow any such matrix with at least one column. Define
$$
 n_i=\|r_i\|^2,\qquad a_i=-r_i^\top\ell,\qquad
 t_i=P_hW^\top r_i/\|z\|
$$
for its label variants. Full ranking uses $a_i/\sqrt{n_i+\|J^\top t_i\|^2}$, omitting a common positive factor. No $t_i$ need be formed. The necessary products are
$$
 t_i^\top t_j=
 \frac{\lambda^2(Q-p_{y_i}-p_{y_j}+\mathbf1_{y_i=y_j})-a_i a_j}{\|z\|^2}.    \tag{2}
$$
Here $Q=\sum p_l^2$ as before.

Signs and two zeros are settled directly. For equal nonzero signs $\sigma=\operatorname{sgn}(a_i)=\operatorname{sgn}(a_j)$, compare by the sign of
$$
 D_0+\operatorname{tr}(JJ^\top T),\qquad
 D_0=\sigma(a_i^2 n_j-a_j^2 n_i),\qquad
 T=\sigma(a_i^2 t_jt_j^\top-a_j^2 t_it_i^\top).
$$
A positive result means $i$ wins. The exact minimum and maximum are $D_0+c^2\eta_-$ and $D_0+c^2\eta_+$ where
$$
 A=a_i^2\|t_j\|^2,\quad B=a_j^2\|t_i\|^2,\quad E=a_i a_j t_i^\top t_j,
 \qquad \eta_\pm=\frac{\sigma(A-B)\pm\sqrt{(A+B)^2-4E^2}}2 .
$$
Indeed $T$ is the difference of two rank-one positive semidefinite forms, up to sign. Its two eigenvalues on the relevant plane, padded by zero if needed, have sum $\sigma(A-B)$ and product $E^2-AB$. There is at most one negative and one positive eigenvalue. In the eigenbasis every diagonal of $JJ^\top$ lies in $[0,c^2]$. A single column of $J$ along a favorable unit eigenvector with norm $c$ attains the appropriate extreme. Zero attains an extreme when the relevant eigenvalue vanishes. One shared trainable gate at zero can realize any such column.

For a strict head comparison require the minimum to be positive. For a head tie require both extremes to vanish if preserving the weak order. To preserve just the ID order, equality in a minimum is allowed when the preferred row has the better ID. Checking adjacent pairs in the head order is necessary and sufficient for universal order agreement. Every failed pair has a witness even though a single matrix need not attain every pairwise extreme at once. For universal top-set agreement one can instead check every insider against every outsider. After the shared sums of logits and probabilities, each pair takes bounded scalar work. The order test needs only linearly many such checks after sorting.

### Why using the same prompt matters

Return to the three-label example. To make label 3 strictly beat label 2 requires
$$
 49\big(9\|J^\top t_3\|^2-100\|J^\top t_2\|^2\big)>3696 .
$$
By (2) the two squared lengths for $t_2,t_3$ are $201/245,36/49$ with dot $-6/49$. Treating the two body lengths independently allows the left side to reach $324c^2$. The true maximum is $\gamma c^2$ where $\gamma$ is the positive root of $x^2+3696x-1270080=0$, strictly between 316 and 317. At $c^2=23/2$, the independent bound allows reversal while the exact test certifies the entire ranking. At $c^2=12$ a single column $(17/70)(1,-2,-14)^\top$ meets the bound and strictly reverses the pair. These conditions are sharp for the stated matrix uncertainty. A particular trained network may impose further restrictions on $J$.

## A complete test for an arbitrary trainable linear encoder

Suppose $z=Ux$ with all entries of $U$ trained, $U$ of full row rank, and the input allowed to range over all $x$ with $Ux\ne0$. These inputs can be frozen representations. Then $J^\top n=nx^\top$ and $\kappa=\|x\|/\|Ux\|$. This always gives the preceding prompt rule. For **all** inputs and labels together the two weak orders coincide if and only if $U$ is square and satisfies the following condition.

* For $C\ge3$, $UU^\top$ is a positive scalar multiple of the identity.
* For $C=2$, with $S$ the line spanned by the rows of $W$ and $P_S$ its orthogonal projector, $(UU^\top)^{-1}=aP_S+b(I-P_S)$ for $a,b>0$.

**Proof.** There exist normalized features with $0<s<1$. For a fixed label $y$, $s$ goes continuously from 1 to $-1$ on a spherical path from $u_y$ to $-u_y$. If $U$ has a nontrivial kernel, adding a sufficiently large kernel vector to an input at one such feature keeps the head score and changes $\kappa$, breaking that tie. Full row rank now implies $U$ is square.

Put $A=(UU^\top)^{-1}$, so $\kappa^2=h^\top A h$. Let $S$ be the row span of $W$. Every permutation of the classes acts by an orthogonal map $T$ on $S$, with $WT=\Pi W$ there for the permutation matrix $\Pi$. Indeed $W/\lambda$ is an isometry from $S$ onto $\mathbf1^\perp$. Extend $T$ by any orthogonal map on $S^\perp$. Simultaneously applying $T$ and permuting the label keeps $s$ unchanged. At $0<s<1$, equal full scores force $h^\top A h=h^\top T^\top A T h$. This holds on an open spherical patch and hence on its open cone by homogeneity. The quadratic forms are identical.

Reflections of the entire complement remove the cross block, and arbitrary rotations and reflections make its block scalar. The restriction to $S$ is scalar as well. Indeed $WAW^\top$ is invariant under all class permutations, so it has constant diagonal and constant off-diagonal and annihilates $\mathbf1$. Consequently $A=aP_S+b(I-P_S)$, omitting the second term when $S$ is the entire space.

For $C\ge3$, a spherical path from $u_y$ to $-u_y$ exists within $S$, so every $0<t<1$ occurs as $s=t$ on a unit vector in $S$. When the complement is nontrivial, $t u_y+\sqrt{1-t^2}\,v$ with a unit $v\perp S$ also gives $s=t$ because the wrong logits are all equal. Equality of full scores gives $a=at^2+b(1-t^2)$, forcing $a=b$. A scalar $A$ suffices by (1).

For $C=2$, $s^2=\|P_S h\|^2$, so $\kappa^2=b+(a-b)s^2$. The derivative of $s/\sqrt{1+\lambda^2[b+(a-b)s^2](1-s^2)}$ has the sign of $1+\lambda^2[b+(a-b)s^4]>0$. This proves sufficiency in the binary case too. ∎

For a strict failure take $C=d=2$, $W$ with rows $\pm e_1^\top/\sqrt2$, $U^{-1}=\left(\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\right)$, and features $h_A=(4,3)^\top/5$, $h_B=(20,-21)^\top/29$, both carrying the first label. Use $x=U^{-1}h$ on candidates and prototypes. The head prefers $4/5$ to $20/29$, while the squared full scores are $400/1147$ and $336400/902203$ respectively, so the full order reverses. Replacing the shear 1 by any positive number still permits a strict reversal. First compare $(4,3)^\top/5$ with $(4,-3)^\top/5$. The positive second coordinate gives strictly larger gain and worse full score at this tie. Lower the first coordinate of the latter unit vector slightly.

## Beyond a single layer

Consider square trainable layers $a_j=\phi_j(U_j a_{j-1})$, $a_0=x$, $a_L=z$. At the checkpoint let $U_j=c_j O_j$ for $c_j>0$ and orthogonal $O_j$. Let each $\phi_j$ be a fixed coordinate permutation locally at the observed input, allowing different permutations at different inputs. For example, keep the first coordinate and swap channels 2 and 3 when the first is negative. This map is differentiable on each open branch. Its inverse is itself. It can produce all the validation prototypes used in the replay. A last stage that globally sorts a pair of coordinates strictly, followed only by an invertible linear map, puts every normalized output in an open half-space and cannot produce a balanced simplex. All matrix entries are differentiated freely.

Starting a reverse pass at a unit $n$, the matrix gradient at layer $j$ would have norm $\|a_{j-1}\|\prod_{t>j} c_t$, since transposed permutations and orthogonal maps preserve norms. Dividing its square by $\|z\|^2$ gives $c_j^{-2}$. The blocks are disjoint, so $\kappa^2=\sum_j c_j^{-2}$ at every input. This proves global order preservation in a nonlinear network with no candidate reverse passes.

For more general layers of the same displayed form with disjoint trainable matrices, suppose certified bounds $m_j,M_j$ on the smallest and largest singular values of $U_j$ and $d_j,D_j$ on the local activation derivatives are available. Use square dimensions here. Products of the bounds give forward-computable limits on $\kappa^2$,
$$
 \sum_j\frac{\|a_{j-1}\|^2 d_j^2}{\|z\|^2}\prod_{t>j}(m_t d_t)^2
 \ \le\ \kappa^2\ \le\
 \sum_j\frac{\|a_{j-1}\|^2 D_j^2}{\|z\|^2}\prod_{t>j}(M_t D_t)^2 .
$$
The derivatives in this expression are singular value bounds. They can depend on the forward activations. A ReLU layer away from zero permits $d_j=0,D_j=1$. These are bounds from the hypothetical reverse recursion, with no actual cotangent evaluation. Reused parameter blocks would require accounting for cross terms.

## A fallback without exact validation symmetry

Keep the normalized model but allow arbitrary $W$ and validation examples. Suppose
$\alpha^2 P\preceq PWW^\top P\preceq\beta^2 P$. Taking $\alpha=0$ is allowed. For a row put $u=-r^\top\ell/\|r\|$ and use lower and upper tangent gain bounds $K_-,K_+$ valid for every unit tangent direction. The ratio $t=\|b\|/\|H\|$ satisfies
$$
 K_-\sqrt{\max(0,\alpha^2-u^2)}\ \le t\le\ K_+\sqrt{\beta^2-u^2}.
$$
Indeed $r$ has zero sum and projection on the tangent plane subtracts exactly $u^2\|r\|^2$ from $\|W^\top r\|^2$. This uses logits, labels and bounds, with no multiplication of each residual by $W^\top$.

Let the validation mean head gradient be $q_H\ne0$. Bound $\|q_b\|/\|q_H\|$ above by $E_q$ using the mean of the validation upper bounds on $t\|H\|$ divided by $\|q_H\|$. For each candidate set $R=\cos(q_H,H)$. An interval for its full key, omitting the common query normalization, comes from
$$
 \min_t\frac{R-E_q t}{\sqrt{1+t^2}},\qquad
 \max_t\frac{R+E_q t}{\sqrt{1+t^2}}.
$$
Use the allowed ratio interval. Endpoints and any interior stationary points suffice, because the derivative numerators are $\pm E_q-Rt$. This follows directly by Cauchy–Schwarz. For actual full cosine cutoffs retain the query factor as well, enclosing it in $[1/\sqrt{1+E_q^2},1]$ and taking all endpoint products. Under the exact query assumptions the factor is one and (1) gives the intervals directly.

For strict cutoff $c$, accept if the lower bound exceeds $c$, reject if the upper bound is at most $c$, and score the rest exactly. For ranking, strict separation of every adjacent pair in the proposed order suffices. Separation of the $k$ insiders from the rest suffices for the top set. Equalities can be handled by the stipulated common key or by fallback. Loose bounds can leave every row unresolved. A separate [centered direction test](normalized-direction.md) allows different sets.

## Work and limitations

Count distinct inputs rather than labels when the encoder forward can be shared. With $M$ distinct candidate inputs, $N$ offered labels, and $V$ validation inputs, the general procedure pays for $M+V$ encoder forwards, normalization and logits, plus computing or checking the promised structural bounds. The exact prototype case requires no validation reverse. The fallback with unknown query pays for its head mean, and for a validation backward sweep if exact full scores are needed. A batched sweep still processes the participating rows. Retain activations for reuse or charge any repeated forwards. Selection produces indices. Applying an update or explicitly measuring the population mean incurs its own costs.

For dense readouts the forward logit work is $O((M+V)Cd)$. With a simplex query, $\sum p_j\ell_j$ and $\sum p_j^2$ cost $O(C)$ per distinct input, giving each $s$ in bounded scalar work. A within-prompt order alone only needs the offered logits. A general query head matrix can cost $O(VCd)$ to form and $O(MCd+N)$ for its contractions after grouping by input. One direct verification of the readout identity costs $O(C^2 d)$, and testing scaled orthogonality of a square $d$-wide layer costs $O(d^3)$ by dense multiplication. Spectral envelopes must be supplied or computed, for example with conservative norm bounds. With these supplied the layer products take linear work in the number of layers per input in addition to activation norms. Sorting all rows costs $O(N\log N)$ comparisons. Strict cutoff checks cost linear time in the number of scores.

At a cutoff with $A$ ambiguous rows the screen leaves $A$ exact row scores and resolves $N-A$ without them. Reverse work for those $A$ depends on the implementation. An ordinary per-label full scorer differentiates each loss, but a competitive comparator also shares forwards, can reuse a basis of at most $C-1$ residuals per prompt, and may contract the tangent metric directly. For the linear and scaled-orthogonal examples even exact full scores are available from the same forward identities. These are savings in required derivative information, without a runtime claim against a comparator exploiting the same structure.

The exact setting suits a normalized classifier with a small number of classes and a specially aligned validation set. It does not describe an arbitrary language model with more tokens than feature dimensions, tied weights or a changing optimizer. The estimates are about exact derivatives. Issued floating-point decisions need verified error bounds or a separate numerical convention.

Run `python3 -B normalized.py` and compare [the recorded output](normalized.txt). The rational replay checks score formulas against explicit parameter gradients, the strict failures and the centered examples. These reverse calculations are verification work, separate from the proposed screens. A practical next question is whether forward spectral bounds and nearly radial validation gradients leave enough separated decisions to repay the setup and fallbacks.

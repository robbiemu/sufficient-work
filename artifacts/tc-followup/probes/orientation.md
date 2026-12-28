# What random residual orientations would predict

A certified failure of worst-case inference need not mean the actual update is bad. A natural explanation is that most unobserved parts do not line up with each other. This gives a **falsifiable conditional model**. The model is stronger than just high ambient dimension.

Hold fixed the measured query projections, lengths and the choices of sets. A visible projection can include any previously acquired orthogonal block. Write the candidates as $g_i=v_i+r_i u_i$ with known visible vectors $v_i$, nonnegative residual lengths $r_i$ and unseen unit vectors $u_i$ in a common orthogonal complement. Make the following assumptions **conditional on every observation used to pick the lists**. The $u_i$ with positive $r_i$ are independent, mean zero and have second moments $K_i=\mathbb E[u_iu_i^\top]$ satisfying $\operatorname{tr}(K_iK_j)\le1/d$ for distinct rows. Equal isotropic directions in $d$ dimensions suffice. With common covariance $K$ one may take $d=1/\operatorname{tr}K^2$. This number can be small even for a billion parameters. Shared answer labels, duplicate inputs and conditioning on a head gradient can violate the assumptions.

For two coefficient vectors $c,b$ and a Gram $H$ use the notation
$$
 X=c^\top Hc,\quad Y=b^\top Hb,\quad Z=c^\top Hb.
$$
For the two centered updates use $c_i=\mathbf1\{i\in S\}-1/4$ and $b_i=\mathbf1\{i\in F\}-1/4$. For arbitrary set sizes subtract their respective fractions. Define
$$
 H_0=[\langle v_i,v_j\rangle]_{ij}+\operatorname{diag}(r_i^2),
 \qquad \gamma_0=Z_0/\sqrt{X_0Y_0}.
$$
Subscript zero means evaluation on $H_0$. This is the angle obtained by attaching mutually orthogonal residuals. It is a ratio of expected moments. It need not equal the mean observed cosine. Abstain on zero denominators.

For any positive trial $\lambda$ fixed from the observations let
$$
 J=cb^\top+bc^\top-\rho(\lambda cc^\top+bb^\top/\lambda),
 \quad\mu=\langle J,H_0\rangle,\qquad
 V_1=4\sum_{i<j}J_{ij}^2 r_i^2r_j^2.
$$
If $\mu>0$, the probability of an undefined update or centered cosine below $\rho$ is at most
$$
                    \frac{V_1}{V_1+d\mu^2}.                       \tag{13}
$$
Indeed $\langle J,H\rangle$ for the actual Gram has mean $\mu$. Its centered terms are $2J_{ij}r_ir_j\langle u_i,u_j\rangle$ over unordered pairs. Distinct terms have covariance zero by conditioning on the common index, if any. The second moment of a pair's dot is $\operatorname{tr}(K_iK_j)$. This proves the variance bound $V_1/d$. A positive linearized margin implies defined directions and cosine above threshold by AM–GM. Cantelli's inequality gives (13), including the zero-variance case. One proof of Cantelli bounds the event $M\le0$ by $(M-\mu-a)^2/(\mu+a)^2$ in expectation for $a\ge0$ and optimizes over $a$. Use $\lambda=\sqrt{Y_0/X_0}$ for the simple predictor below. Then $\mu=2\sqrt{X_0Y_0}(\gamma_0-\rho)$. At fixed positive margin, bounded $V_1$ and growing effective dimension, errors vanish. Negligible margin or a coherent hidden direction can prevent that conclusion.

## The same argument for ordering

When the query has a residual as well, with the same conditional assumptions, consider signed differences of two full cosine scores. For a fixed query indexed $q$, let $a_i=e_i/\|g_i\|$ and $a_q=e_q/\|g_q\|$, with $e_i$ coordinate indicators on the enlarged sample. For a desired predecessor $i$ and follower $j$ take $J=[(a_i-a_j)a_q^\top+a_q(a_i-a_j)^\top]/2$. Then $\langle J,H\rangle$ is their score gap. Formula (13) bounds the chance of a reversal or tie when the baseline gap is positive. Use one otherwise. Summing gives an upper bound on expected inversions, without independence of the reversal events. Markov at 505 gives a bound on missing the 64-row Kendall target. The cutoff version can count inverted cross-cut pairs and use the fact that missing $h$ of the $k$ proposed winners forces at least $h^2$ such inversions. Where the query is already fully visible and residuals orthogonal to it, these pair decisions are deterministic.

The ordering argument does **not** permit conditioning again on an unobserved winner set and using (13) for its direction. One may instead include the full query in the visible space and assume the direction model conditional on all its dots. Those observations cost work. In a deployment using pre-existing dot caches, obtaining the missing angle becomes the separate decision. A single worst-case counterexample and a small conditional risk can coexist. Neither number describes false assurance among releases on an unknown mixture of distributions.

## An explicit failure of the model

For four candidates and singleton sets $\{1\},\{2\}$ take visible values $29/10,29/10,-29/10,-29/10$ and residual lengths $1,1,0,0$. Make $u_2=-u_1$ with a uniform spherical $u_1$ in a large dimension. Both marginals are isotropic. The true centered angle is always $(841-100)/(841+100)<4/5$. Under the independent-orientation model the squared hidden contributions would instead have expectation $10/16$ on the diagonal and $-6/16$ off it. Consequently $\gamma_0=(841/100-6/16)/(841/100+10/16)>4/5$. Formula (13) with the modeled covariance decays to zero. The observation of equal, high-dimensional marginal spreads alone cannot justify the assurance.

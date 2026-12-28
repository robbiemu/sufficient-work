# The same classifier function can force 31 and 62 probes

A predictor's forward behavior, even on **all** inputs, need not determine when its output-layer gradient ranking is faithful. Consider Euclidean gradients, 64 candidates, 16 winners, and coverage one on every perfect set. Allow false assurance at most $1/20$ on **each fixed failing panel**. Keep the [adaptive full-gradient oracle](finite-keys.md#rules-and-upper-bounds-on-cost). The familiar sharp caps still hold inside one orbit of reparameterizations.

| Promise to be assured | Least worst-case candidate probes |
|---|---:|
| At least 12 hits | 31 |
| Exact membership | 62 |
| Centered update cosine at least 0.8 | 62 |
| Raw update cosine at least 0.8 | 62 |

**Strengthening.** Keep the labeled dataset, the entire input-to-logit function, every intermediate forward activation, every raw readout gradient and the entire query gradient fixed. Every candidate gradient has known unit norm. Between any two instances the inner change of coordinates is a shear with distance at most $2^{-12}$ from identity in operator norm. The trainable weights, exact loss gradients and full cosines can all be represented in binary32. One version has balanced labels, no training errors and two distinct confidence levels. Another uses only dyadic linear operations before the logistic loss at zero logit.

These are worst cases with very small score margins. The tester sees the specified common information and may probe full gradients. The changed parameter entries themselves are **not** among the common observations. Reading them, differentiating through the hidden layer at unprobed points or obtaining general linear combinations of gradients could reveal more. The example is a finite binary classifier. It is not a lower bound for all white-box diagnostics on a pretrained transformer.

## One family of gradients

Number the candidate examples from 1 to 64. Set
$$
 D=2^{22},\quad R=1/D,\quad \delta=2^{-7},\quad \ell=2^{-6},
 \qquad a_i=\delta\,\mathbf1_{\{i\le16\}}+i\,2^{-21}.
$$
Choose a full score level $\tau_i=j_i R/2048$ with $1\le j_i\le1064$. Put $t_i=3\tau_i/2$. The hidden coordinates, in disjoint groups, are as follows.

* A coordinate with coefficient $-a_i/2$.
* A variable block $v_i$, beginning with $t_i$, of length $\|v_i\|=R$.
* Two cancellation axes. Let $s_i$ be a signed unit vector on the first axis for insiders $1,\ldots,16$ and the second for outsiders. Give each stratum equal numbers of the two signs.
* A fixed completion block $z_i$, a private block of dimension 64 and an extra coordinate denoted by $*$.

With row vectors written in this order form the $64$ rows of a matrix $A$,
$$
 A_i=(-a_i/2,\ v_i,\ (h_i/D)s_i,\ z_i,\ \ell e_i^\top,\ \delta).
$$
Use the largest integer $h_i$ with
$$
 h_i^2\le D^2[1-5a_i^2/4-2\delta^2-2\ell^2-R^2].
$$
The right side is integral since $Da_i$ is even. Give $z_i$ squared length equal to the unused integer divided by $D^2$. For both completions one has an explicit dyadic rule. For each set bit $b$ of a nonnegative integer give it one coordinate $2^{b/2}$ if even and two coordinates $2^{(b-1)/2}$ if odd. Zero unused slots in the same layout. Divide by $D$ for $z_i$ and use $4096^2-(3j_i)^2$ divided after the construction by $4096D$ for the rest of $v_i$. The unused integer for $z_i$ is below $2D$. All nonzero significands fit within 24 bits.

The readout part of the candidate gradient will be $(0,a_i,\delta)$, with the rest consisting of $A_i$ and a matrix with one entry $\ell$ at $(i,*)$. The query will have readout part $(0,1/2,0)$ and, in the hidden block, ones on the first coordinate and the start of $v$, zero elsewhere, including the entire matrix part. Its length is $3/2$. Then the head cosine is $a_i/\sqrt{a_i^2+\delta^2}$ and the full cosine is
$$
             (a_i/2-a_i/2+t_i)/(3/2)=\tau_i .
$$
The former is strictly increasing in $a_i$. The latter can thus implement **any** prescribed strict order. The squared candidate lengths equal one by construction. A reply depends on the ID and just that row's numerical level.

## A network realizing every assignment on fixed inputs

Use trainable parameters $(u,A,\theta)$ at $u=e_1\in\mathbb R^3$, $\theta=\ell e_*$. The matrix above is a trainable dense map. Let $b$ have ones at the two indicated query coordinates. Let $H$ have columns $(0,a_i,\delta)$ and $H_q=(0,1/2,0)^\top$. A fixed input $(x,y)$ consists of 64 real coordinates and one more real coordinate. Define the feature sent into the readout by
$$
 L(x,y)=Hx+H_q y+e_1[x^\top(A\theta-\ell\delta\mathbf1)+y b^\top\theta].
$$
The logit is $4u^\top L(x,y)+z(x,y)$ for a fixed linear offset $z$. For 65 example IDs including the query choose fixed signs $\eta_i\in\{-1,1\}$ and $d_i\in\{1,2\}$. The input is the corresponding coordinate vector times $\eta_i d_i$, with binary class $(1-\eta_i)/2$. Choose the offset coefficient on that input coordinate to be $-\log(4d_i-1)/d_i$. Signs can balance the candidates and both $d_i$ values can occur in each stratum. No label is an argument of the gradient oracle.

At these parameters $A\theta=\ell\delta\mathbf1$, $b^\top\theta=0$. The logit is $-\eta_i\log(4d_i-1)$, giving correct-class probability $3/4$ or $7/8$. The derivative of binary logistic loss with respect to the logit is $\eta_i/(4d_i)$. Differentiation now gives exactly the gradients above in the order $(u,\theta,A)$. The logarithmic constants in this version are exact real offsets. For all-dyadic pre-loss arithmetic set $z=0$, replace the readout multiplier 4 by 2 and set every $d_i=1$. The derivative becomes $\eta_i/2$ and the gradients stay the same. A runtime reduction in a particular floating implementation is a separate question.

To see that these really are changes of coordinates, start at the common matrix with the variable block zeroed. Write $S$ for a matrix with only the block from the variable columns to the 64 private rows nonzero, filled by the rows $v_i/\ell$. Then $S^2=0$, $S\theta=0$, $b^\top S=0$. The transformation
$$
           A\longmapsto A(I+S),\qquad
           \theta\longmapsto(I-S)\theta
$$
places precisely the desired block in $A$ and preserves the logit for all inputs. The intermediate vector $\theta$ is unchanged at this point, as are $A\theta$, $b^\top\theta$, the feature and the loss. Even the input Jacobian of the whole function carries no new information. The product of any two of the perturbation matrices is zero. Each has Frobenius norm $8R/\ell=2^{-13}$, so the direct change between any two family members is within $2^{-12}$ of identity. These shears need not be orthogonal. Euclidean parameter gradients change under them.

## Why one exchange ruins the direction

The squared contribution removed before choosing $h_i$ is less than $8/10000$, hence $h_i/D>1-1/2000$. Off the two cancellation axes each candidate gradient has length below $1/\sqrt{1000}$. For the original selected sum, either raw or centered by subtracting one fourth of the pool sum, the cancellation part has norm at most $24/2000$. This uses the sign balance and a coefficient absolute sum at most 24. Its readout second coordinate is at least $12(\delta-64\cdot2^{-21})>9/100$. Exchanging any one insider with one outsider raises the norm of the part on the two axes to at least $\sqrt2-24/2000>7/5$, by orthogonality. The remaining part has length at most $24/\sqrt{1000}$. Cauchy–Schwarz separately on the two blocks bounds the absolute cosine by
$$
        \frac{24/2000}{9/100}+\frac{24/\sqrt{1000}}{7/5}<4/5 .
$$
The private matrix coordinates also prevent either update from vanishing on any set. Applying the [moving-cutoff counting argument](finite-keys.md#counting-adaptive-paths) gives the advertised caps and the same random splits attain them. This argument uses strict distinct levels. The example needs no uncertainty about label frequencies, confidence, input distribution or nominal norms.

## Boundary

For an orthogonal inner change the two trainable gradient blocks rotate isometrically, so the full Gram cannot change. Large score margins can also rule out such a switch. If every gradient is changed by a common linear map within $\epsilon<1$ of identity, a unit direction moves by at most $2\epsilon$ after normalization, by the reverse triangle inequality. Any cosine moves by at most $4\epsilon$ and a top-set boundary gap larger than $8\epsilon$ survives. The same estimate holds for the shears on the gradient blocks above, including the inverse transpose. The tiny full-score gaps here are essential. [Exact arithmetic check](same_function.py) · [Output](same_function.txt)

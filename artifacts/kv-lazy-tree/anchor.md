# Using an indexed anchor to change the random clock rates

This extension combines the shared minimum construction in [proof.md](proof.md)
with an [indexed anchor law](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/records/79c84b1d-1025-4105-bc52-f5b7f0628e7a.md).
It reduces the square-root traversal bound to a logarithmic overhead
per true sample under an additional approximation hypothesis.

Choose a fixed positive profile $v_i$ shared by the query group. Store
$V_R=\sum_{i\in R}v_i$ and $M_R=\max_{i\in R}v_i$ for each region.
Require coefficients $C_{Rh}$ such that
$w_{ih}\le C_{Rh}v_i$ for every member. Replace coefficients by the
minimum along each root path. For example, index an anchor
$v_i=\exp(a^\top k_i/\sqrt d)$ and bound the residual direction $q_h-a$
by the region's center and radius to obtain $C_{Rh}$ after subtracting
the pivot in the exponent. An upward-rounded positive rational anchor
weight also gives a sound envelope this way. Sum its actual rounded
weights exactly when using them as rates. Select the profile using the
query and index before drawing randomness, keeping it fixed for the
entire call.

Use clocks $T_i=-\log(1-U_i)/v_i$. Generate minima as before, replacing
all node sizes by $V_R$ in the exponential rates and winning-child
probabilities. The uniforms recovered at singletons by
$U_i=1-\exp(-v_i T_i)$ have exactly the same joint law as before.
Opening a physical leaf can expose every remaining clock in it by the
same conditional construction, with the needed member rates. It need
only read keys and individual rate records in opened leaves.

For a request take $\gamma=C_{Rh}/\tau$. If $\gamma M_R\ge1/2$, descend
unconditionally. Otherwise descend only when $t_R\le 2\gamma$.
Every qualifying row must pass this second test in the latter case,
because $-\log(1-x)\le 2x$ on $0\le x\le1/2$.
The test can tighten $2\gamma$ to
$-\log(1-\gamma M_R)/M_R$ since $-\log(1-x)/x$ is increasing. The simpler
test suffices below. On a union of requests replace $\gamma$ by its
maximum over the requests. Inheritance of $C$ and the monotonicity of
$M_R$ under descent make both rules consistent with pruning ancestors.

For a performance guarantee suppose the mass and maximum of the envelope
at each node obey

$$
C_{Rh}V_R\le\kappa\sum_{i\in R}w_{ih},\qquad
C_{Rh}M_R\le\kappa\max_{i\in R}w_{ih}.
$$

These follow, for example, if $C_{Rh}v_i\le\kappa w_{ih}$ for each row.
In the shadow schedule that suppresses true hits in $R$, take the request
attaining the maximum $\gamma$. In the unconditional branch some row
has true inclusion cutoff at least $1/(2\kappa)$ on this request. In the
other branch all its true cutoffs are unsaturated, and their sum
$z=\sum_i w_{ih}/\tau\ge\gamma V_R/\kappa$. Given the external uniforms,
the trigger probability and the chance of a true region hit obey

$$
1-\exp(-2\gamma V_R)
\le1-\exp(-2\kappa z)
\le2\kappa(1-\exp(-z))
\le2\kappa\Pr(S\cap R\ne\varnothing\mid U_{\mathrm{outside}}).
$$

The middle inequality follows from concavity of $1-\exp(-x)$. The last
follows from the shadow identity and $1-p\le e^{-p}$. The same factor
$2\kappa$ thus applies in both branches. For $s=\mathbb E|S|$ and a
dyadic forest, expected triggered nodes of each size $m$ number at most
$\min(n/m,2\kappa s)$. Summing over sizes gives
$O(\kappa s\log(1+n/(\kappa s)))$ expected splits for $s>0$ and zero
for $s=0$. Count roots and at most two child records per split. Opening
whole triggered leaves of up to $B$ rows costs at most $2\kappa Bs$ raw
pool keys in expectation. The pivot can use the maxima of the same
envelope before normalization. The maximum-distortion condition gives
the [best-first pivot bound](proof.md). Add its work, exact boundary and
window reads, any selection search for the profile, scratch and fallback.

## Test on the dispersed warm rows

Take the previous scalar example with $n=L^2$ and $L$ warm rows in
separate size-$L$ nodes. Use a scalar query equal to a fixed indexed
anchor so that $v_i=w_i$ and $C=1$. For $L>2$ the first level uses only
the random branch. At size $m$, the sum of all trigger probabilities
is at most $2\sum_i v_i\le 2(1+1/n)$. Thus the expected *total*
number of first-level splits is at most
$2(1+1/n)\log_2(n/B)$ for uniform dyadic leaves of size $B$. Compare
the unweighted traversal's lower bound $(1-e^{-1})\sqrt n$ from
size-$L$ nodes alone. At $L=256$, $B=32$, the weighted upper bound
is below 23 and the unweighted lower bound is above 161. This closed
form comparison requires no sampling or timing. Over the full fixed
grid the asymptotic improvement also follows from $s=O(1)$.

For one anchor, storing member weights, sums and maxima costs linear
space in the number of rows and nodes. Merges add sums and take maxima.
Exact integer widths can grow with count and dynamic range. Charge
every additional anchor and its selection, projection and merging work.
An ordinary stored upper bound on anchor mass need not be additive and
cannot be substituted as an exact rate. GQA heads can have opposing
scores, in which case one common profile can have poor distortion.
Choosing a cheap common profile with low mass and maximum inflation
on pinned decoder groups remains an empirical question.

# A certificate must spend logarithmic probes on individual columns

The [flat calculation](cross.md) needs many probes away from any small union of rows and columns. Here we use only the smallest nontrivial column cosets, of size two, and relate low column counts to low polynomial degree over the binary field. The magnitude differences will matter.

Take ordinary Walsh of order $n=2^m$ as the observed input. As before, a certificate is a set of its entries and one answer valid on every sign Hadamard agreeing there. A deterministic selector has to give such a certificate on this path. We allow free computation and a mask tailored to that path. Use the [sharp HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), and fix $0\le\gamma<1/2$.

1. Assign the $n$ amplitudes $1+n^{-\gamma}j/n$, $0\le j<n$, in **any** order, and normalize the vector. For any constant $c\in(0,1/2)$ with $4H(c)<1/2-\gamma$, all but $o(n)$ columns must be read in more than $cm$ positions. Here $H$ is binary entropy. This holds already on the Walsh transcript.
2. There is a balanced split of the sites, fixed in advance, such that using just the levels $1,1+n^{-\gamma}$ on its two halves (then normalizing) requires $\Omega_\gamma(n\log n)$ probes on the same table. The same split also works for the pair of unit flat inputs whose relative sign is its two-coloring, with the same lower bound.

These are lower bounds for the actual choice of a mask against unrestricted completions. We do not require the solver to compute the transformed vectors. The [stronger worst-case rates](../../docs/hs-pair.md#the-two-input-test) concern different families of possible transcripts. The point here is the cost **even with the true table fixed to Walsh and the probe set allowed advice about it**. Both rates remain compatible with near-linear work.

## Which pairs of sites can avoid a read?

Use binary labels of length $m$ and write $Q_x$ for the observed frequencies in column $x$. Call $x,y$ mutual if
$$
                   q\cdot(x+y)=0\quad(q\in Q_x\cup Q_y).
$$
Take an unnormalized amplitude vector $a$ and a proposed word $z$. Let $v_x=a_x z_x$. For a fixed $d\ne0$, group the columns in pairs $x,x+d$. Consider the rows satisfying $q\cdot d=1$. They can all be multiplied by an arbitrary common sign per pair, since they span the space of vectors that are opposite within every pair. Multiplying this way preserves orthogonality to all remaining rows. A pair is untouched by these row probes exactly when it is mutual. Taking any one row with $q\cdot d=1$ and aligning the free signs with its fixed sum shows that the sum of $|v_x-v_{x+d}|$ over those unordered mutual pairs cannot exceed the permitted raw peak. For either problem this is at most
$$
                  T=2\sqrt{2n\ln(8n)}
$$
before input normalization. Summing over $d\ne0$ counts every unordered pair exactly once. In particular
$$
      \sum_{\{x,y\}\ {\rm mutual}} \big|\,|a_x|-|a_y|\,\big|\le nT .      \tag{1}
$$

For the two levels there are at most $n^{1+\gamma}T$ mutual pairs of different colors. In the two-flat-input case every differently colored pair has opposite signed entries in one of the two words. Summing the two inequalities for $|v_x-v_y|$ gives at most $nT$ such pairs.

## A low-degree test on lightly read columns

Take $c$ as in the first statement, $k=\lfloor cm\rfloor$ and consider the sites $x$ with at most $k$ observed signs. Write $\phi_x$ for all squarefree monomials of degree at most $k$ on the binary label $x$, including the constant. Its length $p$ is at most $2^{mH(c)}$, by summing the binomial probabilities with parameter $c$ on levels at most $k$. For each light $x$ choose coefficients $a'_x$ giving
$$
                    (a'_x)^\top\phi_y=\prod_{q\in Q_x}(1+q\cdot(x+y))
$$
over the binary field, reducing positive powers of a bit to the bit. This is one at $y=x$. Put $M_x=\phi_x (a'_x)^\top$. For light $x,y$,
$$
                 \operatorname{tr}(M_x M_y)=1_{\{x,y\ {\rm mutual}\}}.   \tag{2}
$$
In particular this is one on the diagonal. The independence number of the graph on light vertices with distinct mutual pairs as edges is at most $p^2$. Indeed the matrices on an independent set are linearly independent by pairing a relation against each member.

If the number of light sites $l$ is a positive fraction of $n$, there are at least $E=\Omega(n^2/p^2)$ edges. To see this, the expected size of an independent set obtained by keeping vertices earlier than all their neighbors in a random order is $\sum_x (1+\deg(x))^{-1}\ge l^2/(l+2E)$, with $E$ denoting the actual edge count.

For the first bank this implies (1) has left side $\Omega(n^{2-\gamma}/p^4)$. At most $nu$ pairs have their amplitude indices at distance at most $u$. Thus at least $E/2$ edges have index distance at least $E/(2n)$ and each such gap has magnitude at least $n^{-\gamma} E/(2n^2)$. Since $4H(c)<1/2-\gamma$, this contradicts (1). This proves the assertion for every ordering of those amplitudes.

## Two levels need a separate argument

For a binary linear subspace $V$ of $p$ by $p$ matrices define a predictor on all sites, using no probes. Predict positive at $x$ if some binary vector $b$ has $\phi_x b^\top\in V$ and $b^\top\phi_x=1$. Predict negative otherwise. There are at most $2^{p^4}$ such predictors by listing a padded basis.

Fix a balanced coloring, with the larger level called positive. The number of mutual edges between colors is at most $n^{1+\gamma}T$ if a certificate exists. Put $D=n^{1/2+\gamma}\log_2(2n)$. Exclude light positive sites with more than $D$ light negative neighbors. This excludes $o(n)$ sites by the cross-color bound. Take $V$ spanned by the matrices $M_x$ from the remaining light positives. This predicts those sites correctly. Take a basis from the same sites. At most $p^2D=o(n)$ light negatives are adjacent to any basis site.

Any other light negative $y$ pairs to zero with the entire space $V$ by (2). If the predictor called it positive, the witness $\phi_y b^\top$ would satisfy
$$
                \operatorname{tr}(M_y\phi_y b^\top)
                      =((a'_y)^\top\phi_y)(b^\top\phi_y)=1 ,
$$
a contradiction. Thus a single one of the predictors fits all but $o(n)$ light sites. The same argument applies under the two-flat-input estimate. There is no need to describe the light set, the probes or the sign mask.

Choose a coloring for which every predictor agrees on at most $0.6n$ sites overall. One exists for all large $m$. Under independent fair colors the probability for a particular predictor to exceed this is at most $e^{-n/50}$ by the exponential sign bound, and $p^4=o(n)$. The union probability is eventually smaller than the probability of balance, which is at least $1/(n+1)$. For this fixed coloring $l\le0.6n+o(n)$. This proves both logarithmic costs with the same split.

## Why a single flat input can defeat this test

For $m$ even, split $x=(u,v)$ into equal halves. At each site read just the frequencies $0$, $(v,0)$ and $(0,u)$. Take $z_x=(-1)^{u\cdot v}$. For a mutual pair differing by $(a,b)$, the probes at both endpoints imply
$$
                        v\cdot a=u\cdot b=a\cdot b=0,
$$
so $z$ agrees across that pair. Every pair switch of the kind used in (1) that preserves those observations then leaves all outputs on $z$ unchanged. Switching the other half of the rows is blocked by the row zero probes. The Walsh peak is exactly $\sqrt n$. For instance at four sites the sign word in binary order is $(1,1,1,-1)$. It has raw Walsh coefficients $(2,2,2,-2)$, and a pair joining the negative site to a positive one is never mutual.

This is only a boundary of the pair argument. Higher-dimensional switches may still matter. And in the other direction, a lower bound of $n\log n$ on the original transcript by itself leaves open a near-linear signing algorithm.

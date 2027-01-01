# Choosing which bits to multiply after seeing earlier answers

Consider one [flat initial trial](marginals.md#the-physical-request), with $n=N$ physical bits and $\lfloor n^{3/4}\rfloor$ extra errors. An algorithm can ask for the sign, including ties, of an arbitrary real polynomial in the returned bits. It can also get exact values for polynomials with polynomially bounded integer coefficients.

**Result.** For all sufficiently large $n$, any deterministic tree with the following bounds admits a path common to **every promised table**.

* There are at most $n^{1/16}$ questions. Each polynomial has bounded degree, with any fixed bound. Each monomial involves tests from at most three distinct rows of $Ev$. In particular this allows every quadratic or cubic subject to the incidence bound below.
* On each path, each physical position occurs in at most polylogarithmically many distinct monomials in total. The family of interactions may change arbitrarily between paths. Count square-free monomials after collecting equal terms.

The same legal word is used throughout the path on a given table. The word can depend on the table. In particular, in [deterministic worst-case probe complexity](counts.md#eliminating-the-comparisons-even-when-raw-reads-interleave) adding free observations of this type on independently selectable replies cannot reduce the optimal raw cost, even if scalar reads interleave. Apply the same deletion proof with the sparsity bound on every simulated path, truncating impossible histories if necessary.

For example the next comparison may test a new matching between input edge bits and output bits chosen in response to the last comparison, through polylogarithmically many steps. This goes beyond the [fixed interaction family](local.md), which gives a larger depth there. The argument here gives no common full word or fast simulation. A dense bilinear form, arbitrary processing of all the flags, and later states of the walk are outside the conclusion.

## From flags to categorical variables

Use the [symbol construction](symbols.md). Write $\pi$ for the public independent law of all the symbols. Draw a reference once from $\pi$ and map it to the physical bits. No legality of the reference is required. For the actual draw, changing one symbol in the map costs at most polylogarithmically many erroneous bits in addition to the $o(n^{3/4})$ baseline errors. No modification of the underlying boxed witness is necessary.

On a fixed path designate a most probable baseline letter at each symbol. Use indicators
$$
        m_e=\prod_{i\in R_e}1_{\{\text{symbol }i=\ell_{e,i}\}}
$$
where $R_e$ is a nonempty set of sites and each specified letter differs from the baseline. Express every score of the path as a constant plus a linear combination of these indicators. To do this expand a local truth table by writing baseline indicators as one minus the sum of other indicators. Each physical bit uses at most two sites. Keep all nonempty restrictions of every labeled pattern used. Thus the family has bounded arity $b$, polylogarithmic incidence and at most $\widetilde O(n)$ indices, even after closing under restrictions. Every pattern contains at most three output sites. Integer coefficients stay polynomially bounded. Write $e\subset f$ for strict extension with agreeing labels.

We will match prescribed integer sums of the $m_e$. The proof also covers a list of at most $\exp(K)$ such systems with **different families**, where
$$
 K=\lceil n^{0.063}\rceil,\quad p=n^{-0.251},\quad
 L=n^{0.316},\quad \beta_0=n^{-0.286},\quad \epsilon=n^{-4}.
$$
Each system has at most $K/\ln^2 n$ equations with polynomially bounded integer coefficients, and at most $n^{0.4}$ marked patterns to match. All implied constants and logarithmic powers are uniform. We show that with probability tending to one over the reference, **each system separately on every table** can be matched on a legal word. The small gaps between exponents absorb all fixed log powers.

## Freezing exceptional sites

Fix a system with coefficient matrix $A$ on the indicator columns. Whenever we freeze a site we expose its letter from the reference and require that letter on the actual side. Remove inconsistent monomials and simplify the rest. Merge equal columns of variables by *adding* their coefficient vectors, transferring constant terms to the offset. Retain zero coefficient patterns when needed so the surviving family stays closed under nonempty restrictions. Equivalently keep the original family restricted to the remaining sites, with coefficients updated by substitution. Freeze first all sites of marked patterns.

We adapt the [frequency argument](counts.md#which-frequencies-require-matching) to these successive substitutions. Assign mass one to each original pattern. On a merger add its masses, losing those of constants and eliminated terms. Any remaining mass is at least one and at most a polylogarithmic bound $D$, since contributing original patterns all use any given site of the survivor. Fix $D$ also bounding total incidence at a site. On the current coordinates use the norm
$$
                     \|v\|_w^2=\sum_e v_e^2/w_e
$$
for these masses $w_e$. The substitution map on coefficient vectors is a contraction in this norm by Cauchy–Schwarz.

Let $r$ be the number of equations. For $\theta\in[0,1)^r$ use the reduced vector $v(\theta)$ of $A^\top\theta$ modulo one, with representatives in $[-1/2,1/2)$. After further freezing at most $\widetilde O(K^3 L+K/\beta_0^2)$ sites we obtain, in ordinary Euclidean coordinates, a space $V$ of dimension at most $K$ with
$$
 \|P_V e_i\|\le 2\sqrt D\,\beta_0,\qquad
 \|v(\theta)\|^2\le L\ \Longrightarrow\
      \operatorname{dist}(v(\theta),V)\le\sqrt D\,\epsilon,\quad
      \|v(\theta)\|_\infty\le \widetilde O(n^{-0.128}).
                                                               \tag{1}
$$
Here $e_i$ in the projection bound is a coordinate vector in pattern space. The decisions to freeze depend only on what has already been exposed, with any deterministic choices for the following steps.

1. Keep the selected frequency columns, transporting their real entries by the same substitution maps, without reducing again. In a matrix $R$ use the selected columns divided row by row by $\sqrt{w_i}$. Whenever some reduced frequency with Euclidean squared norm at most $L$ has, after the same division, distance greater than $\epsilon$ from the left singular space of $R$ at singular values at least $\epsilon^2$, select it. Freeze the sites of every pattern where this new frequency before division exceeds $1/(4KD)$ in absolute value, using the list before substitution.
2. After these freezes, whenever a diagonal of $R(\epsilon^4 I+R^\top R)^{-1}R^\top$ exceeds $\beta_0^2$, freeze all sites of the corresponding pattern, then recompute. Repeat until no such diagonal remains. Return to step 1, stopping if there is no new frequency.

There are fewer than $K$ selections. Otherwise take two different subset sums of the first $K$ frequencies, at the instant just before the last differing selection. Every prior column on these patterns has entries of magnitude at most $1/(4K)$ before division, by the cutoff at its selection and the bound $D$ on the number of merged terms. Each is still congruent to its frequency since substitutions are integral. If the signed difference wraps modulo one, a wrapped coordinate gives torus distance at least $1/4$ as the raw difference is at most $3/4$ in magnitude. Otherwise, in the divided norm the earlier combination contributes at most $\epsilon^2\sqrt K$ outside the active singular space. Thus the distance on the current torus is at least $\epsilon/2$. The original parameter sums taken modulo one must therefore lie in distinct cells of a sufficiently fine inverse-polynomial mesh in $[0,1)^r$. The mesh is the same at every stage since all current integer coefficients and dimensions are polynomially bounded. It has $\exp(O(r\ln n))<2^K$ cells. We can use a mesh fine enough to make the image diameter at most $n^{-6}$ on every such torus.

Each selection freezes $O_b(L K^2 D^2)$ sites in step 1. For step 2 track $\ln\det(I+R^\top R/\epsilon^4)$. It increases by $O(\ln n)$ at a selection. It never increases under substitutions because these act by contractions on the divided columns. At each step 2 the specified row is first lost entirely, since its monomial becomes constant or zero. This costs at least $\beta_0^2$ in log determinant by the rank-one determinant formula. The remaining contraction cannot undo that decrease. This proves the count and, in particular, freezes $o(n^{3/4})$ sites even with polylogarithmic duplication costs. Take $V$ to be the final active singular space multiplied coordinatewise by $\sqrt{w_i}$. The original singular space has coordinate leverages at most $2\beta_0^2$. Multiplication increases the peak by at most $\sqrt D$ without decreasing lengths. Approximation in this space now gives (1).

## Random choices that preserve the reference law

Work on the remaining sites after freezing. The reference there is still product, conditional on the exposures of this system. For each pattern $e$ denote by $C_e$ the cube of the $2^{|R_e|}$ assignments choosing the baseline or the specified letter at each of its sites. For $z\in C_e$ let $\pi_e(z)$ be its probability on these sites under $\pi$. We have $\pi_e(z)\ge2^{-b}n^{-0.21}$ by the three-output restriction.

Join patterns whose site sets meet or are both met by a single monomial. This graph and its square have polylogarithmic degree. Independently offer each pattern with probability $1/(4D_1)$ with $D_1\ge1$ a polylogarithmic bound on one plus the degree. Give it an opportunity if offered and none of its neighbors was offered. Thus the opportunity probability is bounded below by $1/(8D_1)$. Given an opportunity, on current assignment $z$ in that block, activate it with probability
$$
                 1_{\{z\in C_e\}}\,\frac{p}{|C_e|\pi_e(z)},
$$
using zero outside the cube and independent coins. This is at most one eventually. On activation redraw the assignment uniformly in $C_e$.

Under the product law this procedure preserves the law. Indeed conditional on the offers, the opportunity blocks are disjoint. Each activated block has probability $p$ of activation given the opportunity and a uniform old assignment conditional on activation. The redraw replaces it by the same distribution. Each monomial meets at most one activated block. For the actual law we will bias some redraws after choosing which blocks to activate.

Two useful facts hold uniformly in all background assignments. For real coefficients $v$ define
$$
           z_e(v)=\left(|v_e|-\sum_{f\supset e}|v_f|\right)_+^2 .
$$
First, $\sum_e z_e(v)\ge\|v\|^2/\operatorname{polylog}n$. Indeed $|v_e|\le\sqrt{z_e(v)}+\sum_{f\supset e}|v_f|$. The strict extension matrix has polylogarithmic row and column sums and its $b$-th power is zero. Iterate this inequality and use its Euclidean operator bound. Also the map $v\mapsto(\sqrt{z_e(v)})_e$ is Lipschitz with a polylogarithmic constant, using coordinate magnitudes alone.

Second, on an activated block consider $\sum_f v_f m_f$ as a function of the redraw. Its alternating sum on $C_e$ with the all-specified corner positive is
$$
          v_e+\sum_{f\supset e}v_f m_{f\setminus e}
                                                               \tag{2}
$$
with the remaining indicators evaluated in the fixed background. Terms missing a site cancel, and incompatible labels vanish. The absolute value is at least $\sqrt{z_e(v)}$. If the coefficients are reduced modulo one, even the distance of (2) from an integer has this lower bound by the torus triangle inequality. Hence the variance on this cube under a uniform draw is at least $c_b z_e(v)$ for a constant $c_b>0$. This follows by subtracting the mean in the alternating sum and using Cauchy–Schwarz. Also for reduced coefficients and **any** redraw assigning at least $1/(2|C_e|)$ to each corner, the characteristic function at $2\pi$ has modulus at most $\exp(-c_b z_e(v))$, reducing $c_b$ if needed. Indeed some difference from one fixed corner must have distance modulo one at least $\sqrt{z_e(v)}/|C_e|$, and the squared modulus averages the cosines of $2\pi$ times differences between two draws.

## Which blocks get activated?

Write $S$ for the set activated. Under the product law the indicators are mutually independent inside each color of the squared graph and each has probability at least $p/(8D_1)$. Indeed the offer neighborhoods and the symbol sets within each color are disjoint. For any $0\le z_e\le B$, $B>0$, $Z=\sum z_e$, Hölder over the $c$ colors and independence inside each give
$$
 \mathbb E_\pi\exp\!\left(-\frac{\sum_{e\in S}z_e}{Bc}\right)
       \le\exp\!\left(-\frac{(1-e^{-1})pZ}{8D_1 Bc}\right).          \tag{3}
$$
Use $1-e^{-x}\ge(1-e^{-1})x$ for $0\le x\le1$. In particular $\sum_{e\in S}z_e<pZ/(32D_1)$ has probability at most $\exp(-pZ/(32D_1Bc))$ under this law.

We need a tail bound on the **actual** draw, without independence. For $Z>0$ sample $T=\lceil n^{0.318}\rceil$ pattern indices independently with replacement with probabilities $z_e/Z$, independently of symbols and offers. If the actual activated weight is below $pZ/(128D_1)$, the sample fraction activated is below $p/(64D_1)$ with conditional probability at least $1/2$ by Markov's inequality. For **each fixed sample**, this latter event uses at most $bT\le n^{8/25}$ symbols and extra independent random seeds. Its actual probability is at most twice the product probability by [small-set domination](symbols.md#why-the-domination-holds), using the marginal on the remaining sites of a fresh draw. Under the product law first use (3), then the binomial lower tail for sampling from the realized activated set. Thus the actual probability of insufficient weight is at most
$$
      4\left(\exp(-pZ/(32D_1 Bc))+\exp(-pT/(256D_1))\right).         \tag{4}
$$

Use (4) for $z_e=z_e(v)$ on both of these nets.

* Unit vectors of $V$ on an $n^{-3}$-net. Here $B\le4D\beta_0^2$ by (1) and $Z\ge1/\operatorname{polylog}n$.
* Reduced frequency vectors on the parameter mesh with $\|v\|^2\ge L/2$. Here $B=1/4$ and $Z\ge L/\operatorname{polylog}n$.

The nets have size $\exp(O(K\ln n))$ by Euclidean packing and the mesh count. All three quantities $p/\beta_0^2$, $pL$ and $pT$ exceed $K$ by fixed powers of $n$. The Lipschitz bound before (2) uses just the magnitudes, which vary continuously even across wraps. Thus with probability tending to one on each actual table we have
$$
 \begin{array}{ll}
 \sum_{e\in S} z_e(v)\ge p\|v\|^2/\operatorname{polylog}n
                                    & (v\in V),\\
 \sum_{e\in S} z_e(v)\ge p L/\operatorname{polylog}n
                         & (v\text{ reduced},\ \|v\|^2>L).
 \end{array}                                                       \tag{5}
$$
For the second assertion a frequency of norm above $\sqrt L$ is within $n^{-6}$ in magnitudes of a mesh point of norm at least $\sqrt{L/2}$. The analogous net error in the first bound is also negligible. All statements need only hold separately for each system and table once the reference is fixed.

## Aligning the means

Let $x$ be the vector of indicators from the remaining reference sites. Let $\bar x$ be its product mean conditional on the exposures for this system. With probability $1-o(1)$ over the reference, simultaneously over all the systems,
$$
                         \|P_V(x-\bar x)\|\le n^{0.032}.
$$
Conditional on the exposures, each unit linear form of the indicators has tails bounded by $2\exp(-t^2/\operatorname{polylog}n)$ at magnitude $t$ from its mean. Color the overlapping patterns, apply the independent bounded-variable exponential bound in each color and combine by Hölder. A $1/2$-net of size at most $5^K$ and the list size are absorbed by $n^{0.064}/\operatorname{polylog}n$. We condition separately for each system, so the systems need not freeze the same sites.

Fix such a reference, system and table. Draw actual symbols afresh, substitute the exposed letters, make offers and decide activations. Let $y$ be the conditional mean of the resulting indicator vector under uniform redraws, with everything else fixed. In the experiment with independent symbols on the unexposed sites, $\mathbb E y=\bar x$ by preservation of the law. Each $y_e$ is bounded by one, depends on only polylogarithmically many symbols and seeds, and shares these dependencies with at most polylogarithmically many $y_f$. This follows directly from the bounded arities and incidence and the one-step test on neighboring offers. Therefore on actual symbols each mean differs by $\widetilde O(1/n)$, as does each covariance between coordinates with disjoint dependencies, by the [local estimate](symbols.md). The covariance matrix has polylogarithmic operator norm by absolute row sums. Thus for the actual experiment
$$
                      \mathbb E\|P_V(y-\bar x)\|^2
                                  \le \widetilde O(K).
$$
Moreover the expected number activated is $\widetilde O(np)$ by the same local estimate or the factor-two bound. With probability tending to one we can have all of (5), $\|P_V(y-x)\|\le 2n^{0.032}$, at most $n^{0.7495}$ activated blocks and the baseline error bound. This uses Markov's inequality and $np=n^{0.749}$. No union over tables is made. Freeze and redraw costs with all incident bits fit the $n^{3/4}$ budget with slack.

Fix this outcome except for the redraws. The indicator vector is a constant plus a sum of independent vectors $U_e$, one per activated block, recording indicators met by that block. Each of these has only polylogarithmically many nonzero entries. Put
$$
       Q=P_V\left(\sum_{e\in S}\operatorname{Cov}(U_e)\right)P_V
$$
under uniform redraws. By (2) and (5) its eigenvalues on $V$ are at least $p/\operatorname{polylog}n$. With the inverse on $V$, take $h=Q^{-1}P_V(x-y)$. Multiply each uniform block law by the density
$$
                       1+\langle h,U_e-\mathbb E U_e\rangle .
$$
It has mean one and differs from one by at most
$\widetilde O(\beta_0 n^{0.032}/p)=\widetilde O(n^{-0.003})$
by (1) and the support bound. These independent changes give a new mean vector $y'$ satisfying $P_V y'=P_V x$. Every corner has at least half its original probability.

## Hitting the integer sums exactly

Let $u$ be the redrawn indicator vector. Use the [character integral](counts.md#hitting-the-exact-integer-target) of $\mathbb E\exp(2\pi\mathrm i\langle v,u-x\rangle)$ over the frequency cube to obtain the probability of $Au=Ax$. At reduced frequencies with $\|v\|^2>L$, (2) and (5) bound the modulus by $\exp(-pL/\operatorname{polylog}n)\le e^{-10K}$ eventually. For the rest the maximum entry of $v$ is $\widetilde O(n^{-0.128})$. The linear phase $2\pi\langle v,y'-x\rangle$ is $o(1)$ by (1) and the projection equality.

Write $J$ for the sum of variances of the centered phases $Z_e=2\pi\langle v,U_e-\mathbb E' U_e\rangle$ under the new laws. Each phase is bounded in absolute value by $B_*=\widetilde O(n^{-0.128})$. For large $n$ the modulus of the product of their characteristic functions is at most $e^{-J/4}$, by taking an independent copy in each factor and using $1-\cos t\ge t^2/4$ for $|t|\le1$. If $J>40K$ this suffices. Otherwise the sum of absolute centered arguments is $O(B_* J)=o(1)$ since the centered imaginary parts are bounded by $\mathbb E' |Z_e|^3/6$ and the real parts exceed $1/2$. Hence the integrand has nonnegative real part except where its magnitude is at most $e^{-10K}$.

On a small inverse-polynomial box at the origin the sum of the absolute raw phases is at most $1/10$ by the polynomial bounds on coefficients and dimensions. This box has volume at least $\exp(-K)$ since $r\le K/\ln^2 n$. The integral is positive. With zero equations no rounding is needed. Thus there is a legal word matching the required system, including the marked terms.

## Path labels for arbitrary real scores

Use the **same product reference** for all the paths, before any freezing. For exact integer questions alone there are at most $\exp(O(q\ln n))$ paths in a tree with $q$ questions. Use one system per path. For real comparisons, label the reference by its path and the dyadic magnitude interval of each real score, with a separate label at zero. The [scale count](joint.md#few-scales-even-at-unrestricted-precision) applies to the Boolean monomial indicators on each path. Thus there are at most $H_0=\exp(O(q\ln n))$ labels. Use an upper bound of this size, at least one. Discard those with probability below $\epsilon_0=1/(nH_0)$.

For a retained label with real scores take their columns $a_e$ in the indicator basis. Set $\Delta_j$ to the upper endpoint of the interval of score $j$, or zero for equality. With $n'=n^2$ the number of indicators is below $n'$ eventually. Call a set separated when every two distinct subset sums differ by more than $\Delta_j/(4n')$ in some row $j$. We claim there are no $m$ disjoint separated sets of size $h$ where
$$
            m=\lceil n^{0.252}\rceil,\qquad
            h=\lceil 10(\ln(1/\epsilon_0)+q\ln(100n'))\rceil .
$$

Indeed apply the redraw procedure to the product law **using just this path's family**, with no freezing. For any fixed real coefficients $w_e$ let $v_e$ be their reductions modulo one. Conditional on activations and background use (2), then take the unconditional modulus using (3), with $B=1/4$ and reducing the constant in the exponent if needed. The reference law was preserved, so
$$
 \left|\mathbb E_\pi\exp\!\left(2\pi\mathrm i\sum_e w_e m_e\right)\right|
    \le \exp\left(-\frac{p}{\operatorname{polylog}n}
                         \sum_e\sin^2(\pi w_e)\right).
$$
Here $\sum z_e(v)$ controls $\|v\|^2$ up to a polylogarithm, and $\sin^2(\pi w_e)\le\pi^2 v_e^2$. This bound holds on the unconditional law of fixed scores.

As in [joint concentration](joint.md#joint-concentration-limits-separated-subsets), rescale rows by the positive $\Delta_j$, using sufficiently small positive substitutes for zeros to preserve the stipulated separations, and call the rescaled columns $c_e$. Let $G$ be a standard normal vector in the score dimension and take $w_e=\langle G,c_e\rangle/(2\pi)$. The Gaussian integral of the displayed modulus is at least $\epsilon_0 e^{-q/2}$ by the probability of the label, allowing the constant offsets by a unit complex multiplier. If the disjoint sets existed, keep just their terms and apply Hölder over the $m$ sets. As $mp$ exceeds every fixed log power, the integral is at most the maximum over those sets $J$ of
$$
    \mathbb E_G\prod_{e\in J}(1-3\sin^2(\langle G,c_e\rangle/2)/4)
                       \le(30n')^q e^{-h/4}.
$$
The last inequality is the independent mean-$1/4$ bit difference calculation of the joint argument with separation $1/(4n')$. This is a contradiction.

Mark fewer than $mh$ indicators by removing disjoint separated sets, then use [one maximal set](joint.md#matching-a-whole-path) on the rest. This gives fewer than $h$ integer equations with coefficients $0,\pm1$ whose exact matching together with the marked indicators preserves every comparison, including ties. Mixed paths can stack the integer questions unchanged alongside these equations. The number of systems, rows and marked patterns fit the bounds above since $q\le n^{1/16}$. All choices were made from the full law before exposing the reference. A reference satisfying the simultaneous conclusion with a retained label therefore exists. Matching the system for that label separately on every table gives the desired path by induction. It need not preserve the dyadic records. For instance the score $1-1/(16n')+x/(8n')$ has upper endpoint one at $x=0$. Ignoring the term $x/(8n')$ is within the allowed tolerance and $x=1$ changes the interval while keeping the decision.

The role of bounded incidence is visible already in (2). With two binary sites a corner redraw detects the coefficient of their product by the alternating sum $f(11)-f(10)-f(01)+f(00)$. Additional monomials containing the same pair can cancel that coefficient at a given background. The inequality for $z_e$ pays for the cancellation using the larger monomials themselves. This cost is controlled for a bounded number of levels and sparse overlaps. The proof does not handle all products against one heavily reused bit by this argument alone.

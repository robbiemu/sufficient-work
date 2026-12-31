# Measuring many local products on one noisy reply

Use the [first flat call](marginals.md#the-physical-request) at side $n=N$, with $\lfloor n^{3/4}\rfloor$ extra bit errors. Give a public family $\mathcal E$ of nonempty sets of physical flag positions, closed under taking nonempty subsets. The number of sets containing any one position and the maximum size of a set are at most polylogarithmic. This permits fixed degrees and some growing degrees, for example disjoint sets of size $\lfloor\log_2\ln n\rfloor$ together with their subsets. The family is fixed before seeing any answer from this word.

An observation compares to zero a polynomial
$$
            b+\sum_{e\in\mathcal E} a_e\prod_{i\in e} x_i
$$
in the returned bits. All real coefficients and the tie rule may change adaptively. This includes a weighted sum of **all measured edge-bit times test-bit products** if each bit participates in polylogarithmically many chosen pairs. A single test bit used against every input bit need not meet the condition.

**Result.** For any fixed $0<\alpha<1/8$, a deterministic tree of at most $n^\alpha$ such comparisons admits an answer path realizable on every table for which the public trial is promised. The same holds for exact integer polynomial queries with polynomially bounded coefficients on this family. The [interleaved probe consequence](counts.md#eliminating-the-comparisons-even-when-raw-reads-interleave) therefore applies to these observations too. The decoder may use the known interaction pattern and all its past answers. For each trial the *union* of permitted interactions over paths must obey the incidence bound.

The proof has two ingredients beyond the linear case. A common reference uses independent input and output variables. Every small part of the actual word is close enough to this model even though reading all its entries can show a large discrepancy. Randomly reserving a small number of neighborhoods then lets each reserved Boolean choice control one coefficient exactly. This avoids treating independent changes of product bits as legal physical errors.

## Local agreement before changing bits

Use the formal [Gaussian experiment](marginals.md#a-common-transcript-of-counts). The latent variables are the $d$ independent standard normal inputs $g$ and the magnitudes $|Hg|$ for the normalized sign table with input signs absorbed. Each physical bit is a function of at most two variables. Each variable occurs in at most polylogarithmically many positions. The law using *independent* standard normals for the outputs before taking magnitudes is public. Call it the independent law.

On any list of polylogarithmically many variables, total variation distance between the actual and independent laws is $\widetilde O(1/n)$. Here and below a tilde hides fixed logarithmic powers. Indeed before taking magnitudes the joint covariance on that list, with repeats removed, is
$$
                I+E,\qquad E=\begin{pmatrix}0&C\\C^\top&0\end{pmatrix},
                \qquad \|E\|_F^2=\widetilde O(1/d).
$$
The cross entries have magnitude $1/\sqrt d$ and each diagonal block is an identity before subtracting $I$. Reversing every output changes $E$ to $-E$ and preserves magnitudes. The density of the centered normal with covariance $I+tE$ has second derivative in $t$ of $L^1$ norm $O(\|E\|_F^2)$ uniformly for $|t|\le1$. To see this put $B=(I+tE)^{-1/2}E(I+tE)^{-1/2}$ and in the integral write the point as $(I+tE)^{1/2}z$ for standard normal $z$. The first and second log derivatives at the point are
$$
      (z^\top Bz-\operatorname{tr}B)/2,\qquad
           \operatorname{tr}(B^2)/2-z^\top B^2 z .
$$
The mean square of the first is $\operatorname{tr}(B^2)/2$ by diagonalization. The mean absolute value of the second is at most $3\operatorname{tr}(B^2)/2$. This bounds the integrated absolute second derivative since $\|E\|\le1/2$ eventually. Average the two signs of $t=1$ to cancel the first derivative. Finally $n=\widetilde O(d)$.

We can therefore fix some latent variables to any public values and use a **new unconditional draw on the rest**, retaining the same local estimate relative to filling the rest independently. We make no assertion about conditioning a Gaussian table on the fixed values. Fixing a variable this way costs at most all incident physical bits as errors on the underlying witness.

## Integer coordinates for the local statistics

For $f\in\mathcal E$ write $m_f(x)=\prod_{i\in f}x_i$. For a vector of polynomial queries with coefficient columns $a_f$ use the invertible change of representation
$$
 B_e=\sum_{\varnothing\ne f\subseteq e} a_f,\qquad
 g_e(x)=\sum_{\mathcal E\ni f\supseteq e}(-1)^{|f|-|e|}m_f(x),
 \qquad
               \sum_f a_f m_f(x)=\sum_e B_e g_e(x).               \tag{1}
$$
The identity follows by summing alternating signs on the intermediate subsets. The $g_e$ are integers of polylogarithmic magnitude. Let $D$ be a fixed polylogarithmic upper bound, at least two, large enough for all the following sizes and degrees. It can be a fixed power of the bounds on incidence, set size and bit dependencies.

* $|\mathcal E|\le nD$. Each $|g_e|\le D$. Each $g_e$ depends on at most $D$ latent variables and each latent variable is used by at most $D$ such functions.
* Let $U_e$ be the union of all sets meeting $e$, including $e$. Each $|U_e|\le D$. Join two indices when their $U$ sets intersect. This graph and its square have maximum degree at most $D$.

Offer each $e$ independently with probability
$$
                      p=n^{-1/4}/(100D^3).
$$
Retain it in $S$ if it has no offered neighbor. Each retention probability lies in $[p/2,p]$ eventually. The indicators in each color of a proper coloring of the squared graph are mutually independent. There are at most $D+1$ colors.

For each $e\in S$ clear all bits in $U_e$ and set the bits in $e$ to a common coin $b_e$. None of the neighborhoods overlap. In the resulting word the vector in (1) is exactly
$$
                     g^0+\sum_{e\in S} b_e\,\mathbf e_e ,          \tag{2}
$$
where $g^0$ uses the cleared neighborhoods before setting the coins, and $\mathbf e_e$ is the coordinate vector. Indeed any monomial touching a turned-on position in $e$ either uses only elements of $e$ or meets a cleared position. Thus the change is one on all the $m_f$ for nonempty $f\subseteq e$, precisely the indicated coordinate after inversion. For instance when $e=\{i,j\}$ and the only other sets are its two singletons, switching on both bits changes $(x_i-x_ix_j,x_j-x_ix_j,x_ix_j)$ from $(0,0,0)$ to $(0,0,1)$.

Take the **reference** to be the independent law followed by this neighborhood procedure with independent fair coins. No legality is required of the reference. With probability tending to one $D|S|<n^{3/4}/4$ by the independent count of offers.

## A list of integer systems

Consider at most $\exp(K)$ systems, each marking $o(n^{3/4})$ indices of $g$ to copy and specifying an integer matrix $A$ on the $g$ coordinates. More precisely the number marked is at most $n^{3/4-\epsilon}$ for some fixed $\epsilon>0$, allowing polylogarithmic duplication costs. Assume
$$
       \ln^2 n\le K\le n^{1/8-\epsilon},\qquad
       100 r \ln(100 nD M)\le K
$$
for $r$ equations and coefficients bounded by $M\ge1$ in absolute value. We show that with probability $1-o(1)$ over the reference, **each system separately** can be matched on **every table**, including all the marked $g$ entries, using a single word within the bit budget. These systems are fixed before drawing $S$.

Use [the frequency selection and deletion argument](counts.md#which-frequencies-require-matching) on the $g$ coordinates, omitting the marked ones. Keep the notation $I,V,v,e_{\rm tol}$ for the surviving set, singular space, reduced frequency and approximation tolerance. Here use
$$
       e_{\rm tol}=(nD)^{-4},\qquad
       L=10^6(D+1)K/p,\qquad
       \beta=p/(D^{20}\sqrt K\,\ln^4 n).
$$
Use a larger $D$ if necessary for fixed incidence constants. The mesh argument works with ambient dimension at most $nD$. The two deletion costs $O(K^3 L)$ and $O(K\ln(nD)/\beta^2)$ are $O(n^{3/4-\epsilon})$ after decreasing $\epsilon$ if needed. They need no assumptions on the finite entry alphabet other than integrality for the subsequent phase calculation. Every short frequency, meaning $\|v_I\|^2\le L$, has distance at most $e_{\rm tol}$ from $V$, and
$$
       \|P_V\mathbf e_j\|\le 2\beta,\qquad
       \|v_I\|_\infty\le2\beta\sqrt L+e_{\rm tol}
          =o(1/K).
$$
The last estimate uses $K\le n^{1/8-\epsilon}$.

### Where the reserved indices fall

With probability $1-o(1)$ the same set $S$ has both properties for every system,
$$
 \begin{array}{ll}
 \|P_{S\cap I}u\|^2\ge(p/10)\|u\|^2 & (u\in V),\\
 \|v_{S\cap I}\|^2>100K & (\|v_I\|^2>L).
 \end{array}                                                       \tag{3}
$$
For weights $0\le z_i\le b$ with total $Z$, Hölder over the $c\le D+1$ colors gives
$$
  \mathbb E\exp(-\sum_{i\in S}z_i/(bc))
        \le\exp(-(1-\exp(-1))p Z/(2bc)).
$$
Use independence within colors, the lower probability $p/2$ and concavity of $1-\exp(-x)$ on $[0,1]$. Thus the probability of a sum below $pZ/5$ is at most $\exp(-pZ/(10bc))$.

For unit $u\in V$ take squared entries, so $b=4\beta^2$. Use a Euclidean $p/100$-net of at most $(1+200/p)^K$ points. The squared norm after restriction changes by at most twice the net radius. For the second property use the same parameter mesh as in the packing argument and weights equal to the squared distances to integers on $I$, at most $1/4$. These distances change in Euclidean norm by at most $e_{\rm tol}/8$ on any subset within a mesh cell, even across a wrap. A frequency with squared norm above $L$ has a net point of squared norm at least $L/2$, so the weighted bound there implies the claim except with probability at most $\exp(-10^4 K)$ per point. The bounds absorb both nets and the list.

### Copying the exceptional part

Fix such an $S$. For each system match all $g$ outside $I$. To do so take all the latent variables used by $g^0$ on those indices from the reference. Denote their positions by $P$. Also use the reference coins on $S\setminus I$. Fill the latent variables outside $P$ from a fresh actual formal draw. Keep the remaining coins for later. Forcing the latent variables in $P$ can change only polylogarithmically many physical bits per discarded index. Along with the neighborhoods this uses less than $n^{3/4}/2$ errors at large orders.

Let $x$ be the reference $g$ on $I$ and $m$ its conditional mean given $S$ and the reference values at $P$. With probability $1-o(1)$ over the reference, for all systems
$$
                          \|P_V(x-m)\|\le D^6\sqrt K\,\ln n .
$$
Given these values, the coordinates depend on at most $D$ independent latent variables each, plus independent coins. A dependency graph has maximum degree at most $D^2$. For a unit linear form, color the graph and use the independent bounded-variable exponential estimate in each color, then Hölder over colors. This bounds the two-sided tail above $t$ by $2\exp(-t^2/(8D^2(D^2+1)))$. A $1/2$-net in each space and union over systems suffice. The argument conditions separately for each system.

Now write $y$ for the $g^0$ of the hybrid draw on $I$ plus $1/2$ on $S\cap I$. By local agreement each coordinate mean differs from $m$ by $\widetilde O(1/n)$. This uses the fresh draw on unmarked variables and the identical fixed values on marked ones. Each covariance of two coordinates with disjoint latent dependencies is also $\widetilde O(1/n)$ by comparison with the independent law. All other entries are bounded by $4D^2$, with at most $D^2+1$ such entries in each row. Thus the covariance has operator norm at most a polylogarithm. We may and do choose the original bound $D$ sufficiently large for this estimate to be at most $D^{10}$. Indeed the local bound for at most $2D$ variables is $O(D^2/d)$, and we can include $n/d$ in $D$.

By the second moment bound on $V$ there is a draw feasible for the original table with
$$
                       \|P_V(y-x)\|\le 3D^6\sqrt K\,\ln n .
$$
This selection can be made separately on every table. It is the unmodified underlying witness that must be feasible. The hybrid values are used only to set bits within the error allowance.

### Choosing the reserved coins

On $V$, the operator $Q=P_V P_{S\cap I}P_V$ has eigenvalues at least $p/10$ by (3). Give the coins on $S\cap I$ independent means $1/2$ plus the respective coordinates of
$$
                     P_{S\cap I} Q^{-1}P_V(x-y).
$$
Here the inverse acts on $V$ only. Each change is bounded by
$2\beta(10/p)3D^6\sqrt K\ln n<1/4$ eventually. Thus the new mean of the integer coordinates agrees with $x$ on projection to $V$.

Apply the [Fourier matching calculation](counts.md#hitting-the-exact-integer-target) to the difference of the integer vectors, retaining the deterministic part $g^0$. Its Euclidean norm before applying $A$ is at most $2D\sqrt{nD}$. When $\|v_{S\cap I}\|^2>100K$ the characteristic function has modulus at most $\exp(-100K)$ since every random bit has variance at least $3/16$. Otherwise (3) ensures a short frequency, so the linear phase is at most $4\pi D\sqrt{nD}\,e_{\rm tol}$. The remaining centered phase errors have sum at most
$100\|v_I\|_\infty\|v_{S\cap I}\|^2=o(1)$.
Thus the real part is nonnegative in this region. On the box $[0,1/(100nD^2rM)]^r$ its value is at least $1/2$, by direct summation of the raw phases, and the volume is at least $\exp(-K)$ for $r\ge1$. Exact matching follows, trivially also when $r=0$.

This already proves the integer claim. Use one system for each possible path, with the columns in (1), so the coefficient bound remains polynomial. Take $K$ a large enough multiple of $(q+1)\ln^2 n$ for $q$ questions. The number of paths is at most $\exp(O(q\ln n))$.

## Real coefficients and a reference with dependent bits

We adapt the [joint concentration proof](joint.md#joint-concentration-limits-separated-subsets) for $q\ge1$ score comparisons, allowing even three-way comparisons with zero. Put $n'=2nD^2$ with $D$ integral. For each possible query record the dyadic magnitude interval of its score or an exact zero. The [bound on numbers of scales](joint.md#few-scales-even-at-unrestricted-precision) uses only that the score is affine in the **original Boolean monomials**, at most $nD$ of them. Thus there are at most $H=(6(n'+1)^2)^q$ labels consisting of the comparison path and all its records. Ignore labels of probability below $\epsilon_0=1/(nH)$ under the reference. For one remaining label, use $\Delta_j$ equal to the upper endpoint of each recorded interval or zero for a tie. Use the columns $B_e$ in (1) of these $q$ scores, without constants.

Call a set separated when the sums of any two different subsets of these columns differ by more than $\Delta_j/(4n')$ in at least one coordinate $j$. We claim there are no $m$ disjoint separated sets of size $h$ where
$$
           m=\lceil 20(D+1)/p\rceil,\qquad
           h=\lceil10(\ln(1/\epsilon_0)+q\ln(100n'))\rceil .
$$
As in the joint argument, choose $\sigma_j=\Delta_j$ when positive and sufficiently small positive substitutes on ties preserving these strict separations. Write $c_e$ for the columns rescaled by $1/\sigma_j$ per row. For the rescaled random score vector $W$ on the reference word, Gaussian integration gives
$$
     \epsilon_0\exp(-q/2)\le\mathbb E_G
               |\mathbb E\exp(\mathrm i\langle G,W\rangle)|
$$
for independent standard normal $G$ in dimension $q$. The inner expectation is over the entire reference experiment for **fixed** scores.

Put $u_e=\sin^2(\langle G,c_e\rangle/2)$. Conditioning on the reserved set and the background, (2) shows the conditional characteristic function has modulus $\prod_{e\in S}\sqrt{1-u_e}$. By Hölder over colors, followed by independence within each color, the unconditional modulus is at most
$$
       \mathbb E_S\prod_{e\in S}\sqrt{1-u_e}
                    \le\exp\left(-\frac p{4(D+1)}\sum_e u_e\right).
$$
Indeed each column contributes a factor at most
$1-(p/2)(1-(1-u_e)^{c/2})\le 1-pu_e/4$ before taking the $c$-th root.

If the claimed disjoint sets existed, retain only their terms in this last bound. Apply Hölder again, this time to the Gaussian integral over the $m$ sets. The answer is at most the maximum over those sets $J$ of
$$
 \mathbb E_G\exp\left(-\frac{mp}{4(D+1)}\sum_{e\in J} u_e\right)
          \le \mathbb E_G\prod_{e\in J}(1-3u_e/4)
          \le (30n')^q\exp(-h/4).
$$
The final inequality is the independent mean-$1/4$ bit difference calculation in the [joint argument](joint.md#joint-concentration-limits-separated-subsets), now with separation $1/(4n')$. This contradicts the displayed lower bound.

Therefore mark fewer than $mh$ indices and express every other column up to the tolerances $\Delta_j/(4n')$ by a signed combination of fewer than $h$ common columns, as in [the maximal-set proof](joint.md#matching-a-whole-path). Match those integer combinations of $g$ coordinates and the marked entries. Since $\sum_e |g_e(x)-g_e(y)|\le 2nD^2=n'$, the error in any score is at most $\Delta_j/4$ and all decisions agree.


Each retained label gives an integer system with $O((q+1)\ln n)$ rows of coefficients in $\{0,\pm1\}$ and $O((D+1)(q+1)\ln n/p)$ marked indices. Thus taking $K$ a sufficiently large constant times $(q+1)\ln^2 n$ works for some fixed $\epsilon>0$ since $\alpha<1/8$. Choose all systems from the probabilities under the whole reference law **before sampling the reference**. The discarded labels have total probability at most $1/n$. A single reference satisfying the simultaneous matching conclusion and having a retained label therefore exists. Match that label separately on each table. The corresponding word follows the entire path.

For example one may pair selected public edge bits with a distinct test bit, sum their products with arbitrary signs, and then rescore those same pairs according to previous comparisons. Within the same interaction and depth limits additional linear comparisons can use any physical positions by including their singletons. It does require a fixed sparse interaction family. It gives neither a common complete reply nor a statement about later nonflat calls. The adversary is an existence argument with free computation, not an algorithm for producing physical flags or signing.

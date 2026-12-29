# Loose signing with one surviving response

This is a sufficient problem for unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). It needs no count of possible tables, no list of modulations and no comparison with the mean of any quadratic statistic. Ask for loose linear bounds and **some mass left after filtering**. Either of two filters will do. On a known table fair signs work with probability tending to one if $k\delta^2\to\infty$. An elementary expectation argument handles smaller supports. The outstanding issue is deterministic selection from a supplied table with all observations charged.

One case uses only the ordinary products to evaluate the filters. It includes one flat input **throughout the actual relative walk**, even when a request concerns very few columns. The filtered linear tests remain additional requirements on the choice of signs.

## The task

Use dyadic width $d$, at most $2d$ inputs $f_i$ of norm at most one, restricted to any $k\ge1$ positions. Use a raw sign Hadamard $A$ with subprobability weights $w_{ip}\ge0$ on the tests
$$
   a_{ip}=f_i\odot A[p,:],\quad
   G=\sum w_{ip} a_{ip}a_{ip}^\top,\quad D=\operatorname{diag}G .
$$
The diagonal matrix $D$ is public since the entries of $A$ are signs. Require $\max D_{jj}\le2/k$. Write
$$
 L_*=\lceil\ln(128d^2)\rceil,\quad
 \epsilon=10^{-16}/L_*^2,\quad B\ge10 L_*,\quad
 \delta=\epsilon/(10^9 B^2 L_*),\quad \Gamma=100B^2/\delta^4.
$$
Take a known polylogarithmic $B$. The ordinary version uses $G'=G$. The capped version uses $G'$ with weights $\min(w_{ip},\Gamma/k)$ and the **same original** $D$. Either version can be used at any call.

Put $L=k(G'-D)$ on the chosen positions. Its eigenvalues are in $[-2,k]$ and its trace is nonpositive. Use two fixed symmetric contractions $P_+,P_-$, both functions of $L$, with scalar values in $[0,1]$ as follows.

| Filter | Value at least $1-d^{-20}$ | Value at most $d^{-20}$ |
|---|---|---|
| $P_+$ | $x\le\delta/2$ | $x\ge\delta$ |
| $P_-$ | $x\le-\delta/8$ | $x\ge0$ |

The specified rational functions below have no discontinuity. The plus filter allows small positive eigenvalues. The minus filter keeps only a part where the excess essentially cannot be positive.

**Request.** Return signs $z$ on these positions and a choice of filter. Supply $v=P_\pm z$ to Euclidean error $d^{-6}$, or evaluate it by other charged means. For the exact $v$, require
$$
\begin{split}
 \|v\|_\infty&\le B,\qquad |a_{ip}^\top v|\le B\|f_i\|_2 ,\\
 |a_{ip}^\top v|&\le\delta^2\quad\text{if }w_{ip}>\Gamma/k
                                      \quad\text{(capped version only)},\\
 \|v\|_2^2&\ge
 \begin{cases}
 k/16 & (+),\\
 \delta k/64 & (-).
 \end{cases}                                                        \tag{1}
\end{split}
$$
All the upper tests are loose linear tests on $z$ in units of their coefficient norms. The lower test can instead require at least $k/(64B^2)$ coordinates of magnitude at least $1/8$ for plus, or at least $\delta k/(256B^2)$ of magnitude at least $\sqrt\delta/16$ for minus. The proof below only uses these counts.

**Result.** A uniform deterministic solution for $n$ inputs of cost $\widetilde O(nd)$ scalar probes, including the response, implies deterministic $\widetilde O(md)$ scalar probes for sharp HS for all real banks. In charged exact-real time the same implication holds if polynomially bounded integer forward products also cost $\widetilde O(d)$ in that model. The reductions can use a polylogarithmic list of proposed responses with just one success, even if the successful candidate differs by completion. In that case include the corresponding signs and choice of filter with each proposal.

## Why spread is available

Either at least $k/4$ eigenvalues are at most $\delta/2$, or more than $3k/4$ are above it. In the latter case the sum of negative magnitudes exceeds $3k\delta/8$. Since each is at most two, at least $\delta k/8$ eigenvalues are at most $-\delta/8$. Thus for one of the filters $P$,
$$
 t=\operatorname{tr}P^2\ge (1-d^{-20})^2
                        \begin{cases} k/4 &(+),\\ \delta k/8 &(-).\end{cases}
$$
For fair signs $\mathbb E\|Pz\|^2=t$. Even a crude lower bound gives probability at least $t/(2k)$ of attaining half this mean since the variable is at most $k$. For the capped version use
$$
 \Gamma (Pa_{ip})(Pa_{ip})^\top\preceq kP G'P
       = P L P+k P D P\preceq 3 I
$$
on each capped row, by the filter conditions and the diagonal bound. Thus the extra linear tests also allow at least $B$ times the coefficient norm. The chance of missing any upper bound is at most $2(k+2nd)e^{-B^2/2}$. This proves existence at all sufficiently large widths.

For the qualifying filter the failure probability from the lower test alone is at most $\exp(-t^2/(32k))$. Apply the [Gaussian upper tail calculation](filtered.md#failure-probability) to $I-P^2$ at parameter $t/(8k)$ and use $\|z\|^2=k$. For small supports the preceding elementary existence proof suffices. One can also solve requests of polylogarithmic size by reading their columns. With those columns known, try both filters by conditional expectations. For the qualifying filter use the score
$$
 \|Pz\|^2 - k\sum_b \sum_{\sigma=\pm1}\exp(B(\sigma b^\top z-B)),
$$
where $b$ runs over all nonzero coefficient vectors normalized to unit length. Its expectation exceeds $t/2$. Conditioning one sign updates quadratic and linear moments explicitly. A final score above $t/2$ proves both the required mass and all upper tests. This costs $\widetilde O(nd)$ for polylogarithmic $k$, with the exact-real operations of the walk.

## From one response to the sharp peak

The two upper bounds on the filtered scalar function give, on the plus and minus choices respectively,
$$
           v^\top(G-D)v\le
             \begin{cases}\delta\\0\end{cases}
                +d^{-38}+\delta^4 .                                 \tag{2}
$$
Indeed bound $x P(x)^2$ on the whole spectrum, divide by $k$ and use $\|z\|^2=k$. The restored heavy rows cost at most $\delta^4$ since their original weights sum to at most one. A loose peak on those rows without the tighter test could lose this conclusion.

In probes the request also gives the needed bounded products. Set all weights to zero and use a prescribed half-indicator of norm one on all $d$ positions. Only plus can attain the mass bound at large width, $P_+$ is a scalar within $d^{-20}$ of one, and so the signs themselves have peak at most $2B$. Apply [the loose list implication](list.md). For the count alternative a minus response at zero is identically zero or bounded by $d^{-20}$ per coordinate, so the same reasoning applies.

Prepare the light inputs and weights as in the [partial-assignment reduction](partial-energy.md#spending-one-response-in-the-walk). Here are details with sufficient slack. At a given step of the relative walk write the affine tests as
$a_{ip\sigma}=U_i+\sigma A[p,:]\odot V_i$
with $|U_{ij}|+|V_{ij}|\le|u_{ij}|$. Set
$$
    R=\lceil10^5 B^2 L_*/\delta\rceil,\qquad
    M_0=64B,\qquad \zeta=\epsilon\delta/(10^6 R M_0^2).
$$
Read one row $r_0$ and the columns where any normalized input coordinate exceeds $\zeta/\lambda$ in absolute value. There are at most $m\lambda^2/\zeta^2$ such columns. On the remaining light set, $\|U_i\|\le\zeta$. Take inputs $V_i$ with weights estimated within $\zeta$ in total absolute error from the normalized walk weights summed over orientations, and $r_0\odot U_i$ with zero weights. Estimates can be made by paired scores using $m$ products as in that reduction.

At each request keep from the $N$ unserved light positions those with $D_{jj}\le2/N$. At least $N/2$ remain since $\operatorname{tr} D\le1$. Call their number $k$. On these positions make a request. Pad the returned vector with zeros elsewhere. Multiply the **reported** vector by $16$ in the plus case or $32/\sqrt\delta$ in the minus case, obtaining $y$. Mark as served every remaining position with $|y_j|\ge1$. With the counts in (1) this serves at least $k/(64 B^2)$ or $\delta k/(256 B^2)$ respectively. For the norm version the same counts follow directly by bounding the squares on the other coordinates by $1/64$ or $\delta/256$. The scaling tolerates the reporting error. Both scales satisfy
$$
   \|y\|_\infty\le M_0/\sqrt\delta,\qquad
   |a_{ip}^\top y|\le M_0\|f_i\|_2/\sqrt\delta .
$$
For implementation the latter can be tested on normalized nonzero restrictions, omitting zeros. Replacing the exact response before scaling costs at most $d^{-6}$ on any such normalized projection.

The accepted vectors can be required to satisfy
$$
     y^\top(G-D)y\le
             \begin{cases} 512\delta &(+),\\
                          2048\delta^3 &(-).
             \end{cases}                                             \tag{3}
$$
Indeed (2) has slack after scaling and the perturbation in the quadratic is $O(\delta^{-1} d^{-11/2})$ by $\|G-D\|\le2$. Products evaluate all the bounds above except for the counts and coordinate tests, which are direct. Rounding each normalized input times $y$ to denominator $d^{20}$ costs at most $d^{-19}$ per output, giving error $o(d^{-10})$ in (3). Check midway between the bounds proved for a good candidate and the acceptance tolerances, for example with $M_0$ replaced by $56B$ and the right sides of (3) multiplied by $0.9$. Reject candidates outside the coordinate bound before doing the products. No verification of an inverse or the reported filter choice is necessary. This is why lists work.

There are at most $R$ calls by geometric decrease, and at most $\lceil256 B^2 L_*\rceil$ plus calls regardless of how many times minus was used. Sum (3). The plus cost is at most $512\delta\lceil256 B^2 L_*\rceil$ and the minus cost at most $2048R\delta^3$. Their sum is below $\epsilon/2$ for large enough $d$. The key is the different accounting. A minus step can cost far more in scaling and can serve far fewer coordinates. Its permissible excess before scaling is correspondingly tiny.

Pad the list to $R$ with zeros, then multiply each vector by $\sqrt R$. The mean coordinate squares are at least one on all light positions. The mean weighted excess is the sum just bounded. Replacing the weights by the true weights and restoring the affine offsets costs at most $10R M_0^2\zeta/\delta<\epsilon/2$. Indeed for a single $y$ both the pure projection and the diagonal root mean square are bounded by $M_0/\sqrt\delta$, and both offset terms by $\zeta M_0/\sqrt\delta$. Apply the difference of squares. This yields precisely the light-list inequality (4) in [the partial-assignment proof](partial-energy.md#spending-one-response-in-the-walk). The coordinate and projection bounds stay polylogarithmic after scaling. The heavy list, averaging, choice of a common larger bound on the steps, all proposal comparisons and the survival argument there now apply. This includes the scan fallback for $m>d$ and small widths. No request has assumed simultaneous cheap access across different states of the walk.

## Explicit filters and their cost

Put $W=(3 I+L)^{-1}$, so $0\prec W\preceq I$. In the scalar variable $r=1/(3+x)$ let $h$ be the midpoint of the two transformed endpoints in the desired row of the filter table. Define
$$
    P(x)=\Pr[\operatorname{Bin}(N_0,r)\ge N_0 h],
    \qquad N_0=\lceil 10^7 L_*/\delta^2\rceil.
$$
This is a polynomial in $r$. The transformed endpoints are at distance at least $\delta/128$ from each other, so the elementary exponential bound on a binomial tail gives error below $d^{-20}$ as required. For evaluation on a given $z$, set $b_j$ initially to $z$ for $j\ge N_0h$ and zero otherwise, $0\le j\le N_0$. Repeat the replacement
$$
        b_j \longleftarrow b_j+W(b_{j+1}-b_j)
$$
simultaneously $N_0$ times, dropping the last slot each time. The final slot is the required response. This is stable in the sum of squared norms. In a common eigenbasis each component is a convex combination, and summing the convex bounds on squares costs at most the previous sum. Thus inverse applications on polynomial size inputs to Euclidean accuracy $d^{-10}$ suffice since the number of slots and rounds are polylogarithmic.

For the capped version on any subset,
$$
    kG'\preceq \Gamma\sum_{ip}a_{ip}a_{ip}^\top
         = \Gamma d\operatorname{diag}\Big(\sum_i f_i^2\Big)
$$
by column orthogonality, with entrywise squares. Hence if $J=d\max_j\sum_i f_{ij}^2$ is polylogarithmic, the spectrum of $3I+L$ lies in $[1,3+\Gamma J]$. Simple iteration with step $1/(3+\Gamma J)$ from zero achieves the inverse precision above in polylogarithmically many applications of $G'$. For instance use $\lceil30(3+\Gamma J)\ln d\rceil$ steps. For a vector $x$, apply $G'$ by multiplying each $f_i\odot x$ by $A$, weighting, then multiplying by $A^\top$, multiplying entrywise by $f_i$ and summing. Round both product arguments to denominator $d^{30}$. With $n\le2d$ and weights at most one this gives error below $d^{-23}$ per application in Euclidean norm, absorbed by the contraction and the factor $k\le d$. Initial right sides have norm at most $d^2$ at large widths by the slot bound, and all intermediates and grid numerators have polynomial size. The cost is $\widetilde O(nd)$ given cheap products in both orientations. For universal probe solvers cheap products can be obtained from signs alone at zero weights if those signs can be chosen without reporting responses.

One example is an original bank satisfying $d\max_j\sum_i u_{ij}^2=\mathrm{polylog}(2d)$. Its walk requests meet this bound on $J$ on **every** selected set since $|U_{ij}|+|V_{ij}|\le|u_{ij}|$. This includes the single flat case, where $J\le1$. The conclusion concerns evaluating a given proposal and checking the relaxed acceptance bounds of the walk. Exact decisions at equality in (1) are unnecessary. How to obtain the signs meeting the filtered tests remains open.

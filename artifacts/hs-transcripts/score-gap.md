# An HS leaf with no bounded final estimator

Does [robust success](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md) control the potential used by the [quadratic signing walk](../kh-sprint-2026-12-19/h1/contrast.md#rounding-with-relative-steps)? Even when **all** Hadamard completions are allowed, a certificate costing $4d$ probes can attain the HS target while every possible mask has polynomially large final score on some consistent table. Getting even a bounded score for a single mask needs $\Omega(d)$ further adaptive probes. This extends the [hidden-permutation separation](estimator.md#a-common-hs-mask-can-precede-every-bounded-final-score) to a different bank and an unrestricted transcript.

Take one input, $d$ a sufficiently large power of two, $\lambda=\sqrt{2\ln(4d)}$, $r=\lfloor\lambda^2\rfloor+1$ and $T$ the least power of two at least $r$. Put $N=d/T$. Index physical rows by $(y,a)$ and columns by $(b,j)$, with $y,j<N$ and $a,b<T$, all indices starting at zero. Use the indicator of the $r$ columns with $b<r$ and $j=0$.

Observe the four entire columns with $b<4$, $j=0$, obtaining the corresponding values of $W_T[a,b]$, independent of $y$. This is the transcript $\tau$. On these columns take the signs $(+,+,+,-)$, with all other signs arbitrary. The four-column sum always has magnitude two. Thus on **all** completions, even arbitrary sign tables, the peak after input normalization is at most $(r-2)/\sqrt r<\lambda$. This is the two-sign stopping rule in [the equal-magnitude case](stopping.md#equal-magnitudes-sharp-up-to-a-constant-on-disjoint-supports).

Use the following subfamily of [grids](../h-geometry/blocks.md) only to witness **lower** bounds.
$$
 A[(y,a),(b,j)]=W_T[a,b]\,\epsilon_{yb}\,W_N[y,j],
 \qquad \epsilon_{yb}=1\quad(b<4\text{ or }b\ge r).
$$
The other signs are independent. Distinct $y$ give orthogonal rows by the sum over $j$, and equal $y$ use orthogonality in $a$. For any proposed mask the first four signs have a Walsh peak at least two by Parseval. For each $y$ choose a maximizing $a$ and make all $r-4$ remaining summands reinforce it. Hence $D_X(\tau)=(r-2)/\sqrt r$ exactly.

After $Q$ further probes giving all-positive $\epsilon$ answers, let $q_y$ count how many of the $r-4$ private signs at $y$ were determined. A scalar probe determines at most one private sign, so $\sum_y q_y\le Q$. For any proposed mask choose for each $y$ a row and make all untouched active signs reinforce the contribution already fixed there. The absolute raw sum is at least $r-4-q_y$. All these choices coexist in one successful replay of the transcript. The completion can depend on the mask.

In the outer score $F_A(s)$ all active entries are retained, since $\theta=\lambda/\sqrt r<1$. Pairing the two orientations gives
$$
 F_A(s)=\frac1d\sum_p
 \frac{\cosh(\theta\sum_{b<r}A[p,(b,0)]s_{b,0})}{\cosh(\theta)^r}
 \ \ge\ \frac{\cosh\big(\theta\max(0,r-4-Q/N)\big)}
                   {T\cosh(\theta)^r}
$$
on that completion, by Jensen over the $N$ selected rows.

At $Q=0$ the lower bound is $d^{2(1-\ln\cosh 1)+o(1)}$. For any fixed positive cap, a mask respecting that cap on every completion requires
$$
 Q\ge N\left(r-4-\frac{r\ln\cosh\theta+O(\ln T)}{\theta}\right)
 \ge \left(\tfrac12(1-\ln\cosh 1)-o(1)\right)d .
$$
For comparison, reading all active columns and minimizing the conditional expectation of $F$ one coordinate at a time costs $O(dr)$ work and ensures $F\le1$. Its initial mean is one since each product factor averages to one. A score at most one also implies the HS peak by the original product argument. This example rules out a converse on the same transcript. It permits a near-linear implementation of the sufficient estimator.

For $d=1024$, $r=17$, $T=32$. The common peak is $15/\sqrt{17}$, below $\sqrt{24\ln 2}$. The lower bound at $Q=0$ exceeds four. This tests the potential formula. The original implementation would use the small-order scan here. An input with $r\le\lambda^2$ would already pass with no observations by the triangle inequality. Choosing the next integer makes this a nontrivial certificate.

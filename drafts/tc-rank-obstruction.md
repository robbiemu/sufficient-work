# When no rescaling can certify a one-row model

The [one-row certificate](tc-one-row.md) uses a uniform operator-norm guarantee for a scalar diagonal plus one direction. The following obstruction gives that test every advantage. Choose the scalar, keep up to $r$ arbitrary directions, and compare with the true damped matrix. The directions may depend on the entire matrix. Failure rules out this particular type of certificate, even if the optimizer is free. It cannot rule out a [directional prefix](tc-directional-prefix.md).

## Optimal relative tolerance

Let $H$ be positive definite with eigenvalues $h_1\ge\cdots\ge h_d>0$. For $0\le r<d$,
$$
 \min_{\alpha>0,\,Y\in\mathbb R^{r\times d}}
 \frac{\|H-\alpha I-Y^\top Y\|_2}{\alpha}
 =\frac{h_{r+1}-h_d}{h_{r+1}+h_d}. \tag{1}
$$
Indeed, if the left side is at most $\eta<1$ for a pair $(\alpha,Y)$ then $h_d\ge(1-\eta)\alpha$. The span of the leading $r+1$ eigenvectors meets the kernel of $Y$ nontrivially. Evaluating on a unit vector there gives $h_{r+1}\le(1+\eta)\alpha$. These bounds imply (1) as a lower bound, also trivial for $\eta\ge1$. Conversely set $\alpha=(h_{r+1}+h_d)/2$. Use $Y^\top Y$ with the first $r$ eigenvectors of $H$ and weights $h_i-\alpha\ge0$. All remaining eigenvalues are within $(h_{r+1}-h_d)/2$ of $\alpha$.

In particular, when $X$ has $n<d$ and $H=X^\top X+\lambda I$, the minimum eigenvalue is $\lambda$. If $\mu_{r+1}$ is eigenvalue $r+1$ of $X^\top X$ in descending order, the optimum is $\mu_{r+1}/(2\lambda+\mu_{r+1})$. To have relative error at most $1/20$ one must have $\mu_{r+1}\le 2\lambda/19$. For instance, for $X=[I_2\;0]$, $\lambda=1/75$ at $d=3$. One arbitrary direction requires tolerance at least $75/77$, while two directions recover the exact matrix.

The row-discarding version imposes another simple check. If $X$ splits into the retained row and a discarded part $R$ with nontrivial kernel, the error of the unit-diagonal proxy is $\|R^\top R+(\lambda-1)I\|_2$. For it to be at most $1/20$, a null vector requires $\lambda\ge19/20$. Every column of $R$ then has squared norm at most $1/10$. As $\|X\|_F^2=50d\lambda\ge47.5d$, the retained row must carry at least $474/475$ of the energy. The same argument applies to a rescaled scalar proxy with a relative tolerance of $1/20$ by dividing all energies by the chosen scalar. A null vector of $R$ is automatic for $n\le d$. The [constructive family](tc-one-row.md) has $n=d+1$ and an invertible discarded block, so this obstruction need not apply there.

## Exact test on a small submatrix

Require $r+1\le n<d$, so the column nullspace is nontrivial. Use the original binary32 inputs as exact dyadics $X=A/S$ with $A$ integral and $E=\|A\|_F^2$. Let $G$ be the Gram matrix of $r+1$ selected rows of $A$. For positive integers $p,q$, test
$$
 50d q G-p E I \succ 0. \tag{2}
$$
A pass means the span of those coordinate vectors in the sample space has Rayleigh quotients of $XX^\top$ strictly above $(p/q)\lambda$ where $\lambda=E/(50dS^2)$. Thus at least $r+1$ eigenvalues are strictly above that level. Otherwise the span would intersect the complementary spectral subspace nontrivially. Both Gram matrices have the same positive eigenvalues. Hence $\eta$ in (1) must be strictly greater than $p/(2q+p)$. A failed test gives no upper bound on the optimum.

The [audit](../scripts/audit_tc_c2_rank.py) uses integer row products and the leading principal minors criterion. The fraction-free elimination step updates the trailing entries by subtracting the outer product from the pivot times the current block and dividing by the preceding leading minor. This is the Schur complement recurrence scaled by the current leading minor. By induction the pivots are the successive leading minors, and the audit checks each division for zero remainder. A zero or negative pivot fails. The selected indices are $\lfloor j(n-1)/16\rfloor$, $j=0,\ldots,16$. One check uses $O(nd+(r+1)^2d)$ operations to decode the full input, compute energy and form $G$, then $O((r+1)^3)$ integer operations per ratio. Intermediate determinant bit lengths and the full decoded matrix in the replay are additional costs. The audit consults no weights or codes.

Run **python3.11 -B scripts/audit_tc_c2_rank.py --self-test** with NumPy. The equality fixture $X=[I_{17}\;0]$ has $1=100\lambda$ and therefore fails the strict test at 100. A duplicate among the selected rows fails every positive level. Without the nullspace condition the inference about relative error fails. For $X=I_{17}$ and $r=16$, (2) passes at $p=q=1$, but $H=(51/50)I$ has optimum zero. The [follow-up protocol](../artifacts/tc-decision-sprint/extensions.md) fixes the ratios and sampling before the panel audit.


## Trained inputs

On the ten pinned $248\times896$ banks at layers 4, 8, 12, 16 and 20, the [exact audit](../artifacts/tc-decision-sprint/c-rank.jsonl) took 1.036 seconds in total on one Spark CPU worker. Each cell is the **strict lower bound** from the largest passing ratio in the frozen list for $r=16$.

| Input | Layer 4 | Layer 8 | Layer 12 | Layer 16 | Layer 20 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prose | $25/27$ | $25/27$ | $25/27$ | $5/6$ | $1/2$ |
| Code | $25/27$ | $25/26$ | $25/26$ | $1/2$ | $1/2$ |

Every required tolerance exceeds $1/2$, already ten times the target. Even choosing the scalar and all 16 positive directions after seeing each matrix cannot attain $1/20$. This explains why the [one-row example](tc-one-row.md) does not supply a trained-layer shortcut with the same uniform spectral guarantee. It leaves nonuniform diagonals and decision-specific error bounds open. On the very same banks a [directional table](tc-packed-prefix.md) certifies 230 steps by bounding only the coefficients that the rounding path uses.

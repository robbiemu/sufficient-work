# Independent check of the iid orientation bound

The [single-pair result](../tail-objections/identical-laws.md) holds under its conditional hypotheses. For each fixed $\kappa\ge3$ and $1/\sqrt d<a_d<1$ with $a_d\to1$, along $d=4^m\to\infty$ the supremum of $d^2\Pr(s<-a_d)$ tends to $(\kappa-1)/2$. Here $u,v$ are independent draws from a common centered unit law with second moment $I/d$, $s=u^\top v$ and $d^2\mathbb E s^4\le\kappa$. The dimension is the actual dimension of this subspace. All assumptions apply after observing every input used to choose the panel, lists and diagnostic.

## The upper bound and its endpoint

For iid draws, $\mathbb E s^j$ equals the squared norm of the order-$j$ moment tensor. The third tensor is traceless by centering and unit length. Multiplying its harmonic cubic by $\|x\|^{2j}$ and taking the Laplacian gives the factor $2j(2j+d+4)$. Dividing by $(2j+3)(2j+2)$ gives the trace factor $\ell_j$ in the proof. The adjoint of trace inserts a symmetrized identity, so each lift multiplies the squared norm by $\ell_j$. Testing the order-$(2k+1)$ tensor against this lift and contracting $k-1$ times gives (3) by Cauchy–Schwarz. Indeed $\ell_j^{-1}\ge (j+1)/(jd)$ for $d\ge2$. The zero cubic case follows from nonnegative odd moments. This validates (1) for integer $k\ge2$ with the corresponding moment cap.

For $k=2$, write $q=ds^2$, $w=da^2-1>0$, $b=1-(\kappa-1)/w$. Then $\mathbb E q=1$ and $\mathbb E[s(q-b)^2]\ge 2d(1-b)\mathbb E s^3\ge0$. On $s<-a$ the nonnegative test $(1-s)(q-b)^2$ exceeds $(1+a)(w+1-b)^2$. Its expectation is at most $\kappa-1+(1-b)^2$. Division gives exactly

$$
 \Pr(s<-a)\le\frac{\kappa-1}{(1+a)[(da^2-1)^2+\kappa-1]} .
$$

The cap floor $3d/(d+2)$ follows by projecting the fourth tensor onto the symmetrized squared identity. The projection has squared norm $3/[d(d+2)]$. Also $s^4\le s^2$ allows truncating the cap at $d$. At the left limit $a\uparrow1$, equality with (4) requires the squared dot to take only $1$ and $(d-\kappa)/(d(d-1))$ by equality in the squared test for $\Pr(s^2=1)$. Continuity and separation give finitely many support lines. Antipodal mass reaches half the collision mass precisely for balanced signs on each line. Isotropy forces each line's mass to be $1/[1+(d-1)^2/(\kappa-1)]$. The converse follows by sampling this signed equiangular tight frame. Allowing the law to vary preserves necessity by weak compactness and upper semicontinuity on closed tails $s\le-b$ for each fixed $b<1$. At $a=1$ strict failure is empty.

## Feasibility and sharpness

In the binary construction, the trace of a square equals the trace of its argument. The forms are alternating. For two different parameters the radical equations force $cx=t+e$ and $\tau(cx)=0$. Since $\tau(1)=1$, first $x=0$, then $e=t=0$. Squaring the character sum cancels every nonzero shift, giving cross-basis absolute dot $1/\sqrt d$. The upstream replay checks all required quadratic differences through $d=64$.

With $L=d/2+1$ bases and weights $\alpha$, the basis collision probability $\eta=\sum\alpha_j^2$ varies continuously from $1/L$ to $1$. For uniform signed vectors within each basis, $q$ equals $d,0,1$ with probabilities $\eta/d,\eta(1-1/d),1-\eta$. Setting $\eta=(\kappa-1)/(d-1)$ attains the cap throughout its feasible interval. The adverse probability $\eta/(2d)$ and the upper bound have the same scaled limit. Fixed $\kappa<3$ eventually violates the floor. This argument gives a lower construction for $k=2$ along the stated subsequence.

At $d=64,\kappa=3$ take one weight $1/84$, thirteen $2/84$ and nineteen $3/84$. Then $\eta=2/63$ and the risk is $1/4032$. The limiting upper bound $1/3971$ requires $3971/2$ frame lines for equality, so a strict finite gap remains.

## What happens at the cutoff

The [original example](../../probes/sharp.md) and [strict perturbation](../tail-objections/review.md) have query $(1,1,2)$ in the visible coordinates. Residuals change neither score numerator nor norm. With fixed tie priority the head and full rankings differ by one adjacent swap, giving Kendall $1007/1008$ and 15 common winners out of 16. The strict shifts cancel in the centered sums because $3\sum_{i=1}^{15}i=(15/47)\sum_{j=1}^{47}j$. For $x=(p+46t)/2$, the visible sums are $(x,12t,11t),(x,11t,12t)$ and the residual sums are $(3u-v)/4,(3v-u)/4$. Thus the two squared norms agree and are positive. The dot minus $4/5$ of either squared norm is $37(s+a)/40$, where $a=(8x^2+2080t^2-35)/37$. Hence the adverse tail measures actual centered cosine failures. The [orientation model](../../probes/orientation.md) at $\lambda=1$ has $\mu=37a/20$ and $V_1=(37/20)^2$.

At $t=1/1000,p=6-48t$ the predicted and antipodal cosines are $0.896041860159$ and $0.799885154147$. For the 64-dimensional law above (2) gives $0.000253256011$. Sending the positive perturbation parameter to zero in the strict family gives $a\uparrow1$ with both cutoff gaps bounded away from zero. At zero the antipodal cosine equals the permitted $4/5$.

## Three checks on the assumptions

* In four dimensions take the eight signed axes and all sixteen sign words divided by two, uniformly. The [exact check](check.py) reconstructs the 64-row decisions and updates for all 576 ordered draws. At the original threshold the risk is $1/24$ and the iid bound is $0.050330133427$. Filter draws by retaining fractions $(8,3,4,5,0)/8$ at dots $(-1,-1/2,0,1/2,1)$. Every row and column retains half its mass. Both marginals stay uniform and $\mathbb E s,\mathbb E s^2,\mathbb E s^4$ stay $0,1/4,1/8$. The third moment becomes $-1/16$ and risk doubles to $1/12$. This filter uses additional hidden information and violates conditional independence.
* The condition $a^2>1/d$ in (15) of the original example also needs $a>0$. With the same unfiltered law, $\kappa=2,k=2,a=-9/10$ gives $23/24$ against the invalid $625/3136$.
* At an interior threshold the optimized two-sided bound cannot always be halved. Uniform regular heptagon directions give $d=2,\kappa=3/2$ by averaging the Fourier modes of the dot powers. The three distinct off-diagonal dots solve $8z^3+4z^2-4z-1=0$ by summing the seven roots of unity. Exactly one root lies below $-9/10$. At $a=9/10$, the halved bound, actual risk and (2) satisfy $625/2211<2/7<12500/42009$.

The [local LESSER §6 formulation](../../../tc-overnight/reports/selection.md) receives a conditional risk statement for one pair at a fixed checkpoint with whole-pool centering. Extending the constant to many hidden pairs, estimating the conditional law before selection, and certifying exact cutoff savings under [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain open here.

This internal Codex audit used Python 3.11.15. Both upstream manifests and all five transcripts matched. From the repository root run the [replay](commands.sh) with Bash. It verifies the [pinned inputs](inputs.sha256), [local hashes](SHA256SUMS) and [exact-check transcript](check.txt). Decimal displays round rational results.

~~~sh
bash artifacts/tc-followup/reviews/iid/commands.sh
~~~

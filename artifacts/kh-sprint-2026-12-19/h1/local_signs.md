# The violating Gram moments also admit consistent local sign laws

Use the hypotheses and notation of [joint_gram.md](joint_gram.md). Its violating first and second moments can be chosen to have the following additional property. Let $\mathcal F$ consist of all sets of cells that contain at most $n^{4/3}$ **free** entries per row and $\delta d$ free entries per column. Here $\delta=2^{-32}$, and “free” means outside the fixed strips and the observations. There are genuine probability distributions on signs for every set in $\mathcal F$ such that

1. each distribution gives exactly the indicated first and second moments on its set and fixes every observed cell,
2. the distributions agree on every overlap.

In particular **every subset of at most $\lfloor n^{4/3}\rfloor$ cells** is covered for large $d$. At $n=\lfloor c d^{1/4}/\log d\rfloor$ this includes arbitrary subsets of size $\Omega(d^{1/3}/\log^{4/3} d)$ and some much larger sparse sets. Thus adding all quadratic inequalities valid on sign cubes of these sizes, even with fixed signs substituted, still fails to certify the peak from this transcript. We enforce both Gram equations in expectation. We do not require each local assignment to extend to a Hadamard, nor enforce the Gram equations multiplied by arbitrary local polynomials. This is neither a higher-degree sum-of-squares construction nor a global sign distribution.

## Restricted covariance

The case where the actual table already violates the bound uses point masses. Otherwise use the construction of [joint_gram.md](joint_gram.md). The initial covariance correction there has size at most $10^{-6}$ for all sufficiently large orders. Indeed from (7), (8) the two limiting upper bounds on that size are
$$
 (46\delta^{3/4}+2\sqrt{6\delta})^2,\qquad 9\delta.
$$
Both are below $10^{-6}$. The geometric correction therefore gives $\|W-\Pi\|_{\rm op}\le 18\cdot10^{-6}$, and the means at free cells are at most $.001$ in magnitude.

Take $X$ supported on the free part $S$ of a set in $\mathcal F$. As $E^\top X=0$,
$$
 \langle X,(I-\Pi)X\rangle
 \le3\|(I-\mathcal S)X\|_F^2
 \le3\big(\|P_0 X\|_F^2+\|XQ_0\|_F^2\big).
$$
For each column of $X$, the row support $T$ has size at most $\delta d$. The proof of (4) in the main note with (1) gives $\|(P_0)_{T,:}\|_{\rm op}^2\le8\sqrt\delta$, since $|C|\le n$. For each row of $X$, partition its column support into at most $\lceil n^{1/3}\rceil$ groups of size at most $n$. The squared operator norm of $Q_0$ restricted to these coordinates is at most
$$
 2\kappa^2\lceil n^{1/3}\rceil\le16\sqrt\delta
$$
by summing the squared bounds (4). Thus
$$
 \|W_{S,S}-I_S\|_{\rm op}\le72\sqrt\delta+18\cdot10^{-6}<.002.       \tag{1}
$$
This uses a full principal submatrix estimate. Small individual entries alone would allow much smaller sets.

## A compatible sign law on each set

Index free cells by $f,g$ and write $m_f=M_f$. Define a symmetric array $L$ with diagonal zero and
$$
 L_{fg}=\frac{\pi W_{fg}}{2(1-|m_f|)(1-|m_g|)}\qquad(f\ne g).
$$
By (1), $\|L_{S,S}\|_{\rm op}\le(\pi/2)(.999)^{-2}\cdot .004<.01$, since deleting the diagonal of a symmetric matrix increases its norm by at most a factor of two. Define $R$ with diagonal one and off-diagonal entries $\sin(L_{fg})$. On each such $S$, the operator norm of $R_{S,S}-I_S$ is at most $\sinh(.01)<1$. Indeed the entrywise $r$th power of $L_{S,S}$ is the compression of its $r$-fold tensor product to the span of the tensors $e_f^{\otimes r}$. Apply the sine series. This proves positive definiteness locally and makes no assumption about the full array $R$.

On $S$ take centered real Gaussian variables $G_f$ with covariance $R_{S,S}$. Independently for each $f$, independently of the Gaussians, use the fixed sign of $m_f$ with probability $|m_f|$, and otherwise use $\operatorname{sgn}G_f$. The resulting sign has mean $m_f$. For two standard Gaussian coordinates of correlation $r$, the signs have product expectation $(2/\pi)\arcsin r$. Indeed realize them by two unit linear forms on a rotationally symmetric planar Gaussian. They have opposite signs on angular fraction $\arccos(r)/\pi$. Thus for $f\ne g$ the centered covariance of the resulting signs is
$$
 (1-|m_f|)(1-|m_g|)\frac{2}{\pi}\arcsin(\sin L_{fg})=W_{fg},
$$
since $|L_{fg}|<.01$. The diagonals follow from unit squares. Put back fixed signs deterministically. The Gaussian laws and the independent coin laws restrict to exactly the same laws on every common subset, proving the promised consistency.

## Boundary

One cannot infer this from pairwise bounds alone. For three centered signs, pairwise product expectations all equal to $-1/2$ give a positive semidefinite Gram matrix with diagonal one, yet force the square of their sum to have expectation zero. The sum is odd on scalar signs, so its square is always at least one. The uniform principal norm bound (1) avoids this failure. A further test would be to impose conditional Gram identities against all local sign events.

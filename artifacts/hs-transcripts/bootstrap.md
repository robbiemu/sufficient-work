# A limit of sharpening a relaxed selector by products

In the [orthogonal example](converse.md#boundary-of-an-orthogonality-only-argument), products alone can leave a sharp signing out of reach. What if one also has a relaxed signing oracle for **every bank**, including adaptive shifts of the target? The obstruction below survives this extra access. It uses real orthogonal matrices with small entries. The [HS question](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) imposes the stronger condition that every normalized entry has magnitude exactly $1/\sqrt d$.

## Model and result

For sufficiently large $d$, put
$$
 \lambda_m=\sqrt{2\ln(4md)},\quad
 k=\left\lfloor\frac{d}{2(1+\lambda_1^2)}\right\rfloor,\quad
 L=\ln(2ed^2),\qquad C=\sqrt{8L/k}.
$$
The unknown $Q$ is real orthogonal with $\max_{i,j}|Q_{ij}|\le C$. Allow unlimited computation, exact products by $Q$ or $Q^\top$ at cost one per vector, and the following oracle at cost $m$ for a bank of $m\ge1$ real vectors. For $T=Q$ or $Q^\top$ it returns a shared sign mask $s$ and all $T(x_i\odot s)$, with
$$
 \|T(x_i\odot s)\|_\infty\le 2C\lambda_m\|x_i\|_2 .
$$
The multiplier $2C\lambda_m$ is $O(\ln^{3/2}(2md)/\sqrt d)$. The oracle is a fixed deterministic function of the orientation and the bank for this $Q$. The algorithm is deterministic and must work for **every** such valid function. There is no other access, including during setup.

Even for the single all-ones input, returning signs $s$ with $\|Qs\|_\infty\le\lambda_1$ requires worst-case cost $\Omega(d/\ln d)$. Sharp signs exist by the random-sign bound using the unit Euclidean norm of each row. Every bank admits a relaxed answer by the same argument using the entry bound. Thus a general conversion from these oracle guarantees to sharp selection in polylogarithmically many calls charged as above would need additional structure. This gives no lower bound for sign Hadamards, scalar-entry trees or an algorithm using the internals of a particular selector.

## Keeping products and selector answers consistent

Reserve $k$ coordinates in each space. Maintain an isometry between two subspaces, represented by a matrix $P$ zero on the orthogonal complement of its domain. Start at zero. Suppose the total cost is less than $k/2$ and append one final forward request on the algorithm's proposed signs. Each request adds at most its cost in dimensions.

For a forward block, remove the known domain projection from each vector. Map the span of the residuals isometrically into the reserved output coordinates perpendicular to the previous range. For a transpose block reverse domain and range. Each available space has dimension at least $k/2$ at block entry and has room for all the new directions. Answer by the extended isometry. Finally complete the map on the two remaining complements in one block, without the reservation restriction.

We show how to choose the extensions keeping every $|P_{ij}|\le C$, including at completion. For a forward block let $a_{ij}$ be the squared projection of domain coordinate $e_j$ on the new residual span. For a transpose block use the squared projection of range coordinate $e_i$ on its residual span. For completion use the forward rule. The running sum $V_{ij}$ of these numbers is at most two since all added domain spaces are mutually orthogonal, as are all added range spaces.

For existence, choose a uniformly random isometric injection into the available space of dimension $n\ge k/2$. Each fixed residual goes to a uniform sphere of its given radius in that space. Thus for the matrix increment $D$,
$$
 \mathbb E\exp(tD_{ij})\le\exp(t^2a_{ij}/k)\qquad(t\in\mathbb R).
$$
Indeed a unit sphere coordinate has odd moments zero and even moments $(2h-1)!!/[n(n+2)\cdots(n+2h-2)]$ by dividing the moments of a standard Gaussian coordinate by those of the Gaussian vector's length, which is independent of its direction. Comparing the exponential series gives the bound, since projecting a coordinate onto the available space has norm at most one.

Set $t=\sqrt{kL/2}$. The expected value of
$$
 \Phi=\sum_{i,j}\sum_{\sigma=\pm1}
       \exp(\sigma tP_{ij}-t^2 V_{ij}/k)
$$
after the extension is at most its current value. At each block we can afford a factor $1+1/d$. Over at most $d$ blocks including completion this keeps $\Phi\le2ed^2$, hence
$$
 |P_{ij}|\le L/t+2t/k=C .
$$

For a new selector request choose signs **before** the extension. Fair signs have positive probability of giving peak at most $C\lambda_m\|x_i\|_2$ for all the known parts, since each coefficient vector has norm at most $C\|x_i\|_2$ and a union bound costs at most $1/2$. Fix such signs. Use the corresponding signed vectors as one block. Each residual has norm at most $\|x_i\|_2$, so by the sphere estimate the probability of exceeding the same peak on any new part is at most
$$
 2md\exp(-kC^2\lambda_m^2/4)\le 1/(2d).
$$
Zero inputs cost no failure probability. Conditioning on success increases the upper bound on the mean potential by at most $(1-1/(2d))^{-1}\le1+1/d$. Some extension therefore respects both the peak allowance and the potential budget. This induction chooses each reply before seeing the next request.

Repeat an earlier selector answer verbatim on the same request. The completed $Q$ preserves all previous answers. Define the oracle elsewhere by the first valid mask in a fixed order, which exists by the entry bound. Thus one matrix and one deterministic oracle realize the entire run.

## Why the last signs fail

The domain spaces added on transpose requests are supported on $k$ coordinates, so together they receive at most $k$ of the squared norm of the final sign vector. After appending it, its remaining squared norm of at least $d-k$ goes through forward spaces into the reserved output positions. The transpose contribution is orthogonal to that forward component even when restricted to those positions. Hence
$$
 \|Qs\|_\infty\ge\sqrt{(d-k)/k}>\lambda_1 .
$$
For example $d=2^{20}$ gives $k=16644$, $C<0.12$ and a forced peak above seven against a target below six. If the first forward query sends a coordinate into the reserved space, some entry has magnitude at least $1/\sqrt k$. This step alone prevents applying this adversary unchanged to normalized sign Hadamards.

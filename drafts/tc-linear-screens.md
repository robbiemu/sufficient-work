# How many linear measurements can certify a batch of strict cutoffs?

The [cold row argument](strict-head-signs.md) can force a reader to inspect a class whose contribution could change a decision. What if a reader can inspect **any linear combination** of the weights? Here is an exact answer for a family of signed exponential sums. It gives different costs for acceptance and rejection, and a rank formula for simultaneous decisions. The [three-feature example](tc-template.md) realizes a separation on an actual softmax head.

## Model

First condition on public data. These can include all validation logits, labels, features, and the full weights of named classes. The remaining head ranges over an affine space with finite-dimensional real translation space $U$. No norm cap, quantization promise or other information restricts this space. A deterministic reader makes exact scalar linear measurements of the remaining coordinates. A row-valued response counts by the rank of its component forms on $U$. Include any such measurements made at setup. A choice of the next measurement can depend only on public data and previous answers.

At the head under consideration, let $L\subset U^*$ be the span of the forms queried on its run. Write $V=L^\perp=\{z\in U:\ell(z)=0\ \forall\ell\in L\}$. Every perturbation in $V$ gives the same run. Indeed it gives the same first response, then the same second query and response, and so on up to the same stopping decision. Fix the examples whose decisions are claimed **before** fallback. Other examples may be left for exact work. Soundness is required at every head in the model, including those outside a reader's usual success regime.

For each requested decision, suppose acceptance is equivalent to
$$
 D>\sum_{i=1}^m c_i\exp(a_i+\ell_i(z)),
 \qquad m\ge1,\quad D,c_i>0. \tag{1}
$$
Here $a_i$ are the current logits at $z=0$, $\ell_i$ are their changes as linear forms on $U$ and the positive constants are known from public data. The affine logit maps and their offsets are public. The reader is **not** given their values $a_i$ at the current head. Formula (1) is obtained by clearing the positive candidate denominator in a [head cutoff](../records/46d671dc-b29e-4546-b9c5-48de2f816e4b.md) when all unknown contributions are on one side. When the entire positive side is a single exponential with known positive coefficient, divide by its exponential factor. The forms in (1) then become differences. A positive offset plus a variable positive term need not reduce this way. For example $1+e^{2z}>e^z$ is true for all real $z$ without a measurement. Zero coefficients can be removed. A nonpositive $D$ gives unconditional rejection. A general sum with unknown coefficients of both signs requires a different analysis.

## Exact information criterion

For a probability vector $p$, define
$$
 B(p)=\sum_i p_i(a_i+\log c_i)-\sum_i p_i\log p_i,\qquad
 \ell(p)=\sum_i p_i\ell_i,
$$
with $0\log0=0$. Then the measurements logically determine the requested answer exactly as follows.

* **Acceptance** is certified if and only if the current point accepts and every $\ell_i$ belongs to $L$.
* **Rejection** is certified if and only if there exists $p$ with $\ell(p)\in L$ and $B(p)\ge\log D$.

Consequently, the least rank at a fixed head for a specified list of simultaneous correct answers is
$$
 \min_{(p_s)_{s\in R}}
 \dim\operatorname{span}\left(
 \{\ell_{si}:s\in A,\ 1\le i\le m_s\}
 \ \cup\ \{\ell_s(p_s):s\in R\}\right), \tag{2}
$$
where $A,R$ are the requested acceptances and rejections, and each rejection witness must satisfy $B_s(p_s)\ge\log D_s$. A measured average of logits can support several rejections, and its row need not be a coordinate vector.

This is an instance-wise certificate rank. The minimum chooses a design after fixing the instance. Once the forms and witnesses are fixed, a reader can query a basis and check all conditions from those responses and the public data, abstaining elsewhere. Indeed it can evaluate each needed average of actual logits using its known affine offset and the measured linear part. No head-dependent constants may be silently supplied to a running adaptive reader. Finding good witnesses cheaply or computing arbitrary real constants with finite precision is a separate problem. The [example](tc-template.md) has a fixed public construction attaining its profile without such a search.

### Proof

An unobserved form outside $L$ varies along some $z\in V$. Scaling and orienting this perturbation can send its exponential term to infinity. This prevents a guaranteed acceptance. If every form belongs to $L$, the right side of (1) is constant on the whole set of compatible heads.

For rejection, put $\Phi(z)=\log\sum_i c_i\exp(a_i+\ell_i(z))$. For every probability vector $p$,
$$
 \Phi(z)\ \ge\ B(p)+\ell(p)(z).
$$
This follows from weighted AM–GM on the support of $p$. Equality holds for the normalized positive terms at $z$. This is the usual [log-sum-exp conjugacy](https://www.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=107). Nonnegativity with a single negative exponential is also the AM–GM case of [Chandrasekaran and Shah, §2.1](https://users.cms.caltech.edu/~venkatc/cs_signomial_siopt16.pdf#page=4). We use the criterion to count the joint span of measurements across examples.

If $\ell(p)\in L$, the last term vanishes on $V$. Thus $B(p)\ge\log D$ implies rejection, including equality. Conversely, suppose $\Phi\ge\log D$ on $V$. Choose any Euclidean inner product and minimize
$$
 \Phi(z)+\tfrac{\epsilon}{2}\|z\|^2,\qquad z\in V,\quad\epsilon>0 .
$$
A minimizer $z_\epsilon$ exists since the objective is continuous and tends to infinity with the norm on this subspace. Let $p_\epsilon$ be its normalized positive terms. Comparison with zero and the first-order condition give
$$
 \epsilon\|z_\epsilon\|^2\le2(\Phi(0)-\log D),\qquad
 \ell(p_\epsilon)|_V=-\epsilon\langle z_\epsilon,\cdot\rangle .
$$
The restricted form tends to zero in norm. Also
$$
 B(p_\epsilon)=\Phi(z_\epsilon)+\epsilon\|z_\epsilon\|^2\ge\log D .
$$
Take a convergent subsequence of the probabilities as $\epsilon$ decreases to zero. Continuity of the entropy on the closed simplex gives the required witness, since the annihilator of $V$ is exactly $L$. This proves both directions without assuming that $\Phi$ attains its infimum. For example $D=1$ against $1+\exp z$ rejects everywhere with witness $(1,0)$, even though the sum never equals one.

Applying the two criteria to each requested decision proves the lower bound (2). Querying a basis of any feasible span as described above proves the reverse bound. For a single rejection the normalized terms at the center themselves give a feasible witness. One specially chosen scalar suffices in that instance-wise sense. If $r_i=c_i e^{a_i}/\sum_j c_j e^{a_j}$, the condition on $p$ is equivalently
$$
 \sum_i p_i\log(p_i/r_i)\le \log\left(\frac{\sum_j c_j e^{a_j}}{D}\right).
$$
Only witnesses within this budget can be shared. At an exact tie $p=r$ is forced.

### Why the field and access restrictions matter

For $c=(1,1)$, $a=(0,1)$, $D=1+e$ and two independent coordinates, equality rejects. Its only feasible witness has weights proportional to $(1,e)$. A single real linear measurement suffices. Any one rational linear measurement has a rational kernel direction with nonzero first derivative of the sum at the center. A sufficiently small rational step of one sign gives acceptance. Thus two rational measurements are necessary there. Conversely unrestricted real probes on **only** rational heads could encode all entries in a single scalar using rationally independent coefficients. Finite-word rounding or a promise of bounded weights changes the model again.

The test above also gives the correct mean-only rule. Suppose every real completion of an unread group of $n$ logits subject only to the known sum $nm$ is possible. With positive costs $c_i$, its minimal contribution is
$$
 n\,e^m\left(\prod_i c_i\right)^{1/n}.
$$
The unique usable probability vector on the group is uniform. Equivalently, make every $c_i e^{a_i}$ equal, which also gives attainment. A zero cost in a group with at least one positive cost allows infimum zero by moving positive terms down and compensating at a zero-cost coordinate. The infimum is then unattained. An infimum equal to $D$ still implies rejection in (1). For the opposite sign of the omitted sum, attainment at the boundary can distinguish a forced strict acceptance from a possible tie. Additional restrictions on the logits can make this mean-only lower bound loose. The [mean-screen replay](tc-mean-screen.md) separates such exact extremal statements from the cheaper computed bounds.

## What follows for real head screening

The necessary information for accepting an example in this model requires every variable negative contribution to be determined. If many low-probability classes all have strictly negative coefficients, a low-rank linear summary alone can fail even far from the cutoff. A nonnegative test on a **nonlinear** statistic can restrict the compatible heads much more tightly. The [worked family](tc-template.md) proves this with a single quadratic check and both answer signs. It is specific to the information supplied to the reader. An unrestricted producer could also compute every answer and store the decisions, so the work of the producer remains essential.

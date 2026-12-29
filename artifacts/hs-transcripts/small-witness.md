# Replacing the count assumption by a saving across requests

The [linear response reduction](linear-response.md) asks how many weighted matrices have to be controlled by a single choice of modulations. The entire set of compatible tables can give an unnecessarily high estimate. We can bound the count by the **very mask depth we want to upper-bound**, and solve the resulting inequality. This gives a sufficient condition with no counting conjecture. What we need in exchange is a saving when many linear responses share a matrix and signs.

## Small hard promises

Fix the bank at order $d\ge2$, with optimal deterministic scalar depth $Q>0$ for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) under **any** nonempty initial promise. All computation between probes is free. For each integer $1\le q\le Q$, there is a subfamily $F$ under the same bank with
$$
              Q(F)\ge q,\qquad \ln|F|\le d\ln 2+2(q-1)\ln d.          \tag{1}
$$
For $q=1$ keep one counterexample to each of the $2^d$ masks. For $q>1$ and **each** possible next address pick one answer retaining depth at least $q-1$, apply the construction inside that answer, and take the union. No depth-$q-1$ tree solves this union, by looking at its first address. This is a hard *promise* tailored to the relation and the bank. It need not be the set of all completions of any scalar transcript. It does not imply that the full family has small entropy.

There is a related count for the [product question](../h-geometry/amplification.md): two outputs differing on two actual tables suffice at $q=1$, so replace the $d\ln 2$ by $\ln 2$. The use of (1) below is on masks.

## Sufficient condition at arbitrary bank size

Use a version of the linear response request allowing polynomially many modulations, say $1\le g\le d^4$. Recall precisely what it asks. On $k$ requested positions, for $n\le 2d$ vectors of norm at most one, put
$$
 a_{ip}=f_i\odot A[p,:],\qquad G=\sum w_{ip}a_{ip}a_{ip}^\top,\qquad
 v_l=(I+\tau G)^{-1}D_l s,\quad l=1,\ldots,g ,
$$
with weights of sum at most one, all nonnegative, $0\le\tau\le k$, and $D_l$ given diagonal signs. All vectors are restricted to those $k$ positions. Find **one** common sign vector $s$ there and $v_l$ to Euclidean error $d^{-6}$, with exact $\|v_l\|_\infty\le B$ and $|a_{ip}^\top v_l|\le B\|f_i\|$ everywhere. A known $B$ polylogarithmic in $d$ is allowed, uniformly over the range of requests. Fair signs still show existence for $B=10\ln(2d)$ at large widths.

**Theorem.** Suppose a deterministic strategy on supplied sign Hadamards of dyadic width has probe cost, for some fixed $0<\delta\le1$,
$$
           \widetilde O\left(nd+(nd)^\delta(gk)^{1-\delta}\right).     \tag{2}
$$
Then sharp HS in deterministic probes costs $\widetilde O(md)$ for **every** real bank. The conclusion is about probes only. Writing all $gk$ entries may itself exceed (2). Even a very small fixed $\delta$ suffices. For bounded $gk/(nd)$ the allowed charge is the ordinary near-linear one. For large $gk$ the saving is against the number of response coordinates. A solver that simply spends near-linear work *per modulation* would give no such conclusion.

**Proof.** The case $g=1,\tau=0$ on a prescribed half-indicator already yields the [bounded product implication](list.md) across dyadic widths. Take $m\le d$ since larger banks can read the table. At positive depth use (1) with $q=Q$ itself. On this hard promise run the [local-count version of the linear response construction](linear-response.md#local-count-version), using a smaller $\xi$ below. At every request
$$
 E\le \ln|F|\le d\ln2+2Q\ln d,\qquad
 g=\left\lceil\frac{32(E+k+2)}{\eta^2\xi k}\right\rceil ,
 \qquad gk=\widetilde O(d+Q).
$$
These lengths are at most $d^4$ for all sufficiently large $d$ because $Q\le d^2$. The existence and simultaneous guarantee for the modulations are unchanged. The precise values here are
$\epsilon=10^{-16}/\lceil\ln(128d^2)\rceil^2$,
$R=\lceil10\ln(2d)\rceil$,
$\eta=\epsilon/(1000R)$ and $\xi=(\eta/100)^3$. In particular $\tau=\xi k$ is bounded below by an inverse polylogarithm. All new tables considered during the construction are survivors inside $F$.

**Avoiding a product per modulation.** Long lists cannot be passed directly into the walk. For each response the identity
$$
                v_l^\top G v_l=
                   (\langle v_l,D_l s\rangle-\|v_l\|^2)/\tau            \tag{3}
$$
gives its energy without another probe. Replacing $v_l$ by the reported vector on the right incurs $o(\eta)$ by contraction, $k\le d$, and the error tolerance. The diagonal of $G$ is public. Therefore the weighted pure excess is also known to $o(\eta)$. This uses the kernel equation at the given signs, not a general procedure estimating quadratic forms.

Choose a **single** index whose estimated
$$
        v_l^\top G v_l + (\eta/\tau)\|v_l-D_l s\|^2                      \tag{4}
$$
is minimal. The [uniform estimate](linear-response.md#a-uniform-estimate-even-when-the-signs-depend-on-the-list) puts the true average at most $t+3\eta$ for $t=\operatorname{tr} G$. For large $d$ the selected vector has energy at most $t+4\eta$ and squared distance at most $2\tau/\eta$. The latter bound, even doubled for computational error, serves at least half the $k$ coordinates at square threshold $1/4$. Losing any one costs more than $1/4$ in squared distance. The loss in the diagonal term is at most
$$
       2\sqrt{(2/k)(4\tau/\eta)}\le\eta
$$
because the local construction bounds each diagonal by $2/k$. Weight approximation and restoring the affine terms cost at most another $2\eta$ as there, including errors in reported vectors. Thus the selected direction has mean weighted excess at most $7\eta$. At least half the still unserved coordinates were eligible for the request, so at least a quarter are served. The $R$ selections and their rescaling now cost at most $28R\eta<\epsilon$ in average excess. The heavy list and all actual proposal comparisons still involve only polylogarithmic counts.

We have solved the hard promise by polylogarithmically many requests with $n\le2m$, plus $\widetilde O(md)$ other probes. Thus for constants $C,c$,
$$
 Q\le C\ln^c(2d)\big[md+(md)^\delta(d+Q)^{1-\delta}\big].
$$
If $Q>md$, divide by $Q^{1-\delta}$ to get $Q/(md)\le(3C\ln^c(2d))^{1/\delta}$. This proves the claim. An algorithm need not know the hard subfamily on the real run. Given the bank and promise, exhaustive decision-tree search finds a tree of the established depth.

## It suffices to return one response selected by correlation

There is a weaker reporting requirement in (2). For $\tau>0$ let $P=(I+\tau G)^{-1}$. For the one sign vector $s$ it chooses, the procedure can return just one index $l$ and its approximate response, meeting the loose linear tests only at $l$. Require
$$
  \langle D_l s,P D_l s\rangle
      \ge \frac1g\sum_{j=1}^g \langle D_j s,P D_j s\rangle
                   - \eta\tau .                                       \tag{5}
$$
Here the $\eta$ above is public. Even $g=1$ remains allowed with no comparison when $\tau=0$. There is no requirement to maximize the correlation, to supply other responses or to return any trace. On a known table one can first take signs passing all the loose tests, then a maximizing index.

Indeed
$$
 v_j^\top G v_j+\|v_j-D_j s\|^2/\tau
   =(k-\langle D_j s,P D_j s\rangle)/\tau
   =s^\top D_j G P D_j s .
$$
The matrix $GP$ is positive semidefinite with trace at most $t$ and operator norm at most $1/\tau$. Choose the modulations with the same moment argument now applied to this one matrix. The average in the last display is at most $t+\eta$ for all signs and possible matrices simultaneously. By (5) the chosen response has energy at most $t+2\eta$ and distance squared at most $2\tau$, sufficient for all the preceding estimates. This is a version where long output lists do not explain the open cost.

# A pointwise limit on the full rows a direction pilot can save

A per-panel safety rule faces a test on **the actual panel we want to save work on**. Keep all information the rule receives intact, change a single uninspected candidate, reselect the winners and recompute both centered updates. If each of the 64 candidates can individually make this go wrong, even a perfect selection on this panel gives no advantage in expected full rows over an indiscriminate 5% release coin. The earlier [62-row theorem](../papers/selection.md#2-three-sharp-probe-limits) names a uniform cap for guaranteed coverage of every perfect set. Here we count work including abstentions, with no such promise. [Plan](../plans/omission.md)

## Which information can certify the update?

Fix a population of $n$ and selection size $0<k<n$. Gradients are $g_i=(h_i,u_i)$ and the full query is $q=(p,v)$ in a common orthogonal split. Require $h_i$ and $p$ nonzero. The observations before sampling are all $h_i$ and the full query. Order by decreasing cosine, breaking ties by increasing ID. Let $S$ be the visible top $k$ using $h_i,p$ and $F$ the full top $k$. Put
$$
              d_A=\sum_i(\mathbf1_{i\in A}-k/n)g_i .
$$
The target is that both updates $d_S,d_F$ are nonzero and their cosine is at least $\rho$, with $0<\rho<1$. Neither $F$ nor its score table is given. A probe reveals one full gradient. The order and number of probes may depend on previous replies and private coins. An approval authorizes the proxy. An abstention completes all $n$ scores, reusing the probes. Every fixed failing panel must have approval probability at most $\alpha\in[0,1]$. We measure saved **full candidate rows** after fallback. Acquiring the query and all visible components, the decision, obtaining actual updates and storing replies cost extra.

Let $\mathcal U$ be the permitted completions of the public observations. A restriction on unobserved norms or a model promise must be part of this class. Define $J$ at a given passing panel by putting $j$ in $J$ if **some failing completion in the class differs only in row $j$**. One can also use any certified subset of $J$. No perturbation of the other candidates or the query is allowed.

**Theorem.** Let $A$ be approval and $N$ the number of rows paid for before deciding. Even with adaptive stopping,
$$
 \mathbb E[(n-N)\mathbf1_A]\le
         \alpha|J|+\Pr(A)(n-|J|).
 \tag{1}
$$
If no more than $b<|J|$ rows can be probed before approval, then
$$
                    \Pr(A)\le\frac{\alpha |J|}{|J|-b}.              \tag{2}
$$
These apply to any target computed from the panel. If $J$ is full, both are pointwise sharp with the probability bound capped at one. In particular at $n=64,\alpha=1/20$, such a panel requires **at least 60.8 full candidates on average** including completions. A 32-probe pilot can approve at most 10% of the time. A zero-error certificate must read every row. This is a limit on all strategies valid for $\mathcal U$, even on a panel with strong alignment.

**Proof.** Choose one fixed failure for each $j\in J$ independently of the coins. Use the same random seed on the original and altered inputs. Any path approving without inspecting $j$ is identical on the two, hence has aggregate probability at most $\alpha$. Sum over $j$. Every approving path omits at least $|J|-b$ of them under the cap. This proves both claims.

If every row qualifies, a blind coin of mass $\alpha$ followed on refusal by full scoring attains (1). For pointwise sharpness under the cap fix a particular passing reference panel as part of a rule, compare the public information and inspect $b$ uniformly chosen distinct rows. On an exact match to that reference, approve with independent probability $\min(1,n\alpha/(n-b))$. Every failure differs in at least one row or the public observations, giving approval probability at most $\alpha$. This establishes sharpness for **one** reference, with no guarantee of useful coverage elsewhere. Installing an entire reference is hardly a practical way to save its gradients. The cost here is only the number of oracle replies.

**Exact finite description on a fixed panel.** Write $\mathcal D$ for the family of sets of changed IDs occurring among failures with the same public data. Maximize $\sum_O |O|x_O$ over nonnegative masses on possible omitted sets with total at most one and
$$
                 \sum_{O\supseteq D}x_O\le\alpha\qquad(D\in\mathcal D).
$$
For every failing completion, matching all queried replies proves the constraint by coupling. Conversely preselect $O$ with this mass, approve only on an exact match outside it, and finish in full on all other paths. This realizes the program at the fixed reference. Thus even an arbitrarily chosen family of sets of possible changes has an exact pointwise answer. It may take an exponential description and an expensive completion test. This proof places no uniform perfect-coverage requirement on the reference-specific procedure.

## A simple sufficient test without candidate lengths

In this section allow arbitrary finite hidden components on all candidates, with no norm caps. Put $b_q=\|v\|>0$. Omit the common full query normalization when ranking. Let $t_j$ be the $k$th largest key $\langle q,g_i\rangle/\|g_i\|$ among the other $n-1$ candidates. Then
$$
   j\notin S,\ t_j<b_q\quad\text{or}\quad
   j\in S,\ t_j>-b_q\qquad\Longrightarrow\qquad j\in J .           \tag{3}
$$
For an outsider set $u_j=Mv/b_q$. The key tends to $b_q$, so this candidate enters the **new** full selection at all large finite $M$. Its coefficient is negative in $d_S$ and positive in $d_F$. Both updates diverge in norm and their cosine tends to $-1$. For an insider use $-Mv/b_q$, which forces it out and reverses the signs. Other candidate vectors and scores are unchanged. The rest of either sum stays bounded. This is why center subtraction matters. Raw updates have a zero coefficient where this proof needs a negative one.

Write $t_{(k)}\ge t_{(k+1)}$ for the two keys at the original full cut. The single check
$$
                -b_q<t_{(k+1)}\le t_{(k)}<b_q                      \tag{4}
$$
makes $J$ full since each $t_j$ is one of those keys. Equality at an end needs separate analysis. The test uses full scores **to prove a converse at a panel**, never as free access by the pilot. A bad completion in this argument is an alternative gradient array. Neither a change to the checkpoint nor its realizability by one architecture is assumed. Bounds on hidden lengths or access to model weights, aggregate derivatives or extra dots can all remove the ambiguity.

A simple case with a strict cut uses $n=2,k=1$, $p=(1,0)$, $v=1$, $h_1=(1,2)$, $h_2=(1,3)$ and zero hidden components. The proxy and full sets agree and their centered updates are nonzero. Changing either hidden scalar alone can reverse both selection and direction. Now take $v=1/4$, $h_1=(1,0)$ and $h_2=(-1,0)$ with the same original hidden components. After observing the first candidate its key is 1. Every hidden component on the uninspected second gives key below $1/4$. Thus the visible nonzero contrast and one probe certify agreement. The example is outside (4) and shows that the two-row impossibility is conditional.

## A finite test at a fixed hidden length

Here supply the actual residual lengths in the observations. To decide whether a given row $j$ admits a failure, hold the other $n-1$ rows fixed. Set $r=\|u_j\|$. Try each possible membership $e\in\{0,1\}$ in $F$. The other winners are now fixed by their order. The membership requires a half-space in the new hidden vector $u$ since its full denominator is fixed. Use $\langle p,h_j\rangle+\langle v,u\rangle$ compared with $t_j\sqrt{\|h_j\|^2+r^2}$ and the priority of the $k$th other ID. Intersect the appropriate strict or closed side with the sphere of radius $r$.

For this choice write the two centered sums, keeping the visible part of $j$ in the constants, as $x+c u,y+d u$. Here $u$ is embedded in the hidden space, $x,y$ are computed with its hidden part zero, $c=\mathbf1_{j\in S}-k/n$ and $d=e-k/n$. Project $u$ onto the span of $v$ and the hidden parts $x_h,y_h$. Call that projection $w$. At fixed $r$ the squared lengths and inner product are affine in $w$,
$$
 \begin{split}
 X&=\|x\|^2+c^2r^2+2c\langle x_h,w\rangle,\\
 Y&=\|y\|^2+d^2r^2+2d\langle y_h,w\rangle,\\
 Z&=\langle x,y\rangle+cdr^2+\langle dx_h+cy_h,w\rangle .
 \end{split}
$$
Try $w$ in the specified half-space with $\|w\|\le r$ if a perpendicular dimension is available, and $\|w\|=r$ otherwise. A failure exists precisely when $XY=0$, $Z<0$ or $Z^2<\rho^2XY$ somewhere in this set. Indeed an extra perpendicular component restores the prescribed length without affecting any linear term. For algebraic inputs this is a polynomial feasibility problem of bounded dimension. For a length interval let $r$ vary and include the positive denominator with its defining equation. Zero length is included. No floating optimizer verdict is needed for the equivalence. Testing just the two axial directions is sufficient for a lower count of obstruction rows. Failing to find such an axial example does not certify safety.

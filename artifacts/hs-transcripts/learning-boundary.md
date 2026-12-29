# When a robust certificate costs as much as identifying the table

There is a distinction between finding a mask on **one fixed bank** and acquiring a certificate useful in many directions. Several natural relaxations in this investigation turn out to be as demanding as exact identification, up to polylogarithms in deterministic scalar probes. The reduction works even on **one flat input**, or on tiny changes to it. It requires neither products nor access to the selectors' paths on other inputs.

Use arbitrary raw sign Hadamards of dyadic order $d$. Count every scalar read including setup. Allow unrestricted computation. Call depth $\widetilde O(d)$ cheap, uniformly over all sufficiently large widths. Let $R$ be the possible physical rows after a transcript, up to sign. Use the flat unit input and $D_X$ from the [research question](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md). Fix any $0<\epsilon<1/2$, $0<\gamma<1/2$ and $0<\delta<1$. Put $\lambda=\sqrt{2\ln(4d)}$.

**The following tasks are equivalent in the sense that any one is cheap if and only if exact identification is cheap.** Each task asks to reach a transcript, with no need to compute its witnesses. No task requires a common policy with the others.

1. **Mean or hereditary peak.** Either of the following bounds, separately, suffices.
$$
 \mathbb E_{s\text{ fair}}\ \max_{r\in R}|r^\top s|/\sqrt d\le d^{1/2-\epsilon},
 \qquad
 \max_{S\subseteq[d]}\min_{s\in\{\pm1\}^S}
           \max_{r\in R}|r_S^\top s|/\sqrt d\le d^{1/2-\epsilon}.
$$

2. **Many close inputs on one transcript.** Let $q$ be the least even integer at least $d^{1/2-\gamma}$. For a uniform $v\in\{0,1\}^d$, take $X_v$ to be the single input $\mathbf1+v/q$. Require
$$
                   \Pr_v[D_{X_v}\le\lambda]\ge\exp(-d^{1-\delta}).
$$
   The transcript must be acquired **before** the variation is known. Each passing input may use its own mask. The relative coordinate change is at most $d^{-1/2+\gamma}$. The statement also holds with $v=0$ tested separately in addition.
3. **Approximate rows in aggregate.** A list $T$ of at most $\exp(d^{1-\delta})$ sign rows is common to the transcript. On each compatible table $B$, allow arbitrary matches, signs and repetitions. Require
$$
             \sum_{p=1}^d\min_{z\in\pm T}\operatorname{Ham}(B[p,:],z)
                               \le d^{2-\epsilon}.
$$
4. **Partial Gaussian widths.** On each nonempty requested $S\subseteq[d]$, reach a transcript admitting a matrix $G$ on $S$ with
$$
  0\preceq G\preceq I,\qquad \operatorname{tr}G\ge\rho|S|,\qquad
  \mathbb E_{g}\max_{r\in R}|g^\top G^{1/2}r_S|/\sqrt d\le d^{1/2-\epsilon}
                                                                    \tag{1}
$$
   for standard Gaussian $g$ and some $0<\rho\le1$ with $1/\rho$ at most polylogarithmic. This parameter and the depth bound are uniform over requests and transcripts at a given width. Unlike task 2, **each request can have its own observations**. Only the fixed flat normalization is used. It suffices to have a tree per request starting from scratch.

If the table is identified, use it as its own list and take $G=I$. Standard sign or Gaussian tails on at most $2d$ unit tests give the mean and width bounds. For each variation and each restriction separately the independent-sign union bound gives a mask at $\lambda$. No search costs are charged.

## Independent choices behind one row

For any large dyadic $t$ let $J$ be the least power of two with $d=Jt$ satisfying
$$
             d^{\min(\epsilon,\gamma,\delta)}\ge t^{12}.
$$
Thus $\ln d=O_{\epsilon,\gamma,\delta}(\ln t)$. Use the [direct sum](../h-geometry/amplification.md#the-direct-sum)
$$
              M[(a,y),(b,j)]=W_J[a,b]A_b[y,j]
$$
with independent order-$t$ sign Hadamards $A_b$. Every probe concerns one block. At a leaf the survivors in this promise form a Cartesian product, even if the tree handles all supplied Hadamards. A necessary inequality for the full leaf holds also on this product.

If a depth-$Q$ tree leaves at least $J/2$ blocks individually identified, exact identification of one unknown $A_b$ has optimal deterministic depth at most $2Q/J$. Indeed in each block choose replies lowering its optimal remaining identification depth by at most one per probe of that block. This choice is always possible by the definition of depth. We can replace identification in both places by any specified monotone goal for the compatible family on one block. The reasoning uses optimal trees, without a claim about efficient extraction.

Call a block variable if two survivors differ. For each such block fix one differing cell $(y_b,j_b)$ and two witnesses. Denote the count by $V$. For any vector $x$, the range of the possible inner sums at $y$ from block $b$ is a width $w_{by}(x)$. Here the inner sum uses the coordinates of $x$ in that block. In outer row zero the widths **add**, so
$$
                 \sum_b w_{by}(x)\le2\max_{r\in R}|r^\top x|.           \tag{2}
$$

**Mean.** For independent fair signs the expected width at $y_b$ is at least two. Condition on all but $j_b$ and average the absolute difference of the two witnesses over that sign. By (2) summed over $y$, $V\le t d^{1-\epsilon}=o(J)$. It even suffices that a fraction $\exp(-d^{1-\delta})$ of the masks pass on the flat input at the sharp threshold. The [bounded-differences estimate](converse.md) then gives mean at most $\lambda+\sqrt{2d^{1-\delta}}$, enough after decreasing $\epsilon$ and enlarging $d$ accordingly.

**Hereditary.** Restrict to exactly one column $j_b$ in each variable block. Every signing there gives width at least two at $y_b$, so the same bound on $V$ holds. Choosing the subset after the observations is crucial here.

**Close inputs.** For block $b$ let $I_b$ be the nonempty set of differences of its two witness rows at $y_b$. On the event that $\sum_{j\in I_b}v_{bj}$ is odd, the width at $y_b$ for $x=(\mathbf1+v/q)\odot s$ is at least $2/q$ for **every** signing. Indeed the witness difference times $q/2$ is a signed sum of $q+v_{bj}$ on $I_b$, an odd integer. These events are independent with probability $1/2$. A passing variation can have at most
$$
                   t q\lambda(1+1/q)\sqrt d=o(J)
$$
such events by (2). If $V\ge J/2$, the probability is at most $\exp(-\Omega(J))$ by the fair-bit lower tail. This contradicts task 2 since $d^{1-\delta}=o(J)$.

There is room for **further probes after seeing the variation**. Allow up to $d^{1-\delta}$ such probes per passing input on any one actual table at this leaf. Even existential choices of their locations with truthful replies from that tuple suffice for the argument, provided a common mask works on all survivors of those extra observations. Indeed in the direct sum choose an actual tuple in the leaf. Touching one block can remove at most one of the counted odd events. If at least the stated fraction of variations can finish within this budget on this tuple, the same contradiction follows with another $o(J)$ term. The guarantee in this version must apply on every actual table, or at least on some tuple of the direct sum at each reachable leaf.

**Aggregate approximation.** Independently draw one of the two witnesses in every variable block by a fair bit. At physical row $(a,y)$, on the $k_y$ cells $(b,j_b)$ with $y_b=y$, the row contains $k_y$ independent fair bits, even after the public signs. A fixed candidate row has probability at most $e^{-k_y/8}$ of at most $k_y/4$ mismatches there. Therefore whenever $k_y\ge16\ln(4|T|)$ the expected minimum distance to the signed list is at least $k_y/8$. The individual physical rows need not be independent. Summing expectations, task 3 implies
$$
             J\left(V-16t\ln(4|T|)\right)/8\le d^{2-\epsilon}.
$$
Thus $V=o(J)$ as $t^2d^{-\min(\delta,\epsilon)}\to0$. This argument uses only a list at the leaf. It can be much larger than the [circuit constructions](directions.md) can handle.

We have obtained the reduction to one-block identification for each of the first three tasks. The promised families only witness the necessary effort. The implication is between tasks on arbitrary supplied tables across widths.

### Even a different error space for each table

Suppose the flat-input setup in [the learned error bound](learned-errors.md) is cheap in probes. At each leaf take the common sign dictionary $T$ and allow each compatible table to have its **own** subspace $U$ of dimension at most $k$. For every row $r$ let $r-z=v+e$, with $z\in\pm T$, $v\in U$ and $\|e\|_1\le b\sqrt d$. For the projection $\Pi$ onto $U$,
$$
 2\operatorname{Ham}(r,z)=\langle r,v+e\rangle
     \le(2+b)\sqrt d\,\|\Pi r\|_2+b\sqrt d .
$$
Orthogonality gives $\sum_r\|\Pi r\|_2^2\le dk$. Thus the aggregate radius is at most $((2+b)\sqrt k+b)d^{3/2}/2$, which meets task 3 at any fixed $\epsilon<1/2$ for polylogarithmic $b,k$. This needs no circuit, knowledge of the labels, access to the unknown subspaces or verification products. Even allowing $\widetilde O(\sqrt d)$ completely arbitrary extra rows does not change this conclusion. Thus a universal setup theorem of this kind would already give cheap identification. The bound on *actual failed checks* can still be better than what this hypothesis guarantees.

## Partial directions give exact information

For task 4 fix any nonempty $S_0\subseteq[t]$ of size $n$. Use the union of its $J$ copies in the direct sum. On just these $Jn$ positions apply the [variance amplification](partial.md#getting-variance-at-every-position) with $\beta=1/16$, asking (1) successively on smaller sets. In that proof replace the coordinate universe by these positions and keep the tests scaled by $1/\sqrt d$. The partitions may mix different copies. Each new width bound continues to hold as observations shrink the family.

Only polylogarithmically many requests are needed. The proof uses the supplied width linearly, giving a positive contraction $F$ with every diagonal at least $31/32$ and width $w\le d^{1/2-\epsilon}\mathrm{polylog}(2d)$. Denote the $n$ by $n$ principal submatrix on block $b$ by $F_b$.

Take $x=F^{1/2}g$ extended by zeros. In (2) the within-block covariance is $F_b$ regardless of correlations across blocks. Write $\mathcal D_{by}$ for all differences of two possible rows at $y$ in block $b$, restricted to $S_0$. Comparing the expected absolute difference for each pair with its expected range gives
$$
    \sqrt{2/\pi}\sum_b \max_{z\in\mathcal D_{by}}\|F_b^{1/2}z\|_2
                    \le 2w\sqrt d .
$$
Sum over $y$. In all but $o(J)$ blocks every such difference has transformed norm at most $t^{-4}$, since $t^5w\sqrt d/J=o(1)$.

For each such block the span of the differences over all rows has dimension **less than $n/2$**. Suppose instead $k\ge n/2$ independent differences form the rows of $Z$. At most $n/16$ eigenvalues of $F_b$ are below $1/2$ by the diagonal bound and contraction. Project onto that low eigenspace by $P$. Then $ZP$ has rank at most $n/16$, while
$$
            \|Z(I-P)\|_F\le\sqrt{2k}\,t^{-4},\qquad
            \|Z\|_F\le2\sqrt{kn}.
$$
At most $k/8$ singular values of $Z$ can exceed $\sqrt{2k}\,t^{-4}$, by restriction to the kernel of $ZP$. Thus their full product is at most $(2t)^{k/8}(\sqrt{2t}\,t^{-4})^{7k/8}<1$. This contradicts $\det(ZZ^\top)$ being a positive integer.

The orthogonal complement of this span is an exact subspace of action fixed by the surviving inner tables on $S_0$. Thus the one-block depth argument gives a cheap tree fixing action on more than half the requested dimensions. Repeat on remaining pivot coordinates as in [the variation argument](many-masks.md#from-many-blocks-to-one). Start with the whole coordinate set. At a step the newly fixed subspace is supported on the current positions. Delete its pivot coordinates. The direct sum of the previously known space, the new space and the remaining coordinate space is again the entire domain. After at most $1+\log_2 t$ steps all action is fixed. This proves the last equivalence.

## What the equivalence leaves open

For a single variable block at $t=2$, take $W_2$ and $W_2\operatorname{diag}(-1,1)$. Flipping the first column changes the first row by $(2,0)$ up to sign. A fair mask has width two there. With a variation bit on that coordinate the difference scaled by $q/2$ is odd. The calculation at larger $t$ survives cancellations between many changes because only the parity on the difference set matters.

None of the reductions charges a selector for one known input with preparing answers for other inputs. In the same direct sum with a flat input and $J\ge t$, read one row per block, taking the low $\log_2 t$ bits of the block index as its row label. Copy that row into the signs up to an overall block sign. This produces one spike of magnitude $t$ in the chosen inner row, zero elsewhere. Within each label choose a Walsh mask of peak at most $\sqrt{2J/t}$ on the remaining bits, by tensoring $(1,1,1,-1)$ and possibly $(1,1)$. Thus $d$ probes suffice on this promise for normalized peak at most $\sqrt2$, leaving the other rows free to be permuted independently in every block. The same mask even handles **every** variation at $q\ge\sqrt d$ on this promise. Adding the perturbation raises the normalized bound by at most $\sqrt d/q\le1$ since the input norm cannot decrease, and $\sqrt2+1\le\lambda$ for $d\ge8$. Thus the direct argument for task 2 breaks at $\gamma=0$. This example does not guarantee correctness on unrestricted completions of these reads.

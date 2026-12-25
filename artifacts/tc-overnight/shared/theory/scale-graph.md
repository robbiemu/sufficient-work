# When both errors vanish, how fast can finite words approach them?

A fixed bit count leaves open how large the public real decoder entries can be. This note gives a classification at zero error, including a **sharp two-product tradeoff for the leading errors** as the word cap $A$ grows. The source is an arbitrary finite law of scalar products with one shared factor. Neither independence of observations nor a sign assumption is needed.

The main distinction is between prescribed assignments and freely chosen encoders. A prescribed assignment can force arbitrarily many successive scales. If separate encoders can choose their local assignments freely, **two scales always suffice** when arbitrarily small errors are possible. This gives a trichotomy. The sum of errors is either bounded away from zero, eventually exactly zero, or of order $A^{-4}$. The last case is real even when a joint encoder sees everything and all fields have positive bit counts.

## Model and the graph test

In one finite source state $\omega$ of probability $p_\omega>0$, the inputs are $x,y_1,\ldots,y_m$ and the targets are $z_t=xy_t$. Observations can repeat across states. There are fixed nonempty finite index fields, one for the weight and one per task. Their fixed-length rate is the sum of the rounded-up binary logarithms of their sizes. A kernel $\pi$ specifies a distribution over tuples $(i,j_1,\ldots,j_m)$ at each state. The decoder has one real word $u_i$ per weight index and $v_{tj}$ per private index. It returns $u_i v_{t j_t}$, with the **same** $i$ for all products. Use any real words of magnitude at most $A$, fixed before the draw. There is no sample-dependent side information, decoding coin, clipping or further transformation. $D_t$ denotes the expected squared error. $A$ limits the public words, without charging their precision as bits.

For a particular $\pi$, form a graph on the two kinds of indices. For every state and index tuple with positive probability, attach the target $z_t$ to edge $(i,(t,j_t))$. A pair with two different labels fails. Keep the total probability $w_{itj}$ of each pair. Take only the edges with **nonzero labels**, calling their incident vertices active. Each connected component $C$ of this subgraph must pass the factor test
$$
 a_i b_{tj}=z_t\qquad\text{on its edges}.
$$
Set a root weight to 1, propagate nonzero factors along a spanning tree, and check every other edge. This handles signs and all cycles. Every other factorization differs by multiplying the weights by one nonzero scalar and dividing the private words by it in that component. Vertices outside these components can use zero. Call them inactive, even if they have edges labeled zero.

For each zero edge with both endpoints active draw an arrow from the weight's nonzero component $C$ to the private vertex's nonzero component $E$. Keep loops. This small directed graph records **which scales must be smaller**. Its height $L$ if acyclic is the maximum number of arrows in a directed path, zero when there are no arrows.

### Fixed assignments

For a fixed kernel the following statements are exact.

1. The sum $\sum_t D_t$ has infimum zero over unbounded finite books iff the factor and label tests pass and the directed graph is acyclic.
2. Zero is attained iff those tests pass and there are no arrows.
3. If the first test passes with $L\ge1$, the optimum sum under cap $A$ is $\Theta(A^{-4/L})$ as $A\to\infty$.

**Proof.** Along any sequence with vanishing sum, each observed product converges to its label. In a nonzero component, divide weights by the current root weight and multiply private words by it. Traversal of the spanning tree shows convergence of the normalized words to the factors computed above, all nonzero. Thus the consistency tests are necessary. Denote the magnitude of the current root weight by $s_C$. A zero product on an arrow $C\to E$ forces $s_C/s_E\to0$. A cycle is impossible. Finite exact words cannot realize even one arrow.

Conversely write
$$
 \alpha_C=\max_{i\in C}|a_i|,\qquad \beta_C=\max_{(t,j)\in C}|b_{tj}|.
$$
For $L>0$ let $d_C$ be the longest path length ending at $C$. Use weights $s_C a_i$ and private words $b_{tj}/s_C$, with
$$
 s_C=\gamma_C A^{-1+2d_C/L},\qquad
 \gamma_C=\begin{cases}
 \beta_C&d_C=0,\\
 1/\alpha_C&d_C=L,\\
 1&\text{otherwise}.
 \end{cases}
$$
For sufficiently large $A$ these fit. Every nonzero target is exact, and each active zero edge contributes a product of magnitude $O(A^{-2/L})$. With no arrows use the fixed tree factors and zero for inactive vertices.

For a matching bound take any longest path. On a vanishing-loss sequence, the product of the $L$ magnitudes predicted on its zero edges is a factor tending to a positive constant times the first-to-last scale ratio. This ratio is $\Omega(A^{-2})$ by the cap on a private word of the first component and on a weight of the last. Some edge has squared error $\Omega(A^{-4/L})$. All these edges have fixed positive masses. Applying this argument to cap minimizers proves the bound. Compactness at each cap gives existence.

## Why free local assignments need at most two scales

Consider either of two encoder classes.

* Each sender sees only its own input. All deterministic functions of that input are allowed. Independent private coins or common randomness independent of the state can also be allowed.
* A joint encoder sees the inputs and may choose any index tuple, deterministically or stochastically.

Do not restrict index choices based on the final numeric words. For the minimum **sum**, randomization cannot improve the optimum at any fixed books. In the local case first draw all random decisions for all possible local observations. This is a mixture of deterministic maps. In the joint case simply choose a minimizing tuple at each input. In either class there are finitely many deterministic maps, so vanishing infimum requires a passing map in the first test.

**Two-scale lemma.** If a deterministic map in either class passes the first test, one in the same class passes it with $L\le1$.

**Proof for separate senders.** Suppose there are arrows. Call a component with no outgoing arrow a sink. Each component has a weight vertex. If a task has no inactive private word, **every sink contains a private vertex of that task**. To see this, take an occurrence of a weight from that sink in any nonzero target. Its product for the chosen task must be nonzero too, since a zero with an active private vertex would give an outgoing arrow. This argument applies to all tasks on the same draw.

Leave every nonzero local observation's assignment initially unchanged. For task $t$ reassign $y_t=0$ to an inactive private word if available. Otherwise send it to a word of that task in a sink, using the preceding fact. No nonzero label changes. At a state with $x\ne0$ and $z_t=0$, one has $y_t=0$, so any remaining active zero edge goes from a nonsink to a sink. Indeed, when there was no inactive private word, that weight if active already had an outgoing arrow. Here and below sinks refer to the **original** graph.

If $x=0$ can use an inactive weight, send it there. Otherwise consider the number of nonsink components. With at most one, the original graph already had height at most one and no modification was necessary. With two or more, pick a weight word from each of two distinct nonsinks. Rescale the tree factors separately in those two components to make both selected words equal to 1, preserving all nonzero products. Reassign all nonzero $x$ using the second word to use the first instead. The old second weight word is now free for **all** occurrences of $x=0$ and can decode to zero. Merging the two nonsinks cannot merge either with a sink. The rescaled factors still satisfy every nonzero equation. Any remaining zero edge with active endpoints goes from a nonsink into a sink. Thus the new map has height at most one.

**Joint version.** Keep every nonzero product's assignment. Change private indices on all zero targets, using an inactive vertex if available and otherwise a vertex in a sink as above. An active weight needing the latter change was necessarily a nonsink. These changes are available separately on each observed input tuple. This gives height at most one directly.

It follows that for either free class the optimal sum has just the three behaviors stated at the beginning. If no map passes the consistency and acyclicity tests, the infimum is positive. If a map has no arrows and passes the tests, finite words suffice. Otherwise a height-one map is available. A lower bound follows from the fixed-map calculation and finiteness of the deterministic choices. The [all-alphabet family](attainment.md) realizes this last case.

## Exact leading errors, including support changes

Here the set $\Pi$ of allowed kernels may be **any compact set independent of the books and of $A$**. It includes the preceding finite, local stochastic and joint stochastic examples. A closed polytope of prescribed marginal constraints on a joint encoder also works. The two-scale lemma need not extend to those constraints.

For a kernel passing the tests at height at most one set
$$
 c_t(\pi)=
 \sum_{\substack{\text{active zero edges}\\i\to (t,j)}}
 w_{itj}
 \left(|a_i|\beta_{C(i)}\ \alpha_{C(t,j)}|b_{tj}|\right)^2 .
 \tag{1}
$$
These constants are invariant under the choice of tree factors. For any nonnegative finite vector $d$, there exist admissible codes with
$\limsup_{A\to\infty} A^4 D_t\le d_t$ for each $t$ **iff** there exists one such kernel in $\Pi$ with $c_t(\pi)\le d_t$ for every task. Moreover the construction for that one kernel satisfies $A^4 D_t=c_t(\pi)$ exactly for all sufficiently large $A$.

**Proof.** For height zero take exact words. For height one the source and destination scales in the fixed-assignment construction are $\beta_C/A$ and $A/\alpha_E$ on every arrow. This yields exactly (1). An isolated component in the arrow graph never contributes.

Conversely take any sequence of growing caps with bounded scaled losses and pass to a subsequence with limiting kernel $\pi$. On every positive-probability pair in that limit the product differs from its label by $O(A^{-2})$, since every supporting event of positive limiting mass is eventually bounded away from zero in probability. Thus all the nonzero component factorizations hold. The longest-path argument for the **limiting** edges rules out height two and above. For each active weight $i$, all its products with private words in the same nonzero component, even on unobserved pairs, converge to the corresponding $a_i b_{tj}$ by the tree normalization. Bounding each such private word by $A$ gives
$$
 \liminf A|u_i|\ge |a_i|\beta_{C(i)} .
$$
Likewise $\liminf A|v_{tj}|\ge \alpha_{C(t,j)} |b_{tj}|$. Each active zero edge therefore costs at least its term in (1) in the lower limit. Events whose masses disappear cannot lower the loss. This also proves the lower bound along a subsequence, without uniform lower bounds on positive kernel entries.

**Budget law.** For two tasks put $F_A(b)=\min\{A^4D_1:D_2\le b/A^4\}$ for $b\ge0$, using infinity if infeasible. Then in the extended reals
$$
 \lim_{A\to\infty}F_A(b)
 =
 \min\{c_1(\pi):\pi\in\Pi\text{ passes at height at most one},\ c_2(\pi)\le b\}.
 \tag{2}
$$
Indeed every finite candidate yields its upper bound for all sufficiently large caps, even at budget equality. If the lower limit is finite, take a sequence attaining that lower limit and the corresponding cap minimizers. Compactness and the preceding necessity proof provide an actual kernel attaining the right side. This proves existence where finite, including at $b=0$. An infinite right side only excludes **bounded scaled first error**. The original second budget may still be feasible.

Equation (2) is a sharp converse for shrinking budgets. The [exact-face calculation](exact-faces.md) solves fixed positive budgets and the singular budget zero for a family. They ask different questions.

## Checks and costs

For a fixed kernel and explicit event list the data precheck uses one dictionary entry per observed pair. Propagate the factors, topologically sort the components and find longest paths by one pass over their arrows in this order. This takes linear arithmetic and storage in vertices plus listed task events with direct addressing or expected constant-time dictionaries. Rational arithmetic can need growing numerators and denominators. Checking a proposed scaling evaluates one product per event. It costs one multiply per requested output after transmission. These are no claims of faster inference.

Determining the optimum over assignments is separate work. For the local deterministic case one may enumerate $p^{n_0}\prod_t q_t^{n_t}$ maps for field sizes $p,q_t$ and numbers $n_i$ of distinct observations at each sender. For deterministic joint encoding there are $(p\prod q_t)^n$ assignments for $n$ distinct observed tuples. There is no efficiency claim for this search. For compact semialgebraic kernel sets over algebraic data one can enumerate positive supports, then use (1) and polynomial sign tests with real quantifier elimination. The exact tests on a stated law do not justify replacing the law by a sparse sample.

### A sharp one-bit calculation

On the one-bit instance from [the finite family](attainment.md#one-bit-in-each-field), enumerate all $2^{3+2+3}=256$ local tables and $8^4=4096$ joint tables. The [exact script](scale_graph.py) gives the following histogram after rejecting assignments whose two errors cannot vanish simultaneously. All passing assignments have height one.

| Leading pair $(c_1,c_2)$ | Local count | Joint count |
|---|---:|---:|
| $(256,128)$ | 8 | 8 |
| $(256,320)$ | 0 | 16 |
| $(256,512)$ | 8 | 8 |

The minimum pair $(256,128)$ is attained simultaneously. For $A\ge4$ take $u(0)=u(1)=4/A$, $u(4)=A$, $v(2)=8/A$, $v(4)=A$, $w(0)=w(1)=4/A$, $w(2)=8/A$. A zero first target gets product $32/A^2$. The two zero second targets each get $16/A^2$. Divide their squared errors by four.

Even arbitrary joint randomization cannot lower either leading coordinate while keeping both finite. A passing limiting kernel is a mixture of deterministic joint tables obtained by drawing an index tuple independently for each distinct input. Each table with positive mixture mass uses only events of that kernel. Apply the kernel's simultaneous construction above to the table. Its scaled losses are finite and constant for all sufficiently large caps. The lower bounds for the table therefore apply to those constants. Averaging proves the assertion. In (2) the sharp first coefficient is 256 at $b\ge128$ and infinity below 128. This does **not** say that an unscaled first loss of 256 is forced, or that a budget below $128/A^4$ is infeasible. For instance the second loss can be made identically zero at a positive fixed first loss.

### A boundary for the two-scale lemma

Use a single task and fix the **joint** encoder. Put $L+1$ label-one edges on $(i,i)$ for $0\le i\le L$ and $L$ label-zero edges on $(i,i+1)$ for $0\le i<L$. Use equal masses. The draws can be $(x,y)=(i+1,1/(i+1))$ and $(0,i+2)$ respectively, with the stated messages required. The resulting path has height $L$. At $A=t^L$ the construction gives squared loss $L/((2L+1)t^4)$, of sharp order $A^{-4/L}$. Allowing the joint encoder to change the assignments permits one common private word 1 and just two weight words 0 and 1. The same targets then admit exact output. This difference comes from the encoder contract.

Run `python3.11 -B scale_graph.py` and compare the [transcript](scale_graph.txt). The example costs and graph cases are checks. The limiting and optimization statements are the proofs above. No model runs are needed.

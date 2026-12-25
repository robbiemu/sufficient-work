# Different target accuracies for products sharing a word

The [scale graph](scale-graph.md) gives a power of the amplitude cap $A$ for the sum of losses. With the same finite scalar model, we can let each product have its **own** accuracy exponent. For fixed assignments the exponent test needs one longest-path computation on a directed acyclic graph. At the limiting exponents, the remaining problem for the leading coefficients is convex in the logarithms of positive component scales. One consequence is an exact limit for the *ordinary* first loss at second budget $b/A^4$, even if it never tends to zero. This is a cap asymptotic. For exact finite-cap answers in a particular example see the [one-bit calculation](bounded-bits.md).

## Assumptions and data

Use a finite law of positive-mass states, real scalar targets $z_t=xy_t$ for finitely many tasks, fixed finite message alphabets and the decoder $u_i v_{tj}$, with the same transmitted weight index $i$ for every task and no additional observations at the decoder. All words have magnitude at most $A$. They are designed before the draw and may change with the cap. The state-dependent joint index kernel belongs to a nonempty compact set $\Pi$ independent of $A$ and of the words. This includes finite deterministic assignments and book-independent stochastic constraints. It does not include every rule that requires nearest words. $D_t$ denotes expected squared product error. Arbitrary signs and repeated inputs are allowed.

Fix $r_t\ge0$ for each task. Ask which finite nonnegative vectors $d$ admit codes with
$$
 \limsup_{A\to\infty} A^{r_t}D_t\le d_t\quad\text{for every }t. \tag{1}
$$
A zero exponent bounds unscaled error. The use of limsup matters at a boundary of a finite-cap budget.

Choose **one** kernel $\pi\in\Pi$ and construct a partial product matrix. For each observed pair $e=(i,(t,j))$ of positive mass $w_e$, choose a single real limiting prediction $m_e$.

* If $r_t>0$, all targets using that pair must equal $m_e$.
* If $r_t=0$, allow any prediction. Its cost for this task is the sum over the corresponding events of their probabilities times $(m_e-z_t)^2$. Sum this over its pairs to obtain $c_t$.

A nonzero entry makes both incident vertices active. In the graph of nonzero entries choose a rooted factorization $m_e=a_i b_{tj}$ on each connected component $C$. Propagate from a root weight equal to 1 and verify every non-tree edge. Require consistency. Put $\alpha_C=\max_{i\in C}|a_i|$ and $\beta_C=\max_{(t,j)\in C}|b_{tj}|$. A vertex incident only to zeros may use word zero. Draw one arrow $e:C\to E$ for every zero entry with both endpoints active, from the weight component to the private component. Give it length $\ell_e=r_t/2$.

These consistency and zero-entry checks build on classical partial rank-one completion. [Hadwin, Harrison and Ward (2006), Example 7 and Theorems 5 and 8](https://www.researchgate.net/publication/261932522_Rank-One_Completions_of_Partial_Matrices_and_Completely_Rank-Nonincreasing_Linear_Functionals) address exact and limiting completion without these task-specific rates. The quantity here is an error under a common bound on the two families of factors.

## Test for (1)

1. Require an acyclic arrow graph. Every directed path has length at most 2. **No path of length 2 may contain a zero-length arrow.**
2. Call the arrows and vertices on paths of length 2 critical. For a critical vertex let $h_C$ be the maximum length of a path ending there. Choose positive $\gamma_C$ on these vertices. Require $\gamma_C\ge\beta_C$ at $h_C=0$ and $\gamma_C\le1/\alpha_C$ at $h_C=2$.
3. For $r_t>0$ define
$$
 c_t=\sum_{\substack{e:C\to E\ \mathrm{critical}\\e=(i,(t,j))}}
       w_e |a_i b_{tj}|^2(\gamma_C/\gamma_E)^2 . \tag{2}
$$
For $r_t=0$ keep the earlier ordinary cost. Require $c_t\le d_t$ for every task.

**Theorem.** The test passes for some $\pi,m,\gamma$ if and only if (1) is possible. The same necessity holds along any sequence of growing caps with these upper limits. For fixed $\pi$ and $m$, taking the logarithms of the $\gamma_C$ gives only linear endpoint constraints and upper bounds on sums of exponentials of linear functions. In particular a fixed graph with fixed nonzero labels gives a convex feasibility problem for the coefficients. Choice of the kernel or of the zero-exponent predictions can still be difficult.

**Necessity.** Pass to a subsequence of kernels converging to $\pi\in\Pi$. On its positive support every event probability is eventually bounded below. Hence all used predictions there stay bounded. Take simultaneous limits. The labels at each positive exponent are forced, and the ordinary costs at exponent zero are lower bounds since discarded event costs are nonnegative.

On each active component divide its weight words by the signed root weight and multiply its private words by it. Along the tree these normalized factors converge to nonzero limits $a_i,b_{tj}$ which must fit every nonzero edge. Write $s_C$ for the root magnitude. The cap gives
$$
 (\beta_C+o(1))/A\le s_C\le A/(\alpha_C+o(1)).
$$
Every arrow has $s_C/s_E\to0$, excluding cycles. In addition $s_C/s_E=O(A^{-\ell_e})$ on every positive-length arrow. Multiplying along a path gives at most order $A^{-\sum\ell_e}$, strictly little-oh of that order if a zero-length arrow occurs. The endpoint bounds force at least a positive constant times $A^{-2}$. This proves step 1.

For a critical vertex split a length-2 path there. Its prefix length must be $h_C$, since a longer prefix could be attached to its suffix in this acyclic graph. The two parts and the endpoint bounds give
$$
 s_C=\Theta(A^{-1+h_C}).
$$
Take another subsequence so that $s_C A^{1-h_C}\to\gamma_C\in(0,\infty)$ simultaneously. These constants meet step 2. Each critical arrow has $h_E-h_C=\ell_e$, giving its term of (2) in the limit. Every uncounted cost is nonnegative.

**Sufficiency.** Increase the length of each noncritical arrow by the same small $\epsilon>0$ so that every formerly shorter path remains shorter than 2. This is possible because there are finitely many paths, and no length-2 path uses any such arrow. The changes can be made algorithmically. For example take half the smallest positive slack among $2-H_C-\ell_e-J_E$ for noncritical arrows, divided by the number of vertices, where $H_C,J_E$ are longest original prefix and suffix lengths ending at $C$ and starting at $E$. Each path using a noncritical arrow has at least the slack of that arrow. If none exists keep all lengths. Use the new longest prefix lengths $h_C$ also for noncritical vertices. Critical prefixes retain their old lengths by the suffix bound. Every arrow now has $h_E-h_C\ge\ell_e$, strictly so on noncritical arrows. All zero-length arrows are noncritical.

On noncritical vertices choose $\gamma_C=\beta_C$ at height zero, $1/\alpha_C$ at height 2 and 1 elsewhere. Use
$$
 s_C=\gamma_C A^{-1+h_C},\qquad u_i=s_C a_i,\qquad v_{tj}=b_{tj}/s_C
$$
on active components and zeros on inactive vertices. For large enough $A$ all words fit. Each nonzero label holds exactly. Every zero label tends to zero. At positive exponents the critical terms give their exact scaled prices and every other term vanishes after scaling. The unscaled costs converge to their assigned prices. The same kernel works at every sufficiently large cap. This proves (1).

## A budget with a sharp one-sided limit

Set $(r_1,r_2)=(0,4)$. Write $G_A(b)=\min\{D_1:D_2\le b/A^4\}$ and interpret an empty feasible set as infinity. For $b\ge0$ the exact answer in the limit is
$$
 \lim_{A\to\infty}G_A(b)
 =\min_{\pi,m,\gamma\ \mathrm{passing\ steps\ 1,2},\ c_2\le b} c_1 . \tag{3}
$$
In this case every second-task arrow alone has length 2. Its start has no incoming arrow and its end no outgoing arrow. Hence its term in (2) is exact at every sufficiently large cap in the construction. All other second-task predictions are exact as well in the sense that nonzero targets are met and inactive zero entries give zero. Thus $D_2=c_2/A^4$, even if $c_2=b=0$. A finite lower limit of $G_A$ supplies a sequence of cap minimizers by compactness at each finite cap. Necessity then supplies one passing kernel, pattern and constants with ordinary cost at most that lower limit. This proves both equality and existence of a right-hand minimizer whenever finite. The same construction does **not** assert exact budget feasibility at every limiting equality for arbitrary exponents, since a slack positive-length arrow can still have small positive cost.

For a fixed support and chosen pattern of first-task zeros, the cheapest endpoint choices for (3) are $\gamma_C=\beta_C$ on critical sources and $\gamma_E=1/\alpha_E$ on critical destinations. When first predictions are being optimized the $\alpha,\beta$ values must be recomputed. A finite real algebraic formulation can enumerate support and zero patterns when the input and kernel constraints are semialgebraic. The linear graph cost alone excludes that search.

## Five states that price the intermediate scale

Fix the following joint deterministic encoding. Use three weights indexed by $i=0,1,2$ and three private words per task with one additional private index $\bot$. The five rows have equal probabilities. Here the specified messages are part of the contract.

| Observation $(x,y_1,y_2)$ | Messages |
|---|---|
| $(i+1,1/(i+1),1/(i+1))$, one row for each $i$ | $(i,i,i)$ |
| $(0,1,0)$ | $(0,1,\bot)$ |
| $(0,0,1)$ | $(1,\bot,2)$ |

With both products exact in the limit there are three unit components and two arrows $0\to1\to2$, on task 1 then 2. For $r_1,r_2>0$ the feasible exponent region is $r_1+r_2\le4$. On its upper edge the leading error allowances must satisfy $d_1d_2\ge1/25$. Indeed make the exterior scales $A^{-1}$ and $A$ and the middle one $\gamma A^{-1+r_1/2}$. The actual coefficients are $(1/(5\gamma^2),\gamma^2/5)$, and (2) precludes smaller product. A slack exponent sum permits both leading coefficients zero.

At $(0,4)$ the length-2 path would include a zero-length arrow if **both** products still tended to their targets. Now an ordinary loss on task 1 is indispensable. The precise limit (3) is infinity if $b<1/5$ and
$$
 \frac1{5(1+5b)}\quad\text{if }b\ge1/5 .
$$
The three exact-in-the-limit second diagonals force $A|u_0|, A|u_1|, A|v_{2,2}|$ to have lower limit at least one. The second arrow forces $\limsup A|u_1|\le\sqrt{5b}$. The first word $v_{1,1}$ fits targets 1 and 0 with multipliers $u_1,u_0$. Its two squared residuals sum to at least $u_0^2/(u_0^2+u_1^2)$ by least squares. Take $k=\sqrt{5b}$, $u=(1/A,k/A,A)$, $v_{1,1}=Ak/(1+k^2)$, all remaining diagonal words reciprocal to their corresponding weight and $\bot$ zero. For sufficiently large caps the two stated costs are attained exactly by this code. The cost bound at finite $A$ from the argument is asymptotic.

## Costs and limitations

For fixed predictions and kernel use a pair dictionary, a spanning forest, a topological sort and two passes for longest paths. An arrow is critical precisely when $H_C+\ell_e+J_E=2$. These checks and evaluation of proposed coefficients take linear arithmetic and memory in the listed task events plus vertices with direct indexing or expected constant-time dictionaries. Coefficient optimization, arbitrary precision and choosing assignments are separate charges. The [exact replay](critical_paths.py) exercises weighted paths, cyclic failures, zero-length edges and the two constructions. No machine learning timing is inferred.

This gives rate and coefficient conditions for reuse of a shared scalar word. The contract does not allow nonlinear decoding, vector words, per-sample transforms or hidden side information. The [general finite-rate problem](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) asks substantially more.

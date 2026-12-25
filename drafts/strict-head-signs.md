# Which head rows can decide a gradient sign?

For one frozen linear softmax head, a validation label can make most candidate classes irrelevant to a **strict zero-cutoff** decision. A small sorted table suffices to detect an input-dependent regime. In the cold row model, every distinct-label success of the test below uses the minimum possible number of candidate rows. The test can still miss many cheap decisions. In particular, a label low in the validation order can make the table useless.

## Score and observations

Use one scored position, $C\ge1$ classes, candidate feature $x$ and label $y$, validation feature $v$ and label $t$. Include the constant coordinate in both features exactly when the bias is a trained part of the head. Let $a,b$ be their finite logits, $p,q$ the respective softmax distributions, and $H=x^\top v$. The Frobenius inner product of the two head gradients is

$$
S=H(p-e_y)^\top(q-e_t).
$$

This is the [T2 score](../records/46d671dc-b29e-4546-b9c5-48de2f816e4b.md). Accept precisely when $S>0$. Use exact comparisons of $H$ and the relevant logits. Rational features and weights suffice. The theorem concerns this one score, without a claim about the ranking of full-network updates. A candidate row probe gives the logit $a_i$ or the entire corresponding head row, which costs a length-$d$ dot product to score. The validation direction is fixed during reuse. Charge its construction before reuse.

## A cold certificate with no exponentials

One class or $H=0$ gives a tie. If $C>1$ and $y=t$, the residual inner product is positive, by the product of the two positive off-label masses plus the overlap of their off-label entries. This is the [earlier sign shortcut](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md).

Take $C>1$, $H\ne0$, $y\ne t$. Put $I=[C]\setminus\{y,t\}$, $u_i=a_i-a_t$, $v_i'=b_i-b_y$, and $J=\{i\in I:v_i'>0\}$. The sign of $S/H$ is the sign of

$$
F=-2+\sum_{i\in I}g(u_i,v_i'),\qquad
g(u,v)=e^{u+v}-e^u-e^v.
\tag{1}
$$

Indeed, multiply $S/H$ by the two positive softmax denominators. Write $X_i=e^{a_i}$ and $Y_i=e^{b_i}$. In $\sum_i X_iY_i-X_t\sum_i Y_i-Y_y\sum_i X_i$ the $X_yY_y$ and $X_tY_t$ terms cancel, leaving $-2X_tY_y$ and the terms over $I$. Divide by $X_tY_y>0$. Neither $a_y$ nor $b_t$ remains. For $v\le0$, $g=e^u(e^v-1)-e^v<0$. So $J=\varnothing$ forces $F<0$ without a candidate head read.

Fix a cap $k$. Retain the largest $\min(C-1,k+1)$ off-$t$ validation logits with IDs, in descending order with a fixed ID tie break. If $y$ is absent, abstain. Otherwise all entries strictly above $b_y$ are present, so $J$ is known and $|J|\le k$. A tie across the retention boundary can cause extra abstentions. For nonempty $J$ inspect $t$ and every $i\in J$. No candidate normalizer is needed.

**Surplus test.** Each inspected $u_i\le0$ contributes at most $-1$ since $g+1=(e^u-1)(e^v-1)$. Let $m$ count those rows. For $z\ge0$ put $L(z)=(\max(0,1-z/16))^{16}$. For the remaining rows, $u_i,v_i'>0$, form only nonnegative charges

$$
P(u,v)=2^{\lceil 3(u+v)/2\rceil}
        \max(0,1-L(u)-L(v)).
$$

If $\sum P<2+m$, then $F<0$. Accept exactly when $H<0$. Otherwise abstain. For dyadic logits all operations on this path are comparisons and rational arithmetic. An excessive shift count can trigger abstention before allocating the power of two.

*Proof.* The tangent bound $1-z/16\le e^{-z/16}$ gives $L(z)\le e^{-z}$. Also $e^{-2/3}\ge(23/24)^{16}>1/2$, so $e^s\le2^{\lceil3s/2\rceil}$ for $s\ge0$. Apply these bounds to $g=e^{u+v}(1-e^{-u}-e^{-v})$. We get $F\le -2-m+\sum P$, as claimed. In particular $u+v\le4/3$ suffices for a zero charge by convexity of $L$ and $2L(2/3)>1$. A check of this simpler condition can precede the powers. The sum can certify cases with individual positive terms. Dropping a positive charge without an upper bound would be unsound.

**Exact completion.** For any abstention evaluate the full score, reusing already read logits if available. For finite rational logits, rational $H$ and a represented rational threshold $\tau$, store the true score as its symbolic ratio of exponential sums. The [grouped coefficient test](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md) decides equality by clearing denominators. For a common positive integer denominator $D$ of the exponents, $e^{1/D}$ is transcendental since its $D$th power is $e$. A rational Laurent polynomial at that base vanishes precisely when all its coefficients vanish. At cutoff zero and $C>1$, evaluation of the cleared polynomial at formal base one is $H(C^2\mathbf{1}_{y=t}-C)$, excluding equality for $H\ne0$. Every non-tie separates under convergent outward refinement. The number of precision steps depends on the input. A fixed FP64 calculation supplies no such termination guarantee.

## What is saved and what is necessary?

For $N$ candidates let $E$ contain all trivial ties, same-label sign decisions, and all table hits that pass the distinct-label test (including an empty $J$). Against evaluating every candidate in full, the number of exact scores saved is **exactly $|E|$**. If $p_i$ counts distinct candidate row probes made by the screen before fallback on example $i$, caching them costs at most $k+1$ logits per active example. With reuse the number of raw candidate logits is

$$
\sum_{i\in E}p_i+C(N-|E|).
$$

A batched fallback that rereads them adds $\sum_{i\notin E}p_i$. The initial validation scan costs $C$ row products, $O(C\log(k+2))$ comparisons with a heap and $O(k+1)$ retained entries for one validation example. Preserve or rebuild the full validation information needed for fallback, charging its state or its second scan. Count $N$ feature dots, $O(N(k+1))$ table and sign operations for a linear table scan, and the full exact arithmetic of every fallback. In a stream with $|E|\ge\rho N$, at least $\rho N(C-k-1)$ candidate row products are saved with reuse. These are counts of row products and arithmetic operations. Rational bit costs and refinement precision can matter. Even a reduction in row products can lose on elapsed time. For $Q$ validations the logical pair savings add, but a candidate avoids a shared full scan only when **all** $Q$ decisions succeed. Count the union of probes for that candidate.

**Optimality in the cold oracle.** Give the decoder even the entire validation vector $b$, labels and nonzero $H$. Require correctness for every completion of the unread candidate logits by arbitrary finite values. There is no candidate normalizer, extra head-derived advice, or promise connecting unread rows beyond these observations. This model permits an actual common linear head when $x,v$ are independent. For example $x=(1,1),v=(1,0)$ and row $(b_i,a_i-b_i)$ realize arbitrary pairs, with $H=1$. For fixed dependent features or additional information such as row norms the converse need not apply.

In unscaled numerator units the coefficients of $X_i$ are $Y_i-Y_y$ on $I$, zero at $y$, and $-(\sum_{j\ne t}Y_j+Y_y)$ at $t$. On any input with $F<0$, an unread member of $J$ could dominate all other terms by increasing its logit. All of $J$ are necessary. If $J$ is nonempty, some negative-coefficient row must also be read, since otherwise all negative masses could simultaneously be made arbitrarily small. Consequently every successful nonempty-$J$ surplus test attains the minimum $|J|+1$ distinct probes on that input. The empty-$J$ test attains zero. This lower bound concerns a decoder required to be correct on *all* inputs, including alternatives outside the successful set. It does not claim optimality on an abstention.

There is a shared-query family where union accounting is sharp. Use $v_q=e_q$, $x=\sum_{q=1}^Q e_q+e_{Q+1}$, and rows $(b_{1i},\ldots,b_{Qi},a_i-\sum_q b_{qi})$. Each $H_q=1$. Choose $y\ne t_q$ and sets $J_q$ disjoint from $\{y,t_q\}$, and let $b_{qi}=1$ on $J_q$ and zero elsewhere. Take all $a_i=0$. Then $F_q=-C$, and for every nonempty $J_q$ the sole negative row is $t_q$. Give each table enough space to contain $y$, using an ID-first $y$ in the tied block. The exact required union is

$$
\bigcup_{q:J_q\ne\varnothing}\left(J_q\cup\{t_q\}\right).
$$

For any such query increasing a single $a_j$, $j\in J_q$, by $D=\lceil\log_2(3C)\rceil$ increases $F_q$ by $(e^D-1)(e-1)>C$. Decreasing only $a_{t_q}$ by $D$ leaves positive mass at least $e-1>1$ against negative mass below $3Ce^{-D}\le1$. All validation logits and all other rows remain unchanged. The perturbed inputs have opposite strict answers. This also exhibits why inspecting just a subset of the strictly higher logits can fail.

## Scope of the representation change

[Defant, Theorem 2.1 and §4](https://arxiv.org/pdf/2612.35056) derives positivity after a normalization and a geometric interpretation of coefficient extraction. The transferable question here is which change of representation makes a one-sided remainder checkable. In (1) the original score is signed. Cancel the two label terms first, expose the classes that can contribute adversely, and bound their positive parts. The proof uses elementary inequalities, with no rate divisibility, Schubert basis, flag geometry or complexity conclusion imported from the paper. The [Axiom formalization](https://github.com/AxiomMath/TasepSchubert) also motivates separating the decision challenge from the proof and listing numerical obligations explicitly.

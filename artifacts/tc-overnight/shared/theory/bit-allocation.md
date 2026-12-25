# Choosing how to split a fixed total rate

Giving the designer a **total** budget instead of three prescribed field sizes can change existence of an optimizer. Whether the sender knows both requests when selecting the stored matrix is decisive. This note uses the [shared product decoder](source-rank.md), finite sources, freely designed finite real books and two mean squared Frobenius errors. No clipping, extra bits, decoder randomization or sample-dependent remapping. Books are public and their precision and storage are separate from the per-use rate.

* With **joint** access and enough inner width to store the two products side by side, the optimum at any feasible second budget always exists. Even when stochastic encoding helps, only one source atom needs to randomize between two messages. For rational data a finite calculation using at most quadratic equations suffices at each rational budget.
* With **separate** senders, for **every total rate of at least three bits** there is a finite, strictly positive law at width two for which every $0\le B<1$ has first infimum zero and no minimizer. This holds even when the designer can choose *any* field sizes with product at most $2^b$. If any field has a single word, approachable simultaneous zero is attainable for this square width and independent paired targets. The three-bit start is sharp.
* On that law imposing an entry cap $A$ gives the sharp leading first error $9(1-\sqrt B)^2/(10A^4)$ for each fixed $0\le B<1$, including after optimizing the allocation. A fixed cap at feasible budgets restores existence. An amplitude cap does not pay for precision.

For the three-bit lower threshold, use the [one-word arguments](positive-vectors.md#where-closure-returns). At two bits or fewer some field is a singleton even under the packed bound. There are only finitely many splits. This argument concerns simultaneous zero only.

Use integer alphabets of sizes $r,h,q$ with $rhq\le M=2^b$. The receiver returns $U_i v_j,U_i w_l$ using the same $U_i$. The product bound allows packing the triple in a single index. If each field has to occupy an integer number of bits, the class shrinks, but every displayed optimum or approaching construction remains available. A fixed code has one allocation and one triple of books. Random selection of allocations or decoder books between draws is excluded.

## Joint access

Suppose the targets $C_t$ have sizes $m\times n_t$ and the inner width satisfies $k\ge n_1+n_2$. This is a check on dimensions before any loss calculation. The product decoder can return at most $M$ ordered pairs. Conversely put all bits into the shared field. Use the first $n_1+n_2$ columns of each $m\times k$ matrix word for an arbitrary prescribed pair and let the two singleton private books be the corresponding columns of the identity. This realizes **every** list of $M$ pairs. The sender has to see both products' inputs before picking the matrix. Neither a matrix chosen before the requests arrive nor a nearest-factor constraint has that freedom.

Let the finite source have $N$ labeled atoms with positive probabilities. Each draw goes to a center, a pair of product reconstructions. At fixed assignment probabilities replace each nonempty center by the two conditional means. This weakly decreases both errors, by the separate squared error identities. Empty centers do not matter. The means are in the compact convex hulls of the target components. Thus the optimum exists by compactness of these hulls and of the assignment simplices, whenever the feasible set is nonempty.

Here is an **all-budget procedure** with a matching converse.

1. Start with every deterministic assignment to $M$ centers. Also consider every edge between two assignments differing at just one atom. Move a fraction $u\in[0,1]$ of that atom to its alternative center.
2. Refit the centers by conditional means. The errors $E_t(u)$ are the total target second moments minus $\sum_l \|s_{lt}\|_F^2/p_l$, with $s_{lt}$ the probability-weighted target sum at center $l$ and $p_l$ its mass. Give zero-mass centers contribution zero. The formulas are continuous and concave, since each is the minimum over centers of an affine cost.
3. For the given second budget $B$, keep feasible endpoints and any interior roots of $E_2(u)=B$. For an identically equal segment use just its endpoints. The only varying center masses and sums are affine, at at most two centers. For a center already holding mass $p>0$ at mean $c$, adding mass $s$ at target $x$ increases within-center error by $ps\|c-x\|_F^2/(p+s)$. Use the base assignment with the split atom removed and take $s$ to be its mass times either $u$ or $1-u$. An initially empty center incurs zero. Clearing positive denominators on the open segment therefore yields degree at most two. Concavity of $E_1$ puts its minimum on each feasible interval at an endpoint.
4. Take the smallest resulting first cost with its assignment and fitted books. If the list is empty the problem is infeasible. Equivalently the minimum feasible second budget is the smallest second cost over deterministic assignments. On a purely deterministic contract keep only those assignments throughout.

To prove completeness for stochastic encoding, hold the optimal centers fixed and solve the linear problem in the assignment probabilities. An optimum occurs at an extreme point of the product of the probability simplices intersected with one closed halfspace. Any point on a face of the product of dimension at least two, taken in the relative interior of its smallest face, admits a nonzero motion in that face preserving the second cost in both directions. It cannot be extreme. Vertices and edges therefore suffice. Refitting their centers cannot increase either loss. No convexity of the joint two-loss region or supporting-price assumption is needed.

Up to $M^N$ assignments and $N\binom M2 M^{N-1}$ edges suffice. Direct recomputation per candidate takes $O((N+M)m(n_1+n_2))$ arithmetic and there are at most four candidate fractions per edge. This counts exact comparisons and arithmetic with roots separately from their bit complexity. After precomputing a curve for each edge, each new budget needs just feasibility and root tests per edge and recovery of the winning books. Probabilities in a stochastic encoder are free as instructions under this contract. The code stores up to $M m k$ matrix entries and $k(n_1+n_2)$ private entries, with the known zero padding and coordinate columns optionally implicit. There is no claim of efficient training, low storage or inference savings.

### An edge can be necessary

Take targets $(0,0),(0,1),(1,1)$ equally often and one total bit. Width two suffices, for example with $X=(1,0)$ and both private inputs carrying their respective target in the first coordinate. Assign the two outside atoms to different centers and send a fraction $u$ of the middle atom to the first center. Then
$$
 E_1(u)=\frac{1-u}{3(2-u)},\qquad E_2(u)=\frac{u}{3(1+u)} .
$$
At $B=1/9$ take $u=1/2$. The deterministic minimum is $1/6$ since a pure second partition is required. The stochastic minimum is $1/9$. For split $(0,0)$ with the other two atoms in different centers, both remaining second targets are 1 and each receiving center contributes $s/[3(1+s)]$ with $s$ its share of the split. Their sum is at least $1/6$. For split $(1,1)$ the same calculation applies to the first targets. If both nonsplit atoms coincide in their assigned center, at least one loss is already $1/6$ or more before adding either fraction. The middle split thus gives the asserted minimum by monotonicity on its edge. Both losses $1/9$ lie strictly above the chord between the deterministic endpoints in the sense that their sum exceeds $1/6$. A single weighted price cannot select this optimum.

## A law that forces separate senders to use all three fields

Fix $b\ge3$ and set $p=2^{b-2}$. Use $g=(1,1)^\top$, $z=(1,2)^\top$, $f_1=(1,1)^\top$, $f_2=(2,3)^\top$, $e=(0,1)^\top$ and
$$
 E=\begin{pmatrix}1&1/20\\1/20&1\end{pmatrix},
 \qquad g_i=g+\frac{i-1}{100p}(1,0)^\top\quad(1\le i<p).
$$
On each row of this table let $X=S E^{-1}$, $Y_1=E f$ for each listed column $f$ in turn and $Y_2=E w$. Each low draw has probability $1/8$, and each of the $2(p-1)$ high draws has probability $1/[4(p-1)]$.

| Row | $S$ | Two $f$ inputs | $w$ | First targets in order | Second |
|---|---|---|---|---|---|
| $L$ | $[g-z/6,\ z/6]$ | $f_1,2f_1$ | $12e$ | $g,2g$ | $2z$ |
| $J$ | $[g-z/4,\ z/6]$ | $f_2/2,f_2$ | $12e$ | $g,2g$ | $2z$ |
| $H_i$ | $[g_i,\ 3z]$ | $f_1,f_2$ | $30e$ | $g_i+3z,2g_i+9z$ | $90z$ |

All source entries are strictly positive and at most 30, all $X$ are invertible and both target columns on each draw are independent. Scaling both factors by $1/30$ and the books by the same factor puts the sources in the unit cube and divides the budget and losses by $30^4$. Local encoders see their own inputs only. Repeated inputs therefore have the same outputs for each deterministic rule. Arbitrary input-independent common and private randomness gives mixtures of these finitely many deterministic rules by pre-sampling all choices.

### Construction

Use $(r,h,q)=(p,2,2)$. Group both low matrices into one index and give every high matrix its own index. Send the first private index 1 on $f_1,f_2/2$ and 2 on $2f_1,f_2$, using the displayed coordinates before $E$. Send the second index by low versus high. Decode the low matrix as $[g,\epsilon z]$, high matrices as $[g_i,3z]$, first words as $f_1,f_2$, second words as $(2/\epsilon)e$ and $30e$. For positive $\epsilon$ this gives $D_1=25\epsilon^2/2$ and $D_2=0$. Replacing the matrix words by their products on the right with $\left(\begin{smallmatrix}1&-\epsilon/2\\0&1\end{smallmatrix}\right)$ and applying the inverse to the private words keeps every prediction unchanged and makes every entry positive for sufficiently small $\epsilon$.

For exact first output use the low matrix $[g,0]$ and the low second word $(3,0)^\top$. This gives $D_2=1$. Negative budgets are infeasible. Hence it remains to exclude attainment for $0\le B<1$.

### Why reallocating cannot help

We prove a stronger separation. **No allocation other than $(p,2,2)$ can even approach** first loss zero at a fixed second budget below 1. Fix such a budget. If there were such a sequence, take subsequences with constant field sizes and convergent mixture weights on the finitely many deterministic rules. Every rule of positive limiting probability has first loss tending to zero and bounded second loss. Pass again to obtain limits of its predictions. Some such rule has limiting second loss at most $B$ by nonnegativity and averaging. Work with this rule.

* The common first input $f_1$ gives $p$ different first targets at $L$ and the $H_i$. Thus $r\ge p$. Every high row requires $h\ge2$. As $rhq\le4p$, a second field of at least two words forces exactly $(p,2,2)$. When $r=p$, row $J$ must use the low matrix. Its $f_2$ output is $2g$, different from that of any high row on this same input.
* For $(p,2,2)$ with **exact** first output, the first words are a basis because the high pair is independent. They both go to the line of $g$ on the low row. This forces at least $2$ squared second error on each low draw, giving $D_2\ge1$. For randomization with zero first loss apply this to every deterministic rule used.
* Consider all other allocations, so $q=1$. Use the two words on the common $f_1,f_2$ as a basis, possible eventually by the independent first predictions at any high row. In these coordinates the high matrices converge to $[g_i+3z,2g_i+9z]$. The sole second word has bounded coordinates since its predictions through these invertible matrices stay bounded. Write the limiting coordinates as $(x,y)$. Put $t=x+2y$ and $s=3(x+3y-30)$. The limiting residual on high row $i$ is $t g_i+s z$. Its squared norm is at least $t^2/5$ by taking the dot product with $(2,-1)$, since $(2,-1)g_i\ge1$. Its second coordinate is $t+2s$. The mean squared error among high draws is below 2, so $|t|<4$, $|s|<3$, $y=30+s/3-t>25$ and $x=t-2y<-46$.
* Both low matrices have bounded normalized entries. The first uses the first basis vector and the second word, independent even in the limit because $y\ne0$. The other uses the second basis vector and the second word, independent since $x\ne0$. Take limits. If both limiting matrices are singular their images lie on the line of $g$, forcing total second cost at least 1. When $r=p$ this is automatic since $J,L$ coincide and together send both basis vectors onto that line.
* Otherwise $r>p$ and $h\le3$. With only two words both low matrices are singular in the limit. If the limit for $L$ is invertible, the word on $2f_1$ must tend to twice the first basis vector. If the limit for $J$ is invertible, the word on $f_2/2$ must tend to half the second. Each requires the third slot and they cannot both do so. Thus one matrix is singular. If $L$ is invertible, $J$ must send either the first basis vector or its double to $g$, and the second to $2g$. Its second prediction is $d g$ with $d=t$ or $t/2+y$. If $J$ is invertible, $L$ sends the first basis vector to $g$ and either the second or half the second to $2g$, giving $d=t$ or $t+2y$.

The exceptional values $t/2+y$ and $t+2y$ exceed 23, already too expensive. For $d=t$ the singular low row alone has probability $1/4$ and the highs have probability $1/2$. They force
$$
 D_2\ \ge\ \tfrac14\big(2(t-3)^2+2\big)+t^2/10\ \ge\ 5/4 .
$$
This contradiction exhausts even the packed allocations. The example uses only $2p$ distinct **pairs** of outputs. A joint sender can attain zero on both with $b-1$ bits by transmitting their pair index. For separate senders **one extra bit** suffices. Use $p+1$ matrices, four first words and a single second word. Decode $f_1,2f_1,f_2,f_2/2$ to $e_1,2e_1,e_2,e_2/2$, and the second field to $(-60,30)^\top$. Use the high first targets as the columns of each high matrix. For $L$ and $J$ respectively take
$$
       [g,\ 2g+z/15],\qquad [g-z/30,\ 2g].
$$
Both products are exact on every draw. At rate $b$ the approaching construction stores $4p+8$ scalar entries. At $b+1$ this exact construction stores $4(p+1)+10$. Unused binary strings need no book coordinates.

### A sharp cost for bounded words

Let $F_A(B)$ be the minimum first loss for separate senders at total rate $b$, with every entry bounded in absolute value by $A$. Minimize also over the split. Compactness gives existence whenever feasible, since there are finitely many deterministic rules, a compact simplex of their mixtures and finitely many splits. For each fixed $0\le B<1$,
$$
                  \lim_{A\to\infty} A^4F_A(B)=\frac9{10}(1-\sqrt B)^2 .
$$

Here are details to check the effect of repeated inputs and of the larger high second target. Put $c=(-1,1)^\top/2$, $a=(1,2)$, $d=(1,3)$, $s=\langle a,d\rangle/\|a\|^2=7/5$, $\theta=2(1-\sqrt B)$ and $\lambda=3\theta/(A^2-18)$. Use the same indices as in the approaching construction and take $A\ge10$. Replace the preliminary low matrix and low second word with
$$
 [g-\lambda s c,\ \lambda c],\qquad
 (3,\ 3s+\theta/\lambda)^\top.
$$
Use the [bounded change of coordinates](positive-uniform.md#filling-both-capped-entries-of-the-high-product), multiplying every preliminary matrix on the right by $A\left(\begin{smallmatrix}1/2&-1/2\\1/12&1/4\end{smallmatrix}\right)$ and transforming all words inversely. The enlarged high second word becomes $(90/A,90/A)^\top$, within the cap. The remaining entries fit by the same inequalities there, since $0\le(g_i)_1-1\le1/100$. Both low rows now have second prediction $3g+\theta c$. The low first offsets are $\lambda(d_j-sa_j)c$, with total probability $1/4$ on each $j$ and $\|d-sa\|^2=1/5$. Thus $D_2=B$ and $D_1=\lambda^2/40$.

Conversely take any sequence of capped minimizers. Only $(p,2,2)$ can persist as $A$ grows by the separation above. Each of the $2p$ distinct first targets must have some first prediction within $o(1)$ since all source masses are fixed and positive. These predictions occupy all $2p$ cells, one cell per target for large $A$. Any draw uses its designated cell with probability $1-o(1)$ by positive separation. Some deterministic rule therefore uses all the designated cells. It forces the layout above, since $f_1$ occupies one column across $L$ and all highs, $f_2$ the other on the highs and $J$ shares $L$'s row. Relabel the words accordingly.

Write $V$ for the actual $2\times2$ first book, $U$ for the common low matrix and $H$ for any one high matrix. Put
$$
 u=g^\top UV/2\to a,\qquad v=e_2^\top HV\to(7,20)=a+6d,\qquad
 y=(-1,1)UV\to0 .
$$
For large caps $u,v$ span the plane and $V$ is invertible. Write $y=\alpha u+\beta v$ with $\alpha,\beta\to0$. Projecting away from $u$ gives
$$
 D_1\ge(1-o(1))\|y\|^2/8
 \ \ge\ (1-o(1))\beta^2(36/5)/8.
$$
Choose the nearest second word $w$ to the low target through $U$. Its output is bounded since the low mass on this row tends to $1/2$. Cancelling $V$ gives
$$
 |(-1,1)Uw|\le|\alpha|\,|g^\top Uw|/2 +|\beta|\,|e_2^\top H w|
 \le o(1)+2A^2|\beta| .
$$
The transverse target is 2. Therefore $B\ge(1-o(1))(2-2A^2|\beta|-o(1))_+^2/4$, giving $\liminf A^2|\beta|\ge1-\sqrt B$. This proves the lower bound with randomization and allocation both allowed. The argument holds for fixed $p,B$ and has no uniformity claim as the total rate grows.

## Checks and limitations

Run `python3.11 -B check_bit_allocation.py` in this directory and compare the [transcript](check_bit_allocation.txt). The [exact fixtures](check_bit_allocation.py) exercise the joint example, source identities, packed splits, exceptional low coefficients, cap construction and the extra-bit solution. The general statements use the proofs above. Testing this separation on a single already-known product pair would change the contract. The law, common decoder and time of observation matter. [Sao et al.'s broader question](https://arxiv.org/html/2609.05641v1#S10) includes other rounding and overload rules.

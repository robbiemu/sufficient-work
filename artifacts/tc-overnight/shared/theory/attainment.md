# Failure of attainment at arbitrary finite positive bit counts

The [three-state example](source-rank.md) leaves two natural questions. Does the zero-bit field cause the failure? How much does a cap on the decoded values cost? Here all three fields can have **any positive bit counts**. One family answers both questions, even against an encoder that sees everything and can randomize.

Use one bounded scalar source triple per draw, two squared product errors and identity transforms. Let $p,h,q$ be the numbers of weight words, first input words and second input words respectively. For exactly $r_0,r_1,r_2$ full bits use $p=2^{r_0}, h=2^{r_1}, q=2^{r_2}$. All public **real** words are fixed before the draw. Three indices are sent. The decoder returns $u_i v_j$ and $u_i w_l$ for the same $u_i$. There is no decoder seed, free rescaling per sample, clipping, or postprocessing of the products. This is a statement about transmission at a fixed number of bits with *designed* books. It does not concern a prescribed finite menu like [W4A8](../../plans/shared.md).

**Theorem.** For every $p,h\ge2$, $q\ge1$ there is a finite rational source and $\eta>0$ for which the following holds for every budget $0<B\le\eta$.

* Over all schemes with second loss $L_2\le B$ the first infimum is zero and is never attained. This holds for separate deterministic encoders and for every relaxation up to and including joint stochastic encoding with these fields and this decoder.
* If every decoded scalar has absolute value at most $A$, then for each fixed such $B$ and sufficiently large $A$ the optimum first loss for either of these two classes exists and is $\Theta(A^{-4})$. If every word instead belongs to a finite range of representable numbers, the lower bound persists. The upper bound uses specified real values.
* After rescaling the inputs and the losses the source can be put in the unit cube. The phenomenon does use zero target coordinates. For **strictly positive** products on a finite source in this scalar model, a minimum exists at every feasible budget for either of the two encoder classes.

## The family

Put $Q=2q+1$, and write
$$
 a_i=4Q^i\quad(0\le i<p-1),\qquad
 b_j=qQ^j\quad(0\le j<h-1),\qquad c=2b_{h-2}.
$$
Use the following equiprobable draws. The right column gives the targets **before** encoding.

| State | $(X,Y_1,Y_2)$ | $(XY_1,XY_2)$ |
|---|---|---|
| Zero | $(0,b_0,0)$ | $(0,0)$ |
| Low | $(1,c,0)$ | $(c,0)$ |
| High, one for every $i,j,1\le l\le q$ | $(a_i,b_j,l)$ | $(a_i b_j,a_i l)$ |

Put $N=2+(p-1)(h-1)q$ and $\eta=1/(8N)$. Write $a_*=a_{p-2}$. No data-dependent real number is transmitted.

**Construction.** For a large $A$, use the following separate weight, first and second decodes.
$$
\begin{array}{c|cc}
 X&0,\ 1&a_i\\\hline
 u&c/A&A a_i/a_*
\end{array}
\quad
\begin{array}{c|cc}
 Y_1&c&b_j\\\hline
 v&A&a_* b_j/A
\end{array}
\quad
\begin{array}{c|cc}
 Y_2&0&l\\\hline
 w&a_*/A&a_* l/A
\end{array}
$$
The last field uses word 1 also at zero. The books fit for $A^2\ge\max(c,a_* b_{h-2},a_* q)$. Both high products and the low first product are exact. Thus
$$
 L_1=\frac{(c a_* b_0)^2}{N A^4},\qquad
 L_2=\frac{2(c a_*)^2}{N A^4}.
$$
In particular any positive second budget holds for all sufficiently large $A$.

## Why the lower bound survives joint encoding

Suppose $L_2\le\eta$ and $L_1<\eta$. In each state at least one index triple used there must have **both** products within $1/2$ of the targets. In fact $N(L_1+L_2)<1/4$, and failure in any one state alone would cost at least $1/4$ in the sum of conditional errors. Pick one such triple per state. We show that **every** weight word and **every** first private word must be used on the high and low states alone.

1. Among those states there are $(p-1)q+1$ distinct second targets, integers at distance at least one. Indeed $a_{i+1}>q a_i$. Their $1/2$ neighborhoods are disjoint. Omitting any weight word leaves at most $(p-1)q$ second predictions. This proves the claim for weights.
2. A chosen pair of nonzero second and first predictions has ratio $v_j/w_l$ in first-over-second order. On the high states the ratio for each source pair $(b_j,l)$ lies strictly in
$$
 \left(\frac{b_j-1/8}{l+1/8},\frac{b_j+1/8}{l-1/8}\right).
$$
These $(h-1)q$ intervals are disjoint. At fixed $b=b_j$, compare $l$ with $l+1$ by cross-multiplying. The gap numerator is $3b/4-(2l+1)/8>0$. Between consecutive $b,Qb$ use
$$
 \frac{b+1/8}{1-1/8}<\frac{Qb-1/8}{q+1/8},
$$
which follows from $b\ge q\ge1$. The low ratio, if finite, has absolute value greater than $2c-1$ and so exceeds the largest upper endpoint in absolute value. If the second prediction there is zero, designate its ratio infinity. Thus $(h-1)q+1$ distinct ratios are necessary, but omitting a first word leaves at most $(h-1)q$ including any infinities. The first predictions on these states are positive, so there is no $0/0$ ambiguity.

Every high or low first target is at least two. Consequently every word $u_i$ and $v_j$ occurs in a first prediction with absolute value above one. If all words are bounded by $A$, every such word has magnitude at least $1/A$. Even with arbitrary randomness the zero state's first prediction therefore costs at least $A^{-4}$. In total,
$$
 L_1\ge\min\{\eta,1/(NA^4)\}.
$$
Every finite collection of real words has a finite bound $A$, ruling out attainment even when the model imposes no cap. For fixed $A$ the books and stochastic kernels form compact sets and the losses are continuous. Deterministic maps on this finite source form a finite set. This gives existence when feasible and proves the sharp power law at fixed $B$.

## A boundary at strict positivity

Rescale all three source coordinates by the same constant $d>0$ bringing the largest down to one. The rules can be transported in both directions by rescaling the books by $d$. Losses and the second budget scale by $d^4$ and the cap by $d$. Hence bounded inputs alone cannot prevent the failure.

Suppose instead that on every positive-mass state **both product targets are strictly positive**. For a finite source use any compact set of allowed joint index kernels independent of the numerical books. This includes finite local deterministic rules and their independent stochastic versions, as well as arbitrary joint stochastic encoding. At any feasible second budget take a minimizing sequence of feasible codes. Replacing every scalar word by its absolute value cannot increase either squared loss. Pass to a subsequence along which every index probability has a limit. Fix the limiting kernel.

Draw a bipartite graph between weight and private words, with a separate private vertex for each task and index. Keep pairs whose limiting probability of use is positive. Their predicted products are bounded along the sequence, since the losses are bounded and the source is finite. Pass to a subsequence on which every such product has a limit. Evaluating those limits at the limiting kernel gives losses no larger than the respective lower limits, since dropped terms are nonnegative.

Partition the graph into connected components of **strictly positive limiting products**, allowing isolated vertices. Within any component having an edge, choose a weight as root and record its positive value $s_n$ along the sequence, ignoring a finite prefix. Divide its component's weight words by $s_n$ and multiply its private words by $s_n$. All these normalized words converge to finite positive values, by traversing a spanning tree using the positive edge limits. An isolated weight or private word may first be replaced by a strictly positive number tending to zero sufficiently fast whenever it is zero. For example at step $n$ replace every such zero by $1/(n(1+M_n))$, where $M_n$ bounds all other words at that step. This preserves every product limit. Use its own value as $s_n$ for a singleton weight, or the reciprocal for a singleton private word, giving normalized value one.

Now replace all normalized words by their positive limits, and undo the normalization using the component scales at a common finite step $n$. Every positive limiting product is **exact**. For a zero limiting edge from component $C$ to component $D$, the ratio $s_{C,n}/s_{D,n}$ must tend to zero because both normalized words have positive limits. The new product on that edge is positive and tends to zero. Take $n$ large enough that all such products are smaller than the smallest target. This can only improve the error relative to zero. Together with the fixed limiting kernel, these finite words attain the optimum. This proof needs common scalar signs, and does not assert existence for matrix words or arbitrary sign patterns.

## One bit in each field

Set $p=h=q=2$. The four equally likely source triples are $(0,2,0),(1,4,0),(4,2,1),(4,2,2)$, with targets $(0,0),(4,0),(8,4),(8,8)$. The budget range includes $B=1/32$. On the three positive-first states we need three second predictions near $0,4,8$ and three distinct first-over-second ratios near $\infty,2,1$. Neither weight nor first-input field can spare an index to store a zero. With $A=16$ use $u\in\{1/4,16\}$, $v\in\{1/2,16\}$ and $w\in\{1/4,1/2\}$. Then $L_1=1/256,\ L_2=1/512$. Doubling the cap with the same construction divides both by 16.

## Which additional word removes the obstruction?

Keeping all other sizes unchanged, these statements hold throughout the family for the stated positive budgets. One extra word in a full fixed-length field costs one more bit.

* Add a second-input word. Use $u(0)=0$, $u(1)=u(a_0)=a_0$, $u(a_i)=a_i$, $v(c)=c/a_0$, $v(b_j)=b_j$ and $w(y)=y$. Both losses vanish, with deterministic separate encoders.
* Add a weight word. Use $u(0)=0$, $u(1)=\delta$, $u(a_i)=a_i$, $v(c)=c/\delta$, $v(b_j)=b_j$ and $w(0)=w(1)=1$, $w(l)=l$. The losses are $0,\delta^2/N$. Choose a small enough $\delta>0$. This also uses separate encoders.
* Add a first-input word. A joint encoder can use the preceding construction with $u(0)=\delta$, sending the extra first word of value zero in the zero state only. **No number** of extra first words suffices for independent local encoding. Indeed exact first products force the local observation $b_0$ to use only nonzero decodes by the high states. The zero state must then use a zero weight. High and low states require nonzero weights, leaving only $(p-1)q$ second predictions there, which violates the separated-target count at $L_2\le\eta$. The original infimum construction remains available.

For the same one-bit example above, an arbitrary function of all three one-bit indices can distinguish the four states. For instance use the weight bit for high, the first input bit for low, and the second input bit for $Y_2=2$. The product-decoder constraint matters.

Run `python3.11 -B check_attainment.py` in this directory for the [exact arithmetic checks](check_attainment.txt). The proof concerns the existence of codes at fixed bit budgets. It gives no efficient solver for a general table.

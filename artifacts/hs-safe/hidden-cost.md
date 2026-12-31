# What must be observed when the sites are free?

Use the [hidden-column promise and parameters](hidden.md#the-promise). In particular $t^2\le k=\lfloor d/(8L^5)\rfloor$, $d=Bt$ is sufficiently large and the anchor is paid. Count deterministic worst-case **additional scalar probes**, with free computation for the lower bounds. The word, including the support, must work simultaneously on every surviving promised table. There is no restriction on where to probe.

* Forcing even one block to contain $r$ selected sites, $1\le r\le t$, costs at least $2(B(r-1)-k+1)$ probes **outside the selected set**. For $r/t\to1$ and $t\to\infty$ this is $(2-o(1))d$. [Screening](hidden.md#price-of-the-search) gets $\lfloor k/t\rfloor$ whole blocks and a valid word with $(3+o(1))d$ extra reads.
* For an **arbitrary** common word, if $Q$ denotes the optimal adaptive depth, then
$$
 \Omega\left(k\log d+\min\{kt,\sqrt{kd}\}\right)
 \ \le\ Q\ \le\
 O\left(\min\{k(t+\log d),d\}\right).                                  \tag{1}
$$
With only one batch after the paid anchor the lower bound improves to $\Omega(k\log d+\min\{kt,d\})$. The upper bound $O(k(t+\log d))$ works in one batch.
* In particular for $t\le\sqrt{d/k}$ the extra cost is $\Theta(k(t+\log d))$, even allowing adaptivity. For $t=o(d/k)$ it is possible to use $o(d)$ extra reads, so the whole-block obstruction cannot simply be applied to every choice. For large $t$ a gap remains in the adaptive bound. There is no round separation asserted.

These claims are for the first decision and for this promise only. The total price **including** the prescribed anchor is already at least $d$.

## Force or avoid a whole block

Reserve slot $(0,0)$ for an all-ones anchor. Use Walsh inner factors with free ordinary column signs. Return $+1$ to the first read of each ordinary physical column without choosing its slot yet. On the second read, including a repeat, give it the next free slot in cyclic order of the $B$ blocks, choosing its column sign to fit the first read. Thereafter answer consistently.

If more than $B(r-1)$ columns reach their second read, complete the bijection arbitrarily at that point, respecting lone replies by column signs, and continue on that table. Any final selection can contain at most $k$ of these columns. This alone gives the claimed off-support cost.

Otherwise continue the cycle at the leaf with all selected but still unassigned columns. The size of the union of selected columns and columns read twice is at most $k+\lfloor Q_{\rm out}/2\rfloor$, where $Q_{\rm out}$ counts ordinary probes outside the final support. If this sum is at most $B(r-1)$, at most $r-1\le t-1$ slots per block have been used apart from the anchor. Finish with arbitrary remaining slots, respecting any lone replies by column signs. This compatible completion puts fewer than $r$ selected sites in every block, proving the first lower bound. The argument is informative for $r\ge2$, not for the public singleton partition.

There is a different upper bound for a common word. Take any $k$ ordinary positions. For each read every $(0,y)$ and each $(e_i,0)$ for the outer label bits. By (2) of the [selector](hidden.md#read-a-bit-only-while-it-matters), the entire restricted action is fixed, since
$$
 M[(a,y),j]= M[(0,y),j] M[(a,y),j_*] M[(0,y),j_*] W_B[a,u_j].
$$
A word of raw peak at most $\lambda\sqrt k$ exists by the fair-sign tail over $d$ rows. It passes by (1) of that note since $c(\lambda\sqrt k+1)=o(1)$. This proves the one-batch probe upper bound.

Even the computation can use $\widetilde O(d+kt)$ work in the project model. Extend the known columns to a sign table by filling all others with ones. Sum the selected inputs against their observed $(0,y)$ entries within each relative label, then apply $t$ length-$B$ Walsh transforms and the anchor signs in the displayed formula. Finally add the sum of all omitted inputs at every output. The circuit and construction cost $O(kt+d\log(2d))$ including the labels and outputs. The [supplied circuit theorem](../kh-sprint-2026-12-19/h1/circuit.md) applies to sign tables and to the selected indicator, yielding exactly the peak just used.

## A lower bound even with Walsh inners

Take $M$ to be raw Walsh of order $d$ with arbitrarily permuted columns and column zero fixed as anchor. This is in the promise at every allowed $t$. Write $m=\log_2 d$ and $r=\lfloor m/4\rfloor$. There exists a reserve of at most $d/2$ nonzero labels meeting every affine subspace of codimension at most $r+1$ in at least $d^{3/4}/32$ points. To see this, independently reserve each nonzero label with probability $1/4$. Such a space has at least $d^{3/4}/2$ points. A binomial lower tail costs $\exp(-\Omega(d^{3/4}))$ per space, and at most $2^{O(m^2)}$ systems of affine binary equations suffice. The probability of exceeding $d/2$ labels tends to zero as well. Fix a successful reserve.

Suppose $Q<kr/2$. Assign every newly touched ordinary physical column a fresh nonzero label outside the reserve. When the selector returns its sites, assign the remaining chosen sites outside the reserve as well. This fits since $Q+k=o(d)$. Complete the permutation. Every reserved label is at a site outside the support which was never read.

At least $k/2$ selected columns have at most $r$ reads. In each such column the queried binary row addresses span at most $2^r$ vectors. By averaging, some row address $a$ lies outside the spans for at least $k/3$ such columns. At least $k/6$ of those have the same signed contribution at $a$ in this completion. Take
$$
                    J=\lfloor\lambda\sqrt d+1\rfloor+1
$$
of them, possible for large orders. For each, prescribe the old replies at its queried rows and the opposite contribution at $a$. These are consistent affine equations on its new Walsh label of codimension at most $r+1$. Greedily choose a distinct reserved label meeting each system, since $J=o(d^{3/4})$. Swap with the corresponding unused columns. The same transcript now has two completions with signed subtotals at $a$ differing by $2J$. One violates the necessary side of (1) in the selector note. This proves $\Omega(k\log d)$ for any common word.

## Private signs for arbitrary adaptive words

The next argument hides independent signs in packets of inner columns. We may even disclose the complete anchor block with $A_0=W_t$ and the corresponding column locations. Lose at most $t=o(k)$ selected sites there. Use no extra row signs and keep the anchor column all ones.

Fix an adaptive strategy of worst-case depth $Q>0$ beyond the anchor. We need only consider
$$
                  Q\le\min\{kt,\sqrt{kd}\}/32 .
$$
Let $r$ be the largest power of two at most $\min\{t,(d-t)/Q\}$. For each $b\ne0$ use
$$
 A_b[(u,w),(p,j)]=W_{t/r}[u,p]\ \eta_{b,p,w}\ W_r[w,j].
$$
Here $u,p<t/r$, $w,j<r$, indices start at zero, and all $\eta$ are independent free signs. This is a sign Hadamard by summing first over $j$ and then over $p$. A packet has fixed $(b,p)$ and width $r$.

On first touching any column outside the anchor block give it slot $j=0$ in a fresh packet. This is possible since there are $(d-t)/r\ge Q$ packets. Answer all reads with $\eta=1$. At the leaf assign the remaining columns arbitrarily to the remaining slots. A probe fixed just one sign in its packet. At most $2Q/r$ touched columns have more than half their packet signs fixed. Count even the reads of sites the solver did not select.

Among the remaining touched and selected columns outside the anchor block, averaging over $w$ gives one $w$ at which at least half have a free sign. In output row $a=0,u=0,w$ all these signs may be chosen independently. Every never-touched selected column outside the anchor block also has a free **column** sign. Set it after fixing the packet signs, even if its packet has a touched member. Column flips preserve the Hadamard promise and all the reads. Orient every freely chosen contribution to reinforce the fixed subtotal. The absolute response is at least
$$
                (k-t-2Q/r)/2 .
$$
This reasoning also covers empty sets of touched selected sites. For $Q=0$ just flip unobserved columns. Since $2Q/r\le4\max\{Q/t,Q^2/(d-t)\}$, the response is $\Omega(k)$, contradicting the necessary bound $\lambda\sqrt d+1=o(k)$. No prescription of the sites, product report or block identification was assumed.

## One batch after the anchor

Now all query addresses are available before answering. Suppose $Q\le\min\{d,kt\}/16$. For each queried column outside the anchor block with $q_j>0$ probes, budget an independent packet as follows.

* If $q_j>t/2$, allocate a singleton and ignore the column in the alignment count. There are at most $2Q/t$ such columns.
* Otherwise allocate the least dyadic size $r_j\ge 2q_j$, at most $t$ and at most $4q_j$.

The widths total at most $4Q\le d-t$. Pack them largest first into the $B-1$ private blocks. Consecutive placement aligns each packet to a multiple of its size since each preceding size and $t$ are multiples of that size. Use spare singletons for any leftover space. Map each queried column to the first slot of its own packet and fill out the rest with untouched columns.

Start each packet as $\operatorname{diag}(\eta)W_{r_j}$ and [merge equal sizes](mass.md#unequal-dyadic-blocks) up a binary tree via
$$
              (C,D)\longmapsto\begin{pmatrix} C&D\\ C&-D\end{pmatrix}.
$$
All merges preserve scaled orthogonality. In inner row $y$ a packet contributes its own row $y\bmod r_j$ up to known signs from the merges. Every row of a packet occurs equally often. Reply with all free signs positive. Each nonsacrificed queried column retains an independent sign at at least half the $y$ positions. Average over $y$, then align as before, using independent column flips for the untouched sites. The response is at least $(k-t-2Q/t)/2$, again impossible. This proof chooses widths from the complete schedule, which explains the restriction to one batch.

**Limit.** The adaptive bound uses one common packet size. Choosing it small enough to house every newly touched column limits the penalty on columns which receive many probes later. The two arguments do not show that one batch is strictly worse. They settle neither the optimal extra scalar depth for large $t$ nor [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

# Scatter the same word across many positions in one call

What if a reporter chooses the signs itself? Consecutive calls can change the word. Even a few erasures per digit could together hide every row needed for an exact answer. The [balanced repeated calls](fraction.md) concern fixed targets. Here **one** call has to settle every output of its own word on at least half the private tables.

Let $P(t)$ be the deterministic scalar depth of exact row sums on an arbitrary labelled dyadic sign Hadamard. Let $S(t)$ be the depth to choose signs on a prescribed half and return the whole raw product, with zero inputs off that half. For either problem let $R_{\rho,E}(n)$ denote the depth of the corresponding weak task at dyadic order $n$. Give at most one guess per output. At least fraction $\rho$ of all outputs must be within absolute error $E$, but which ones these are may be unknown. In the signed problem return one word too. For a fixed $\rho>0$ and $0<\epsilon\le1/2$, take $E=n^{1/2-\epsilon}$ or any constant.

**Theorem.** Writing $D$ for the corresponding exact depth $P$ or $S$, there are orders $n=\widetilde\Theta_\rho(t^{1/\epsilon})$ for the power tolerance, or $\widetilde\Theta_\rho(t^2)$ for constant error, with
$$
                  R_{\rho,E}(n) \ \ge\ \frac{n}{2t}\,D(t).             \tag{1}
$$
All four tasks, exact sums, exact signed half, weak sums and weak signed half, are thus equivalent as to deterministic near-linear probe feasibility. This includes ChatGPT 6.3 Pro's 99% question, even with undetected errors and power-scale tolerance. Computation between probes is free. No arithmetic decoder is asserted.

## A public layout

Let $h=\lceil64(E+1)^2/\rho^2\rceil$. Use $p$ groups each of $q$ independent order-$t$ sign Hadamards, with $p,q$ dyadic, $n=pqt$. Take
$$
                 p\ge C_\rho ht,\qquad q\ge C_\rho\log(2t).
$$
Each group $i$ has its own partition of the same $qt$ positions into $t$ classes of size $q$, labelled by $y$. We can arrange the following property simultaneously.

* Choose any $p/2$ groups and one class in each. At fewer than $\rho qt/4$ positions are there fewer than $h$ selected classes covering the position.

Indeed choose independent uniform partitions. For fixed choices and any set $U$ of $\lceil \rho qt/4\rceil$ positions, the number $X$ of selected incidences in $U$ has mean at least $\rho pq/8$. Sampling without replacement gives
$$
 \mathbb E e^{-X}\le
     \left(1-(1-e^{-1})|U|/(qt)\right)^{pq/2}
        \le \exp(-(1-e^{-1})\rho pq/8).
$$
For one class, the average product of $q$ distinct weights from the list $e^{-1_U(w)}$ is at most the $q$th power of their mean. Averaging two unequal weights preserves their sum and increases the elementary symmetric mean, so its maximum at fixed sum is attained at equal weights. Multiply over the chosen groups. If every position in $U$ has coverage below $h$, then $X\le hqt\le pq/C_\rho$. Markov gives probability $\exp(-\Omega(\rho pq))$. There are at most $2^p t^{p/2}2^{qt}$ choices in total. Sufficiently large $C_\rho$ makes the union bound less than one. A fixed successful layout may be found by exhaustive search.

## A single supplied table

For a position $w$ write $(c_i(w),y_i(w))$ for its within-class index and class label in group $i$. This is a bijection for each $i$. Let $A_{i,b}$ denote the independent tables. Use the raw sign matrix
$$
      M[(a,w),(i,b,j)]
        =W_p[a,i]W_q[c_i(w),b] A_{i,b}[y_i(w),j].                     \tag{2}
$$
Here $W_p,W_q$ are Walsh signs. For two different groups the columns are orthogonal by summing first over $a$. Within a group sum first over $c_i$ and then use the private orthogonality. Every scalar read concerns just one private table. For the signed task repeat the prescribed private half, using a public column permutation if necessary.

Fix a transcript and the public guesses, including the chosen word when appropriate. Private completions are independent choices, as every observation fixes just one private entry. Call a group bad if at least one of its private output values on **this very word** can still change. Suppose at least half the groups are bad. From each of $p/2$ bad groups choose one such value, specifying a block $b$ and row $y$, and select the class labelled $y$ in that group. Freeze every other table. Independently take a fair choice of two surviving alternatives in each selected block with differing values there.

By construction all but fewer than $\rho qt/4$ positions have at least $h$ such groups. At every such $w$ and every $a$, condition on all but $h$ contributing coins. The coordinate is a constant plus $h$ independent fair signed numbers of absolute value at least one by integer parity, even with signs chosen by the reporter. For each coordinate the chance of falling in an interval of radius $E$ is at most
$$
             (\lfloor E\rfloor+1) 2^{-h}\binom h{\lfloor h/2\rfloor}
                \le 2(E+1)/\sqrt h\le \rho/2.
$$
For instance orient the summands positively. Along a maximal chain of subsets of positive choices the sum grows by at least two each step. The expected number of hits on a uniform maximal chain is the sum over hitting subsets of $1/\binom hj$ at size $j$. This gives the stated bound. Thus the expected fraction of hits is at most $\rho/4+\rho/2<\rho$. Yet every possible outcome must succeed, a contradiction.

In each private table answer scalar probes by reducing its optimal remaining depth for the **exact local task** by at most one, possible by the decision-tree recurrence. Each block of every good group now has an exact answer. For the signed problem the restriction of the reported word works on every survivor of the block. It need not be the word a local optimal tree would have chosen. Thus at least $pq/2$ blocks have each paid $D(t)$. This proves (1).

For constant error use the least permissible dyadic widths. For power error first fix $q=\Theta_\rho(\log(2t))$, then take $n$ dyadic with $n^{2\epsilon}$ a sufficiently large constant times $q t^2$ up to rounding, so $p=n/(qt)$ works. The layouts depend on the order and the tolerances alone.

## From one private task to the other

Exact row sums give exact signed-half reports by taking all active signs positive and averaging the original and a column-signed query that reverses the complement. In the other direction pair the unknown $A$ with public Walsh in
$$
                    \begin{pmatrix} A&W_t\\ A&-W_t\end{pmatrix}.
$$
At each call to the exact signed-half task put the odd entries of a current integer vector $v$ on the private side and fill all remaining seats on the public side. Averaging the two output halves gives the exact product $Au$ for the returned private signs $u$, zero off those odd entries. Replace $v$ by $(v-u)/2$. Starting at $\mathbf1$ and collecting $\ell=\lceil\log_2(2t+1)\rceil$ products recovers $A\mathbf1$ modulo $2^\ell$ by [signed digits](align.md#one-pass), hence exactly. All products of polynomially bounded integer inputs follow by ordinary digit decomposition and column signing.

This proves the near-linear equivalence. In particular if $P(t)=\Omega(t^{1+\delta})$ on some sequence, **either** weak problem costs $\widetilde\Omega(n^{1+\epsilon\delta})$ along the corresponding enlarged orders. A lower bound of super-near-linear order on a weak problem would also obstruct [unrestricted HS](align.md). The [existing lower bound](report.md) has only a polylogarithmic overhead. Neither a faster upper bound nor an unrestricted negative resolution follows here.

## Boundary checks

If all groups have the same partition, losing one class can hide one sum from **every** group. For $q=t=2$ the classes $\{1,2\},\{3,4\}$ in one partition and $\{1,3\},\{2,4\}$ in a second illustrate the change. Selecting one from each covers three positions in every case, instead of possibly two. The proof uses much larger coverage.

The half support is important. With full support and free signs one measured row can be copied, giving its exact product in linear work. The outer construction also needs **one common word** for all the reported coordinates. Nonconstant accuracy gains such as $\sqrt n/\log n$ are outside the polynomial enlargement proved here.

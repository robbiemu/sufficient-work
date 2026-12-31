# How much a complete first reply has to say

Fix a public normalized sign Hadamard $H_0$ of dyadic order $d$. The private table is $H_s=H_0\operatorname{diag}(s)$, where $s$ is an arbitrary hidden sign word. Use the [initial flat call](marginals.md#the-physical-request), absorbing any public input signs into $H_0$. Work on a common promised bin, for example the bin containing $2\mu$. Let
$$
 G=\max(1,|f|),\qquad b=\beta\sqrt d\sim e^{-4},\qquad
 a^2=\frac{s_0}{M W_N},\qquad k_*=G^2 d a^2 .
$$
The test register is $bH_s v$. We have $k_*=\widetilde\Omega(d)$ and $k_*=o(d)$ since $G^2a^2\le25/W_N$. The following conclusions allow $\lfloor N^{3/4}\rfloor$ extra errors, or any fixed power saving in the number of errors.

* Producing a legal full word requires and suffices to use $\Theta(k_*)$ deterministic scalar probes of the original table. Even reporting just the scale and edge bits, with a promise of extendibility on the supplied table, has this probe cost. This lower bound also holds for reads of the compiled table. We give a leading constant in terms of public register multiplicities below.
* **Any one complete word is valid on a fraction at most $\exp(-\Omega(k_*))$ of the sign choices.** Equivalently the number of choices is at most $2^d\exp(-\Omega(k_*))$. The least log size of a list of words covering this family is $\Theta(k_*)$. For independent uniform signs, any legal full reply, even chosen with private randomness, contains $\Omega(k_*)$ bits of information about the signs. This part uses the test bits too.
* Even an unlimited supply of such full flat first replies cannot replace more than $o(d)$ of the $d-o(d)$ scalar probes needed for the actual flat signing task on this family, with worst-case legal answers. This includes adaptive binary comparisons, nonlinear tests of **all** flag bits, and arbitrary interleaving of raw reads.

These are statements with free computation between probes. The lower bounds are not super-near-linear. The upper bounds exploit the known template. The point is that substantial information can be compulsory in the whole response even though a [small number of aggregate comparisons](changing.md) cannot be forced to give table-specific answers.

## Matching probe bounds

An original scalar read discloses one $s_j$. With a known template the label and sign of that entry are known up to this bit. Each compiled read can be simulated by at most one original read.

For the upper bound take any fixed set of $\lceil k_*\rceil$ sites, query their signs and choose $v_j=s_j z_j/G$ on them and zero elsewhere. The packet repetitions alone suffice for length since $\|v\|^2\ge da^2$. The input and residual boxes hold. Independent fair choices of $z$ give
$$
   \Pr\{\|bH_sv\|_\infty>1\}
       \le 2d\exp(-dG^2/(2b^2\lceil k_*\rceil))=o(1)
$$
by $a^2\ln d=o(1)$. Choose such a $z$ by public search. Take the free register zero. Every unknown column acts on a zero coordinate. The test values are fixed by the transcript, and all tiny internal bits can be cleared. The resulting full word can be error free.

Conversely let $U$ be the positions unread on a transcript returning the scale and edge bits. Take one surviving table and one boxed witnessing input $v$. For every other choice of signs on $U$ there must be a witness $w$ with those bits. By [direction agreement](ratios.md#a-proof-by-comparing-two-witnesses),
$$
                  \|w-cv\|\le C\sqrt d/R,\qquad 1/5\le |c|\le4.
$$
Fix one row of $\sqrt d H_0$. Choose the unread signs first to align every term in the row applied to $v$ on $U$, then to reverse all those terms. The two raw row values on $v$ differ by $2\sum_{j\in U}|v_j|$. Each has absolute value at most $5(\sqrt d/b+Cd/R)$ since its corresponding $w$ is boxed at the test. It follows that
$$
           \|v_U\|^2\le \frac{\|v_U\|_1}G
               \le \frac5G(\sqrt d/b+Cd/R)=o(da^2).                 \tag{1}
$$
Here $1/R=o(a^2)$. Since $\|v\|^2=\Omega(da^2)$ and $|v_j|\le1/G$, at least $\Omega(k_*)$ signs were read. This holds at every successful leaf, not just on average. The proof uses extendibility on every completion. It does not require a common hidden $v$ or common test flags.

### Accounting for the leading constant

For a layout with the same halving and copy multiplicity at every position of each register and equal multiplicities on the two signs of each edge measurement, sum the squared lengths of all main registers including their copies and halving chains. This has the form
$$
                       Q\|v\|^2+Q_0\|z_0\|^2 ,
$$
where $z_0$ is the free $M$-vector and $Q,Q_0$ are public. In fact the two sign measurements together have squared norm $(1+\lambda^2)\|x\|^2/2$ on the repeated packet $x$, since the shift is a permutation. Scales, repetitions and $fI$ are scalar norm multipliers, and $\|bH_s v\|^2=b^2\|v\|^2$. The [copy estimates](../hs-flags/clipping.md#how-large-a-subtotal-suffices) give $Q=\Theta(P)$, $Q_0\le12$. Here $G^2=O(M/s_0)=O(P)$ and $D_0\le P$. Subsequent internal entries together have squared norm at most one.

Put $L=(P s_0/W_N-Q_0M)/Q=\Theta(da^2)$, using $P\ge1024W_*M/s_0$. The upper construction works with $\lceil G^2 L\rceil$ signs by setting the free vector to all ones. The same tail estimate holds with $L$ in place of $da^2$. Conversely $\|v\|^2\ge L-1/Q$, so (1) gives at least $(1-o(1))G^2 L$ reads. Thus the leading expression is $G^2 L$ for this symmetric layout, including for the reduced scale and edge output. No assumption about uniform measurement multiplicities is needed for the order bounds beyond the specified packet estimates.

## A fixed word covers exponentially few choices

Fix a word with at least one compatible table and take any witnessing $v$ for that table. Write $\sigma=\|v\|/\sqrt d=\Omega(a)$. For each candidate $s$ define $Y=H_sv/\sigma$. Use one test bit per row on the halving chain at a common depth $j$ with
$$
                 b\sigma/128\le 2^j\tau\le b\sigma/64 .
$$
Such a depth exists since $\tau\ll b\sigma$, the thresholds double, and the chains go below threshold even on unit main entries. The depth is chosen for the proof using the fixed reference witness, before varying $s$. Let $C$ be the set of rows where this bit in the word is clear and $D$ its complement.

If $s$ is compatible, take its witness $w=cv+e$ as in (1)'s argument. Outside a set of at most the error allowance plus
$$
          1024^2\|e\|^2/\sigma^2=O(d/(R^2a^2))=o(d)
$$
rows, the designated test bit is honest and $|(H_s e)_i|\le\sigma/1024$. Consequently
$$
              |Y_i|\le1/4\quad (i\in C),\qquad
              |Y_i|\ge1/1024\quad (i\in D)                          \tag{2}
$$
on those rows. Indeed an honest clear requires $|(H_s w)_i|<\sigma/32$ or at most that upper bound, and an honest set requires $|(H_s w)_i|>\sigma/128$. Use $1/5\le|c|\le4$.

Let $F(s)$ be the average over the $d$ rows of the distance from $Y_i$ to its allowed closed set in (2), capped at one. Then $F(s)=o(1)$ uniformly on compatible signs. Yet for uniform independent signs,
$$
                             \mathbb E F(s)\ge c_1>0
$$
for some absolute constant eventually. Each marginal $Y_i$ is a normalized sum of independent signs with coefficient peak at most $1/(G\|v\|)=o(1)$. For each of the two capped distances take a fixed nonnegative smooth minorant of positive normal mean supported on an open interval where the distance is positive. Replacing the signs one at a time by standard normals changes its expectation by at most a constant times the sum of cubes of the absolute coefficients, by Taylor expansion through degree two with bounded third derivative. This sum tends to zero since the squared coefficients sum to one. No independence across rows is required.

Let $\mathcal S$ be the set of compatible sign words. By orthogonality, the Lipschitz estimate for distance and Cauchy–Schwarz,
$$
           |F(s)-F(t)|\le
              \frac{2}{\|v\|}\left(\sum_{j:s_j\ne t_j}v_j^2\right)^{1/2}.
$$
Use the **weighted Hamming distance** $D(s)=\min_{t\in\mathcal S}\sum_{j:s_j\ne t_j}v_j^2$.
Thus $\mathbb E D(s)\ge c_2\|v\|^2$ by Jensen for some $c_2>0$. Flipping sign $j$ changes $D$ by at most $v_j^2$. Exposing independent signs and using the bounded-differences lower tail gives
$$
 \Pr(\mathcal S)\le
     \exp\left(-2c_2^2\frac{\|v\|^4}{\sum_j v_j^4}\right)
       \le\exp(-2c_2^2G^2\|v\|^2)=\exp(-\Omega(k_*)).
$$
Using ordinary unweighted distance would lose a density factor on sparse witnesses.

The list lower bound follows by a union bound. The upper construction has at most $2^{\lceil k_*\rceil}$ outputs, fixing the public search. For any random legal reply the conditional distribution of the signs given a word has entropy at most the log of its support size. This proves the information statement, sharp in order by the same construction.

## Why this still falls short of signing

For the original flat mask task on this family, if $l$ signs are unread at a scalar leaf then they can align with one fixed row and the returned mask or reverse all their contributions. The raw peak in one of those cases is at least $l$. Thus at least $d-\sqrt{2d\ln(4d)}$ signs must be determined by reads alone.

Now give that algorithm even complete answers on every common promised initial flat trial at this width with the specified packet sizes. All of these can be simulated from the **same** $o(d)$ original signs. Indeed $\lceil k_*\rceil\le1+25d/W_N$ for each call. Read a fixed prefix of this maximum length across the calls, using $W_N\ge100\ln d$. The upper construction can reuse it no matter which public input signs, layouts of the packet or promised bins the algorithm requests. It need only exhibit one legal reply each time. The simulation works for a deterministic task with worst-case correctness on legal replies, and free public computation. Hence even with this access, at least $d-o(d)$ further raw reads are necessary for flat signing.

A solver that changes its later requests to **different states or constrained slices** has more freedom. This argument only removes first flat trials on the column-sign family. It does not address the arithmetic cost of generating any of these words on unrestricted supplied tables.

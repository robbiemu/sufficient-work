# When does one move work on every completion?

A feasible move can cost less than choosing a best move, even after paying for the entire history. We test this on a **singleton version** of the [relative walk](../hs-lift/quotient.md#scores-of-the-relative-walk). The score, the peak target and the exit argument are unchanged. The direction list, step size and allowance are specified below.

* At order 16 one game has optimal cost **two**, with both reads outside the input support. Greedy minimization of the larger child value takes ten with the stated tie order. A best move costs four and a final mask costs six.
* On **all** completions after a specified $d(1+\log_2 d)$-read history, one family has optimal further cost $\Theta(d^\alpha/\sqrt{\log d})$, with $0.975<\alpha<0.977$. A best move and a final mask each need $\Omega(d)$ more. Another family has linear cost even for one feasible move.

These are deterministic adaptive scalar depths with free computation. They concern a particular point in a walk. They do not force an [HS algorithm](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) to visit that point. In particular this is **not** the asymptotic partition scheme or the comparison oracle of the [fixed-weight reduction](../hs-lift/smooth.md#two-uses-in-the-walk).

## The complete choice at a step

Write $A$ for a raw sign Hadamard, $u_i$ for normalized inputs, $\lambda=\sqrt{2\ln(4md)}$ and $t_{ij}=\tanh(\lambda u_{ij})$, replaced by zero at $|\lambda u_{ij}|\ge2$. Use
$$
 \gamma=1/16,\quad h=\gamma/\sqrt d,\quad b=h^2/8,\quad
 L=\lceil\ln(128d^2)\rceil,\quad T=128L/h^2,\quad \epsilon=1/(10T).
$$
At $s\in(-1,1)^d$ put $\delta_j=1-s_j^2$, $\phi(x)=\sqrt{1-x^2}$ and
$$
 F_A(s)=\frac1{2md}\sum_{i,p,\sigma=\pm1}\prod_j(1+\sigma A_{pj}t_{ij}s_j),
 \qquad J_n(s)=\frac{(1-b)^{-n}}{10d}\sum_j\phi(s_j).
$$
The sum ranges over every input and row and both orientations. Start at $s=0$. Each round offers **all** $2d$ proposals $a=s\pm\gamma\delta_j e_j$. A read is one physical entry, anywhere. On the full surviving family $\mathcal C$ define
$$
 \Delta_A(a)=F_A(a)-F_A(s)+J_{n+1}(a)-J_n(s),\qquad
 V(\mathcal C)=\min_a\max_{A\in\mathcal C}\Delta_A(a).
$$
Stop at $V\le\epsilon$. Greedy chooses a nonconstant read minimizing the larger child $V$, with row-major ties. The exact depth is zero at a stop and otherwise one plus the minimum over reads of the larger child depth. A **best** stop instead requires a common proposal within $\epsilon$ of each table's own minimum. A **mask** stop requires one common sign mask at the sharp peak $\lambda$, independent of the walk state.

**Directions and progress.** The public directions $\sqrt d\,e_j$ cost zero probes. The loose peak holds even at factor one for any singleton restriction. Its weighted square excess vanishes row by row, including with any one site removed. Averaging the outer products of the directions gives the identity, so the affine quadratic excess vanishes as well. No hidden promise from a direction solver is used.

Both orientations remain interior. The two values of $F$ average exactly to $F_A(s)$ by multilinearity. On each moving segment $1-x^2\le(1+2\gamma)\delta_j$, hence $\phi''(x)\le-1/(2\delta_j^{3/2})$. Averaging the two orientations reduces the moving term by at least $\gamma^2\phi(s_j)/4$. Averaging also over $j$ more than covers the inflation of $J$. Thus on each table some proposal has $\Delta\le0$, and full reads always suffice to continue. Any sequence of accepted steps keeps the score at most $1.1+T\epsilon=1.2$. Each product multiplier is at most $1+2\gamma$ since $\delta_j/(1-|s_j|)\le2$. The survival multiplier is at most $\sqrt{1+2\gamma}/(1-b)$, so proposals stay below two.

At time $T$, $\max\delta_j\le(12d)^2e^{-32L}$. Rounding to signs multiplies each product by at most $\exp(e^4 d\max\delta_j)<1.01$ by the log derivative bound. All final products are therefore below $4md$. The [same exponential inequality](../hs-lift/quotient.md#spending-the-directions) gives the sharp peak. This verifies the spending rule through exit. It uses $\Theta(d\log d)$ rounds and says nothing about a fast charged implementation.

## A common history

Let $d=2^r$, index rows by $x\in\{0,1\}^r$ and write $\chi_S(x)=(-1)^{\sum_{i\in S}x_i}$. The **anchors** are $r+1$ columns, the constant character and the $r$ singleton characters, possibly with column signs. Raise these and every bank-zero site in cyclic sweeps, always taking the positive orientation. Each raised site follows
$$
 x_0=0,\qquad x_{\ell+1}=x_\ell+\gamma(1-x_\ell^2).
$$
Every nonconstant monomial surviving the orientation average would require a nonempty even set of anchors with empty symmetric difference. There is none. Hence $F=1$ throughout the prefix and on both new orientations at any raised site, for all completions. If $P=\sum_j\phi(s_j)$, the survival increment for a change $z\to z'$ is exactly
$$
 \frac{(1-b)^{-(n+1)}}{10d}\,[\phi(z')-\phi(z)+bP].                    \tag{1}
$$
During each sweep $P$ is largest at its start. In the examples below the whole prefix has negative increments. At the test step even the positive orientation at a raised site costs **more** than $\epsilon$. The reverse costs still more. Write $v_0$ for that common positive-orientation increment and $v_1$ for the survival increment at an unraised site.

## Exhaustive games at order 16

Run from the repository root with standard-library Python and assertions enabled.

~~~sh
python3 -B artifacts/hs-safe/steps.py
~~~

The [replay](steps.py) encloses $x_\ell,\phi(x_\ell)$ on a $10^{-20}$ grid by monotonicity and integer square roots. It bounds the inflation factor in (1) between one and $1/(1-(n+1)b)$ here. With five raised sites take 90 sweeps, $n=450$ and $21<10^9v_0<22$. With nine take 97 sweeps, $n=873$ and $36<10^9v_0<37$. In both cases $10^9\epsilon<18$, $-1/50000<v_1<0$ and $x_\ell>0.99$.

### All completions after 80 entries

Read the five anchor columns in full and take the unsigned Walsh answers. Use one flat input. For an unraised column $c$, put $t=\tanh(\lambda/4)$ and $\beta=t x_{90}$. A proposed change at $c$ has
$$
 \Delta=v_1\pm\gamma t\beta^3\,[c(0)-(1-\beta^2)\widehat c([4])],
 \qquad \widehat c(S)=\tfrac1{16}\sum_x c(x)\chi_S(x).
$$
Indeed the coefficients on pairs and triples are $\beta^3$ and the coefficient on the four-set is $\beta^5$. The constant and singleton Fourier coefficients vanish by orthogonality. By inversion the bracket has sign $c(0)$ and magnitude at least $\beta^2$. One read at row zero therefore gives a best orientation **at that site**, hence a feasible move. Before reading, both signs of every unraised column are possible. Since $\gamma t\beta^5>0.0009$ and the raised moves fail, **one is optimal**. The replay checks all 222 possible sign columns orthogonal to the anchors, without assuming each extends. It also checks a completion obtained by flipping rows $0,\ldots,3$ in columns $3,7,11,15$ of Walsh. Four distinct columns have product sum eight there, impossible on Walsh even up to signed row and column permutations.

For a final mask at least three further reads are necessary. On the signed Walsh subfamily the anchor signs of the mask determine one row aligning all five up to global sign. All unqueried columns can reinforce that row. Even with two mismatches the raw magnitude is at least 12, above $4\lambda$.

### A public code and zero-weight reads

Now start with a different **promise** and no paid observations. In physical order $0,\ldots,15$ give the columns the following Walsh labels as bit masks.

~~~text
3  5  6  9  10  12  15  0  1  2  4  8  7  11  13  14
~~~

Multiply the columns by signs $(-1)^{h_j}$. All $2^{12}$ words on the first twelve positions occur. The remaining bits are
$$
 h_{12}=h_8+h_9+h_{10},\qquad h_{13}=h_6+h_7+h_{11},\qquad
 h_{14}=h_{15}=0
$$
over $\mathbb F_2$. A read in any row of column $j$ reveals $h_j$. The flat input has twelve ones followed by four zeros. The double input changes position zero to two. The paired bank uses the flat input and a second copy with position six negated. Raise anchors $7,\ldots,11$ and zeros $12,\ldots,15$. The following costs include the prefix and directions, both free under this promise.

|Bank|Optimal $V$ stop|Greedy $V$|Best|Mask|Optimal $V$ with active reads only|
|---|---:|---:|---:|---:|---:|
|Flat|2|10|4|6|4|
|Double|2|10|4|2|4|
|Paired|0|0|4|4|0|

**Why these moves differ.** Each unraised $j$ closes exactly one even relation $G_j$ with the anchors. Include $j$, the constant and the singleton bits of its label. For $j<6$ the size is four and for $j=6$ it is six. With $t$ the coefficient of a unit entry and $x=x_{97}$,
$$
 \Delta=v_1\pm(-1)^{\sum_{k\in G_j}h_k} M_j,\qquad
 M_j=\gamma\, t_j(tx)^{|G_j|-1}.
$$
Here $t_j=t$ except at the double entry where it is $2t/(1+t^2)$. In the paired bank replace $M_6$ by zero by cancellation. These are the full product expansions. No higher terms are discarded.

The unit arguments lie between $0.7$ and one, so $1/2<t<4/5$. Even the doubled argument stays below two. Every positive $M_j$ exceeds $0.0009$. The four-site magnitude exceeds the six-site one by at least $1-t^2$ times the former, and doubling multiplies a four-site magnitude by $2/(1+t^2)$. All distinct ranks are separated by more than $\epsilon$. Thus a best move requires a known parity at a maximum-magnitude site. For a feasible move **any** known parity suffices, as does the cancellation at site six.

For example, $h_{12}+h_{13}$ gives precisely the six-site parity. Neither read touches the support. After both answers, opposite preferences at site zero still occur. The two orientations there have gap $2M_0$ and neither is common. A third proposal, at site six, works. The replay finds only 12 and 13 optimal as first reads in the single-input games, each followed by the other. With active reads alone the unknown bits are independent, so the shortest recoverable relation takes four.

Until some parity is known, each uncertain orientation has worst increment $v_1+M_j>v_0$. Thus **every nonterminal $V$ equals $v_0$**. The one-read objective ties whenever all candidate splits leave a nonterminal child. With the stated order greedy reads $0,\ldots,9$, recovering the relation at site zero on the tenth read. This is a tie failure. Other tie orders can attain two.

**Exact computation.** Track the set of known bits, closing each four-bit dependency when three are known. This gives 9,216 closed states. A parity is known precisely when adding some combination of the two dependencies puts its support inside the known set. The replay computes the optimum and follows greedy at each state. A translation of hidden signs matches the two children of a read, changing only the required orientations and mask translation. Thus both have identical values and depths. All 32 proposals are represented, including both orientations at all nine raised positions.

For the [direct mask rule](../hs-lift/learning.md#promises-and-exact-labels), enumerate the bad active words on the unsigned template. The integer cutoffs are $9,11,10$ respectively, using an enclosure of $\ln2$ by the series for $2\operatorname{atanh}(1/3)$. There are $416,32,64$ bad words. The possible hidden signs form a coset of the kernel of the known linear observations. A mask can translate this coset to any other. A common mask therefore exists exactly when projecting the bad words onto the observations misses at least one attainable pattern. The replay tests this separately at every state.

## Growing order with unrestricted completions

Read the $r+1$ anchors in full, receiving unsigned Walsh columns in their usual positions. All other columns remain unrestricted subject to the Hadamard promise. Take 85 sweeps on the anchors, so $n=85(r+1)$ and write $s_*=x_{85}>0.9999$. The replay checks
$$
 \phi(x_i)-\phi(x_{i+1})>\gamma^2/8 \quad(0\le i<85),\qquad
 \phi(x_{85})-\phi(x_{86})<\gamma^2/8.
$$
Since $bP\le\gamma^2/8$ and $P/d\to1$, (1) gives negative increments throughout the prefix and $v_0=\Theta(1/d)>\epsilon$ at the test for large $d$. Also $v_1=-\Theta(1/d)$ since $1-\phi(\gamma)>\gamma^2/8$.

**Parameters.** Choose $k=3$ or $7$. Let $p\in(0,1/2)$ be the unique root of
$$
 (1-p)^k+p^k=1/2,\qquad \beta=1-2p.
$$
Use one positive unit input. Set each anchor to $u_*=\operatorname{atanh}(\beta/s_*)/\lambda$ and give all remaining sites equal magnitude $u$ to complete the norm. Indeed $(r+1)u_*^2\to\operatorname{atanh}(\beta/s_*)^2/(2\ln2)<1$. The replay brackets $p$ in $(0.211,0.212)$ or $(0.09427,0.09428)$ and checks $\operatorname{atanh}(\beta/s_*)<1.15$. There is no truncation and $t=\tanh(\lambda u)=\Theta(\sqrt{r/d})$.

Write $\mu_p$ for independent row bits of bias $p$ towards one. For any unraised column $c$, the two orientations cost
$$
 v_1\pm\gamma t R(c),\qquad
 R(c)=(1-p)\mathbb E_{\mu_p}c-p\mathbb E_{\mu_{1-p}}c.                 \tag{2}
$$
This follows by expanding the two orientations in $F$. The constant anchor supplies the factors $1\pm\beta$, and the remaining anchor products divided by $d$ are the two row laws. Choose an orientation making the signed $R(c)$ at most
$$
 \tau=(\epsilon-v_1)/(\gamma t)=\Theta(1/\sqrt{rd}).
$$

Let $H(a)$ be binary entropy and $D(a\Vert p)$ binary relative entropy in bits. **For $k=3$ the exact optimal depth in order of growth is $\Theta(d)$. For $k=7$ let $p<a<1/2$ solve $D(a\Vert p)=1/2$. The depth is**
$$
                    \Theta\big(d^{H(a)}/\sqrt r\big).                 \tag{3}
$$
For $k=3$, $D(1/2\Vert p)<1/2$, while for $k=7$ it is greater. In the latter case $0.408<a<0.409$ and $0.975<H(a)<0.977$. The replay checks the brackets by raising the rational endpoint inequalities to integer powers.

### Upper bounds

One complete column always suffices by (2). For $k=7$ read one column only in the two Hamming balls about the constant strings of radius $\lfloor ar\rfloor+C$ for a sufficiently large fixed integer $C$. Keep the orientation with nonpositive signed partial sum. The unobserved absolute contribution is at most $\Pr[\operatorname{Bin}(r,p)>\lfloor ar\rfloor+C]$ by reflection. At $\lfloor ar\rfloor$ the mass is $\Theta(2^{-r/2}/\sqrt r)$ by Stirling's formula. Successive ratios from there are eventually at most a fixed number strictly between $p(1-a)/((1-p)a)$ and one. Hence the tail is below $\tau$ by choosing $C$ large. Each ball has size $\Theta(2^{rH(a)}/\sqrt r)$ by Stirling and the geometric decrease inwards. This works for every completion.

### Lower bounds against every proposal

Split row bits into two bits $y$ and $M=r-2$ bits $v$. Begin with Walsh. Multiply **all** columns having both first label bits set by the same arbitrary sign function $\xi(v)$. These columns remain mutually orthogonal. Their character on $y$ is distinct from every column outside the block, so cross terms still vanish. All anchors are unchanged. Unraised columns may also be permuted arbitrarily.

Answer reads assigning each newly touched unraised column a distinct label in this block whose next $k+1$ bits are zero. There are $d/2^{k+3}$ such labels. Use the initial function $g(v)=+1$ when the first $k$ bits of $v$ are all equal and $-1$ otherwise. For any assigned label write the column as $\chi_{\{1,2\}}(y)\xi(v)\chi_S(v)$, with $S$ avoiding the reserved $k+1$ bits. By (2)
$$
 R=\beta^2\sum_v B(v)\xi(v)\chi_S(v),\qquad
 B(v)=(1-p)p^{|v|}(1-p)^{M-|v|}-p(1-p)^{|v|}p^{M-|v|}.                \tag{4}
$$
Initially $R=0$ exactly because $g$ has expectation zero under **both** laws and is independent of $\chi_S$. Assignment can be lazy since a permutation extends every injection. If the proposed unraised site is untouched, assign it a fresh such label too. The budgets below leave enough labels.

Each read beyond the anchors fixes at most one group $v$. Changing $\xi$ on untouched groups preserves the entire transcript. For each fixed string on the last $M-k-1$ bits consider two extensions on the reserved bits,
$$
              0^k1,\qquad 10^{k-1}0.
$$
They have the same weight, opposite $g$ and identical $\chi_S$. At weight $w\le M/2$,
$$
 B(v)\ge \beta p^w(1-p)^{M-w}>0.
$$
Consequently one may drive $R$ in **either** direction from zero by flipping just the untouched groups of one sign, each contributing $2\beta^2 B(v)$ in magnitude.

* For $k=3$ take all such pairs with $w\le M/2$. There are $\Omega(d)$ of each sign by binomial symmetry. Even after a sufficiently small constant times $d$ reads, enough labels and $\Omega(d)$ groups of each sign remain. The available change is at least a constant times $d[p(1-p)]^{M/2}=\Theta(d^{-D(1/2\Vert p)})$, which exceeds $\tau$ eventually.
* For $k=7$ take weight $w=\lfloor aM\rfloor-C$ for a sufficiently large fixed integer $C$. The number of groups of each sign is $\binom{M-k-1}{w-1}=\Theta_C(2^{rH(a)}/\sqrt r)$. After fewer reads than half this number, at least half remain for each sign. The ratio of that binomial coefficient to $\binom Mw$ tends to $a(1-a)^k>0$ for every fixed $C$. Thus the available change is bounded below by a fixed positive multiple of the $\operatorname{Bin}(M,p)$ mass at $w$. At $\lfloor aM\rfloor$ this mass is $\Theta(1/\sqrt{rd})$. Each step backwards for fixed $C$ multiplies it asymptotically by $a(1-p)/(p(1-a))>1$. Choose $C$ first to exceed the constant in $\tau$, then take $d$ large. This proves (3).

In each case **every** unraised proposal fails on a completion, possibly a different one for each proposal. Equation (1) already excluded all raised proposals. No conclusion uses the table remaining in this constructed subfamily after the next read.

### What the other stops and the greedy order cost

**Best step.** The same lazy assignment with $\xi=g$ keeps $R=0$ on all touched sites and on any one proposed unraised site for fewer than $d/2^{k+3}-1$ reads. Leave a different site with a two-bit character outside the block, for instance $\chi_{\{1,3\}}$. Its $R=\beta^3$ gives an improvement $\gamma t\beta^3\gg\epsilon$ over those sites. Raised moves are worse. This gives a linear lower bound even allowing the best-step tolerance.

**Mask.** Any unqueried column can be independently negated. For any fixed mask, align all those columns on one row with the sum already there. At most $\lambda/u=O(\sqrt{d\log d})$ equal-weight sites can remain untouched, giving $d-O(\sqrt{d\log d})$ necessary further reads.

**Greedy.** Row-major ties can cost $\Omega(d\log d)$ further probes. Follow unsigned Walsh answers in ordinary integer row order, least significant bit first. While only rows below $2^{\lfloor r/10\rfloor}$ have been queried, even one extra arbitrary read leaves $V=v_0$ on the Walsh-answer branch. Indeed for each unraised label choose any two set bits as the distinguished pair in (4), now without reserved bits. The touched groups have total probability at most
$$
          (2^{\lfloor r/10\rfloor}+1)(1-p)^{r-2}=o(1)
$$
under either law. Keep $\xi=1$ there and set $\xi=\pm\chi_S$ elsewhere. These compatible completions give $R=\pm\beta^3+o(1)$. Thus every unraised choice has worst cost above $v_0$. The public raised choice caps $V$ at $v_0$ in both children of any read, so all nonconstant reads tie.

For each $0\le i<\lfloor r/10\rfloor$ consider row $2^i$. Pair labels differing just in bit $i$, omitting pairs containing an anchor. Swapping within any pair preserves every earlier row and changes both entries at this row. Before passing it, greedy must read at least one entry of each of at least $d/2-(r+1)$ pairs. This proves the stated cost on one path, even skipping every implied entry.

The separation depends on the spending rule and the tie order. The public raised move makes the one-read value constant long before any step is affordable. Can a rule that instead estimates the number of reads to certify **one** orientation exploit the two biased row laws without having to identify the anchor structure in advance?

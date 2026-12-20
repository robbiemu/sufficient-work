# Candidate rows can fool adaptive panels of exact completions

This addresses H1 on a single all-ones bank row. Let $G=\mathbb F_2^k$, $d=2^k$, $\lambda=\sqrt{2\ln(4d)}$. Answer any adaptive sequence of at most $dL$ sign probes, $L\ge1$, by the Walsh table $A[x,y]=(-1)^{x\cdot y}$. Denote the addresses by $P$ and the returned mask by $s$. Suppose $\|As\|_\infty\le\lambda\sqrt d$, since otherwise the true table already violates the bound.

Consider the following restricted way to justify the mask. An adversary first supplies a target row index $t$ and an **entire sign row** $w$ at $t$, agreeing with all its probes and with $|w\cdot s|>\lambda\sqrt d$. A verifier can use the whole original transcript, the mask, the target and all previous answers to choose a panel of physical row indices. The adversary supplies the entire candidate rows on this panel. Additional panels may be chosen adaptively. At every prefix require an **actual dephased sign Hadamard** realizing $w$ and all supplied rows, with every probe in those rows correct. A row once supplied must stay unchanged. The verifier seeks a contradiction. The unsupplied rows of the witnessing Hadamard need not agree with their probes.

Take $f$ and $h$ to be the least powers of two at least $\max(64\lambda^2,2^{20}L)$ and $2^{17}L k^2$ respectively. For $r\ge1$ panels of total size at most $p$, if
$$
 (p+1) f h^r\le d/128,                                                   \tag{1}
$$
the adversary has a winning strategy. The same violating $w$ works through the entire game. In fact at step $i$ a witness can agree with Walsh outside an affine row flat of size $f h^i$. The previous flat of size $f h^{i-1}$ can be supplied in full for free, with all its probes correct. For $L=\mathrm{polylog}(d)$, any fixed $0<\epsilon<1$ permits $p=\lfloor d^{1-\epsilon}\rfloor$ and $r=\Omega_\epsilon(\log d/\log\log d)$ with constants depending on the polylogarithmic bound. One panel permits $d/\mathrm{polylog}(d)$ rows chosen **after seeing the whole violating row**.

The [earlier game](robust.md) keeps the original Walsh rows on a prescribed panel. Here one may choose several panels after seeing the violating row, but the witness supplies the rows. The games are incomparable. In fact if the verifier could demand the original rows after seeing $w$, one row would suffice. Since $s$ passes Walsh, $w$ cannot be a signed Walsh row. Some Walsh row other than $t$ has nonzero inner product with $w$ by expansion in the Walsh basis. Requiring it would contradict orthogonality. It does not lower-bound unrestricted selection. Joint use of the omitted probes could exclude every proposed witness, and the original selector itself can use any number of probe batches.

## A paired load estimate

Take a uniform full flag of linear subspaces $V\le G$ and an independent uniform $t\in G$. For each $V$ and each column coset $D$ of $V^\perp$, count the distinct physical columns touched by probes in $(t+V)\times D$. With probability at least $1-1/1024$ every count, at every dimension, is at most $2^{15} L k^2$.

The merging argument uses the exponential bin potential of [Jaber, Kumar and Zuckerman, *Linear Hashing Is Optimal*, Section 1.3](https://arxiv.org/pdf/2505.14061). Here the selected row flat changes in tandem with the column partition, and a physical column can have many probes. The following correction charges repeats linearly.

Generate the flag from large to small row flats. Start with $F=G$ and singleton column bins. At $F=t+V$, choose $u$ uniformly among the nonzero elements of $G/V^\perp$ and merge column bins paired by translation by $u$. Split $F$ into two equal halves by its dot product with a representative of $u$, and retain one by a fair coin. The direction becomes $V\cap u^\perp$. Equivalently one may generate a uniform flag and take all affine flats through a uniform independent $t$, revealing only its current coset. In particular the retained half is uniform even after choosing $u$.

For a set $T$ of probes let $m$ count its distinct columns and $e=|T|-m$. Use
$$
 \psi(T)=\exp(\delta m)(1+\delta e),\qquad \delta=2^{-14}/(kL).
$$
On merging two probe sets on disjoint columns, the new value is at most the product of the old values. On splitting $T$ into disjoint probe sets $B,C$, one has
$$
 \psi(B)+\psi(C)\le\psi(T)+1.
$$
Indeed, if $B,C$ have $a,b$ columns with overlap $z$, the repeat count increases on union by $z$. Terms for repeats already present can only grow. For the rest use
$$
 e^{\delta a}+e^{\delta b}\le e^{\delta(a+b-z)}+e^{\delta z}
 \le e^{\delta(a+b-z)}(1+\delta z)+1
$$
by $(e^{\delta(a-z)}-1)(e^{\delta(b-z)}-1)\ge0$ and $1-e^{-\delta z}\le\delta z$.

Let $X$ be the mean of $\psi$ over all current column bins, counting only probes on current rows, minus one. In one step the expected value after the row split, for one merged bin, is at most half of one plus half of the product of the values before merging. Averaging over bins and $u$ makes the pair two uniformly sampled distinct bins. Their mean product is at most the square of the mean. Hence
$$
 \mathbb E[X'\mid\text{past}]\le X+X^2/2.
$$
Initially $X\le4\delta L$ even with a fully observed column, since every nonempty bin has just one distinct column. Stop at the first $X\ge1/k$ or after $k$ steps. The expected stopped value is at most $(1+1/(2k))^k 4\delta L$, so crossing has probability at most $4e^{1/2}k\delta L<1/1024$. Off this event each bin has $e^{\delta m}\le 2d$, giving the stated bound.

## Choosing the violating target

Use the flat $F_0=t+V$ of size $f$ from the random flag. Write $D$ for the $f$ column cosets of $V^\perp$, $a=d/f$, and
$$
 X_D=\sum_{y\in D}s_y A[t,y],\qquad Z=\sum_D|X_D|.
$$
The calculation in robust.md gives $\mathbb E\sum_D X_D^2=d$, $\mathbb E Z^2\le fd$ and $\mathbb E Z\ge\sqrt{fd}/\sqrt{3+\lambda^2/f}$. Briefly, at a uniform coset the second moment is $a$, and the fourth is at most $3a^2+(a/d)^3\lambda^2d^2$. Averaging the character over $t$ leaves quadruples summing to zero. Repeated points contribute $3a^2-2a$, and an ordered quadruple of distinct points summing to zero is contained with probability $a(a-1)(a-2)/(d(d-1)(d-2))$. Its first three points determine the fourth. Their global signed sum is at most $d^{-1}\sum_x (As)_x^4\le\lambda^2d^2$. Interpolating the first, second and fourth moments gives the claim.

Thus $Z\ge 3\sqrt{fd}/8$ has probability at least $(0.57-3/8)^2$ by Cauchy. The events $\sum_D X_D^2>128d$ and more than $128L$ probes on $t$ each have probability at most $1/128$. On success keep the original sign on the coset of zero and all cosets probed at $t$. Multiply $A[t,y]$ by a common sign $\tau_D$ within each other coset to align the free sums with the retained total. This gives
$$
 |w\cdot s|\ge Z-\sqrt{(128L+1)128d}>\lambda\sqrt d
$$
by the choice of $f$. In coordinates $v\in V$ and dual column labels $c$ for $D$, the quotient table $C_0[v,c]=(-1)^{v\cdot c}\tau_D$ is Hadamard with positive column zero. Multiplying its row $v=0$ by $A[t,y]$ on physical columns gives $w$. Initially only this row of $F_0$ is committed.

## Enlarging a partially committed flat

Inside any current $F=t+V$ of size $n$, use a quotient sign Hadamard $C$ of order $n$ with positive column zero. Its physical rows are $A[t,y] C[v,c]$, where the row is $t+v$ and $c$ is the restriction of $y$ to $V$ as a functional. With the rest Walsh this is a sign Hadamard. The quotient labels have equal multiplicity, and any outside row has a nontrivial product character on each column coset. Assume $0\notin F$. Some subset $E$ of the rows in $F$ is already committed with all probes correct.

Enlarge to a flat $R=t+V'$ of size $nh$, $V\le V'$, still avoiding row zero. Split $V'=V\oplus D'$ and use coordinates $(v,b)$ with $b\in D'$, and dual column labels $(c,j)$. The old flat is $b=0$. For each $c$ mark the labels $j$ occurring in any probe of the old flat at that $c$, and mark $j=0$ at $c=0$. The paired load bound gives at most $2^{15}L k^2+1\le h/2$ marks per $c$. Choose a sign Hadamard $G_c$ of order $h$ with row zero all positive and row one positive on all marks. A column permutation of Walsh suffices. At $c=0$ make the whole column zero positive by row signs, which preserve the first two rows since $j=0$ was marked.

Put $F_0'=C$ and let all $F_b'$ for $b\ne0$ be the order-$n$ Walsh table. Use the quotient
$$
 \Gamma[(v,b),(c,j)]=F_b'[v,c]G_c[b,j].
$$
Columns with different $c$ are orthogonal by summing over $v$ first, and those at fixed $c$ by $G_c$. For every uncommitted old row $t+v$ swap the two quotient rows $(v,0)$ and $(v,1)$. Here one denotes a fixed nonzero index in $D'$. Multiply by $A[t,y]$ on physical columns as above. Every committed row stays exactly as it was. Every other old row now agrees with Walsh at every probe because the second row of $G_c$ is positive on its marks. Thus all of $F$ can be committed. The quotient has positive column zero, so the table remains dephased. Only rows of $R$ could have changed.

## Adaptive panels

Use the nested flats $F_i$ of sizes $f h^i$ in the random flag. Reveal them in increasing order, starting with $t,F_0,w$. All choices within a known flat use fixed tie rules independent of the unseen larger flats. At step $i$ the verifier chooses its panel. Use $R=F_i$ to commit $F_{i-1}$ by the enlargement above. Insist that every newly requested row outside $F_{i-1}$ stays outside $F_r$ and supply it as Walsh. Consequently all previously supplied outside rows are safe at every subsequent stage. The verifier may also see the new flat and the tentative quotient after each step.

For a fixed deterministic verifier the chance that a requested outside row lies in $F_r$, conditional on the current revealed prefix, is $(|F_r|-|F_{i-1}|)/(d-|F_{i-1}|)\le |F_r|/d$ by symmetry. Count such failures after the process, without conditioning earlier choices on their absence. The same bound holds unconditionally for row zero. If a construction fails during the process use arbitrary dummy answers thereafter, chosen only from the revealed prefix. By (1) the union of these failures costs at most $1/128$. Including the two target discards and the paired load failure costs at most $3/128+1/1024<(0.57-3/8)^2$. Thus there is a successful play against every deterministic verifier. This finite game has perfect information. Backward induction gives a single winning adversary strategy, in particular a first move independent of the verifier's future panels.

At a single extension with $h=4$ and two distinct marks at one $c$, choose the second Walsh row to have its two plus signs exactly there. Three different marks make this choice impossible since a row orthogonal to the positive row must be balanced. Repeated marks at one physical column use only one slot, explaining the correction to the potential. At the other extreme a verifier may demand all rows in one panel, in which case the requirement is a single full completion respecting the whole transcript. The proof gives no such completion. A next test is to determine whether the number of adaptive panels can be increased by local choices of the new row groups.

## Finite checks

Run `python3 -B panels_check.py` with the standard library. Over all 65,536 order-four probe sets it checks 458,752 conditional drift inequalities, one initial step and the next step after each of the six possible first choices. The exact integer test uses $\psi=2^m(1+e/2)$ since $1-2^{-z}\le z/2$ for integer overlap $z$. It tests the potential identities independently of the asymptotic parameter choice.

The order-256 example uses $t=128$, $f=16$, $h=2$ and two enlargements. Probe row $x$ in column $x\mathbin{\mathrm{XOR}}16(x\bmod4)$. Write $b(z)=(-1)^{z_{\rm low}\cdot z_{\rm high}}$ on four bits with two bits per half. With $y$ in four-bit halves $c,j$, take $s_y=A[t,y]b(c)b(j)$ and $w_y=A[t,y]b(c)$. The Walsh peak is 16 and the fixed target scores 64, above $\sqrt{512\ln(1024)}\approx59.573$. In the order-16 and order-32 quotients, the next column bit of each probed old row is fixed by its current coset, so at most one mark per coset is needed. The panels were $(129,143,64)$ then $(144,159,96)$ with the latter depending on a previously supplied sign. The replay checks both anchors, all pairwise row inner products, preservation of every commitment and agreement with all probes in the supplied rows. It finds 6, 9 and 15 disagreements with omitted probes initially and after the two enlargements. This illustrates the reason the result stops short of a full counterexample. The example uses the construction directly, outside the large-parameter sufficiency bounds.

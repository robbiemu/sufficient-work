# Why the order of the matrix reads matters

Consider one bank row and a supplied normalized Hadamard in a table of individual signs. Count **every** table probe, including setup. Put $d=2^K$. A nonadaptive deterministic algorithm knows the bank and $d$ before choosing all its probes. It can do arbitrary subsequent computation. An adaptive algorithm can use earlier entries when choosing new probes. These models differ even under the promise that the binary rank after dephasing is at most $K+1$.

* Nonadaptive selection needs $\Omega(d^{3/2}/\sqrt{\log d})$ scalar probes in the worst case, even to return only the sign mask. This rules out that access pattern for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
* For that same rank promise, an adaptive algorithm can recover the matrix and select the signs with $d\,2^{O(\sqrt K\log(2K))}+O(md(1+K))$ charged work in the exact-real, word-indexed model. The first term is $d^{1+o(1)}$. Its overhead is larger than the polylogarithms allowed by [Open Problem 2](https://arxiv.org/html/2609.05641v1#S10). The time bound covers constructing the hitting set. The [field construction](hitting.md) improves the first term to $d\,2^{O(\log^2 K/\log\log K)}$ for growing $K$.
* Neither argument settles unrestricted adaptive selection. In particular, an ordinary full matrix scan by itself is no lower bound. A word probe exposing a fixed set of $w$ cells can be simulated by $w$ scalar probes, so only the correspondingly divided nonadaptive bound follows for such words.

## A transcript with an adversarial completion

Let $d\ge128$. Choose the bank row $x$ to have ones on a fixed set of $t=d/4$ columns, zeros elsewhere. Define
$$
k=\lfloor\sqrt{2t\log(4d)}\rfloor+1,\qquad
r=2^{\lceil\log_2(2k)\rceil},\qquad a=d/r .
$$
Here $k\le t$, so $r\le d/2$. For instance $\log(4d)<d/32$ for $d\ge256$, giving $k\le d/8$ there, and $k=20$ at $d=128$. Suppose that at most $Q=d^2/(8r)$ cells are probed.

Choose the $k$ least-probed columns of the support. At most $kQ/t\le d/4$ rows meet probes in those columns. Among the other rows take the $r$ least-probed rows $R$. Their combined probe count is at most $2rQ/d\le d/4$. Therefore at least $d/2$ columns outside the support have no probe from $R$. Take $k(a-1)$ of them as distinct fillers, possible since $ka\le d/2$.

Answer all probes from a permuted Walsh matrix $W_a\otimes W_r$ with unnormalized entries
$$
A_{(i,b),(j,c)}=(-1)^{i\cdot j+b\cdot c}.
$$
Arrange that $R$ is the set of rows $(0,b)$. Each selected support column together with $a-1$ fillers occupies an entire group of columns $(j,c)$ for one distinct fixed $c$ as $j$ varies. The probes are fixed before choosing these permutations. All remaining positions can be filled arbitrarily.

After the algorithm gives its sign mask, one can independently switch the signs in $R$ on any of those groups. No probe changes. Among rows both inside or both outside $R$ all pairwise inner products stay unchanged. For a row $(0,b)$ and a row $(i,b')$ with $i\ne0$ the contribution from each group is zero since $\sum_j(-1)^{i\cdot j}=0$. Thus every completion is Hadamard. Row $(0,0)$ receives one active term from each chosen group. Align those $k$ terms with the sum of the other active terms, breaking a zero tie positively. Its unnormalized magnitude is at least $k$. After dividing by $\sqrt d$ this exceeds $\|x\|_2\sqrt{2\log(4d)/d}$. The mask was already determined by the unchanged transcript. As $r<4k$, this proves the lower bound.

Replace negative signs by bits equal to one. Dephasing means adding the anchored first row, first column and corner bit modulo two to each entry, which removes arbitrary row and column signs. A permuted Walsh matrix has dephased binary rank $K$ by translating both label sets. The entire change has the form of an outer product of two indicators. Dephasing that product gives the outer product of their differences from their anchor values, still of rank at most one.

If the input itself must be dephased, choose the support off column zero, exclude row zero from $R$ and column zero from the fillers, and answer from the dephased permuted baseline. At least $d/2$ rows remain for choosing $R$, and $d/2-1\ge k(a-1)$ fillers suffice. No switch meets an anchor. Align the terms using the actual signs in the target row. The construction and bound survive the extra restriction.

**Small example.** At $d=256$, $t=64$, $k=30$, $r=64$, $a=4$ and $Q=128$. Each of the 30 selected terms has three zero fillers. A completion forces magnitude at least 30 against a threshold $\sqrt{128\log(1024)}<30$. The asymptotic obstruction matters at larger widths. At $d=128$ the change can even stay in the Walsh family.

The [finite checks](probe_checks.py) also reserve one all-zero-input group on the displayed widths. Toggling that group when the number of switches is zero or $r/2$ preserves the target row sum. For $d=256,512$ the total changed-column fraction is then neither zero, half nor one. Both the changed-row and changed-column indicators are outside the respective affine Walsh codes, so dephasing raises the binary rank to $K+1$. The script checks the rank directly. This refinement is unnecessary for the bound.

## Adaptive recovery at rank at most one above Walsh

Read the anchors once. Write $M$ for the dephased bit matrix. All its rows are distinct, as are all its columns, by orthogonality. Keep row and column pivot indices $I,J$ with $P=M[I,J]$ invertible over $\mathbb F_2$. Start with the empty matrix. Acquire each new pivot row and column in full. At size $s$ write
$$
X=M[:,J]P^{-1},\qquad Y=M[I,:],\qquad E=M-XY .
$$
The row labels of $X$ are $x$, the column labels of $Y$ are $y$. A nonzero entry of $E$ extends the pivots by the Schur complement. If two row labels coincide, read the two actual rows and find a difference. At least one has nonzero residual there. The column case is symmetric. Each step including label construction, collision search and elimination costs $O(d\,\mathrm{poly}(K))$. While $s<K$ collisions are inevitable. If $s=K+1$ our promise implies $E=0$.

The only unresolved situation is $s=K$ with no collisions on either side. Both sets of labels now run over $\mathbb F_2^K$ exactly once. The predicted matrix is Walsh, and if $E$ is nonzero its rank is one, again by the Schur complement. Write $E(x,y)=f(x)g(y)$. Both functions vanish at zero because the pivot reconstruction preserves the anchors. Let $R=\{x:f(x)=1\}$ and let $U$ be the span of the Walsh Fourier support of $\phi(y)=(-1)^{g(y)}$.

For $x\in R$ and $z\notin R$, orthogonality of these rows says
$$
\sum_y (-1)^{(x+z)\cdot y}\phi(y)=0 .
$$
Thus every frequency with nonzero coefficient translates $R$ into itself, and $R$ is a union of $U$-cosets. Fourier inversion says $\phi$ is constant on cosets of $U^\perp$. Every nonzero residual therefore contains a full product
$$
(x+U)\times(y+U^\perp)
$$
of dimension $K$ in $2K$ bits. A set hitting every codimension-$K$ affine flat in this space finds a pivot if there is one. Look up the labels in inverse tables and compare each such entry to $x\cdot y$. A miss proves $E=0$ under the promise. If a hit occurs, extend once and finish.

### Explicit cost of hitting the flats

Use the rank-increment product argument from [Fooling Near-Maximal Decision Trees, Sections 6.2–6.4](https://drops.dagstuhl.de/storage/00lipics/lipics-vol353-approx-random2025/html/LIPIcs.APPROX-RANDOM.2025.35/LIPIcs.APPROX-RANDOM.2025.35.html). For $K<4$ scan directly. Otherwise cut $2K$ bits into successive chunks of width $b=\lfloor\sqrt K/2\rfloor$, shortening the last chunk as needed.

For each width $w\le b$ and rank $0\le j\le w$, choose words hitting every system $Bz=c$ on $w$ bits with $j$ independent equations. For rank zero use the single zero word. There are at most $2^{j(w+1)}$ systems. Each unhit system contains a $2^{-j}$ fraction of all words. Choose the first word hitting a maximum number of remaining systems and repeat. This takes $O((1+b)^2 2^j)$ words and $2^{b^2+O(b)}$ total work by brute force, including listing systems, evaluating words and updating the uncovered sets.

Take the union of the Cartesian products over all allocations of ranks to chunks summing to $K$. To see coverage, write the desired flat as $Bz=c$ with $K$ independent equations. Assign each chunk the dimension increment in the span of the columns of $B$ read from the left. Solve from the right. The remaining right-hand side belongs to the current prefix span. Modulo the preceding span the last chunk must solve exactly its increment of independent equations. The local list supplies a word, leaving a right-hand side in the preceding span. This induction ends at zero. With $O(\sqrt K)$ chunks even listing all the allocations, generating all words and paying polynomial overhead in $K$ for every probe costs at most $d\,2^{O(\sqrt K\log(2K))}$. No free table of flats is assumed.

A union bound gives a smaller set if advice is free. There are at most $2^{2K^2+K}$ systems, and each independent uniform point hits a given system with probability $1/d$. Thus $O(dK^2)$ points suffice by existence. Searching for this set at uncharged cost would change the model. Similarly the polynomial size of a [binary lossless rank disperser](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.FSTTCS.2026.34) alone does not supply the required setup bound for ranks growing with $K$.

### Selecting the mask

With $s\le K+1$ recovered dimensions, put input coordinates at their distinct $Y$ labels in a length-$2^s$ zero-padded vector. Absorb dephasing's column signs into the returned mask. The [verified Walsh selector](../../../records/73193263-8646-4757-b4e3-57aab9e79b51.md) bounds the **unnormalized** output peaks by $\|x_i\|_2\sqrt{2\log(2m2^s)}$. Read the $X$ labels, restore the row signs and divide by $\sqrt d$. Since $2^s\le2d$, this meets the requested $\log(4md)$ bound in $O(md(1+K))$ extra exact-real work. The [outer shift argument](structured.md) can alternatively keep the smaller $\log(2md)$ by charging only the real outputs. This whole argument uses the low-rank promise. The nonadaptive construction cannot be applied after observing adaptive probes since those probes would themselves depend on the permuted baseline.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/probe_checks.py`. It checks 36 switch transcripts and masks at three widths, every one of the 11,160 codimension-three flats in six bits at four chunk sizes, the 21 admissible nonzero anchored residuals at width 16 and 704 labeled recoveries with exact transform comparisons. The small replay can use exhaustive linear solves. It checks the identities, without implementing asymptotically fast recovery or the real-valued sign selector.

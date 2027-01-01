# When overlapping product queries identify the table

The [direct sum](../h-geometry/amplification.md) makes cheap exact integer products necessary for near-linear [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in scalar probes. Here is a sufficient condition on the **addresses** of product trees. The common set of addresses may depend on the unknown table. The learner is given neither that set nor a list of vectors whose paths use it.

Let $\mathcal A$ be any known nonempty family of raw $d\times d$ sign tables, $d\ge2$. For each nonempty requested column set $S$, write $n=|S|$, $M=2d^2$, $B=M^{10}$, and take all $B^n$ vectors with entries in $\{1,\ldots,B\}$ on $S$ and zero elsewhere. Suppose each vector $v$ has a deterministic scalar-entry tree computing $Av$ exactly on $\mathcal A$. Write $P_A(v)$ for the **set** of addresses on its path at $A$, including setup.

For this request suppose every $A$ has some set $T_A$ of at most $q$ cells such that
$$
 \Pr_v\big[|P_A(v)\setminus T_A|\le h\big]\ge p,
 \qquad 0\le h\le n,\quad M^{-n}\le p\le1 .                         \tag{1}
$$
Here $h$ is integral and $v$ is uniform on the grid. The sets, good vectors, $h$ and $p$ can all change with $S$. Set $z=\ln(1/(1-p))$, with $1/z=0$ at $p=1$.

**Result.** A deterministic strategy reaches a transcript fixing the action of $A$ on a subspace of $\mathbb R^S$ of dimension at least $n/2$ in
$$
 O\!\left(h+1+q(1+1/z)+(h+1)\ln|\mathcal A|/z\right)                \tag{2}
$$
probes. Action is fixed over **all** compatible tables. If (1) holds on every request with $q=\widetilde O(d)$ and $(h+1)/z=\mathrm{polylog}(2d)$ as an upper bound, then deterministic **identification** costs $\widetilde O(d)$ probes. This supplies a common mask at the original threshold and in particular the [partial projections](partial.md) after identification. Computation between probes is unrestricted.

For example, an inverse-polylogarithmic fraction of vectors suffices when $h$ is polylogarithmic. At $h=n$ one may instead allow a bad fraction $\exp(-n/\mathrm{polylog}(2d))$. With no bad vectors the bound for one request is $O(q+n)$ regardless of the size of the family. There is no bound needed on the number of probes along bad paths.

## Finding a large class without knowing the shared addresses

If a transcript suffices to replay the trees for $N$ vectors, it fixes $A$ on their real span. A subspace of dimension $r$ contains at most $B^r$ grid vectors by projecting injectively onto $r$ coordinate positions. Our goal in one request is thus to finish at least $B^{n/2}$ trees. If the partition into identical policies is given in advance, running a largest class is immediate whenever it has this size. The issue in (1) is that the partition may itself depend on unread signs.

Keep all observations throughout. One trial starts with a set $V$ of at least $pB^n/2$ vectors, chosen below. For each, follow its tree until it terminates or asks for the first unknown cell. If at least half have terminated, finish. Otherwise group the rest by that cell, probe the most popular cell and retain just its group as the new $V$. Each probe loses a factor at most $M$. End the trial as a failure after $L=2h+1$ fresh probes if it has not already succeeded. At any successful stop the number of finished vectors is at least
$$
 p B^n M^{-L}/4\ \ge\ B^{n/2},
$$
since $L\le3n$ and $M\ge8$. At a failure, **one and the same surviving vector** used every one of these $L$ addresses on every table still compatible. This follows from the nested choices of groups and the replay rule, including when some earlier probes are now free.

For $p=1$ start each trial with the entire grid. A failure has spent at least $L-h=h+1$ fresh cells of the true $T_A$. Restart on the whole grid, retaining all cached answers. This proves the claim directly in at most $L(1+q/(h+1))$ probes.

For $p<1$, fix a witness $T_A$ separately for **each candidate** by enumeration. Let $C$ be the set of known cells and give each still compatible candidate weight
$$
 w_A=\exp\!\left(\frac{1+z/2}{h+1}\,|T_A\setminus C|\right).
$$
Write $x=e^{-z/2}$. At the start of a trial the expected fraction of total weight on which a random vector is bad is at most $1-p=x^2$. Take as $V$ all vectors with bad weight fraction at most $x$. Its relative size is at least $1-x\ge p/2$ by Markov.

At failure pick any final surviving vector. It was in the starting $V$. On each surviving table good for this vector, at least $h+1$ previously unknown cells of its own $T_A$ were read. Such a table's weight drops by a factor at most $x/e$. No other weight increases. Removing incompatible tables, the total weight ratio is at most
$$
 x+(1-x)x/e
 \le x\exp((1-x)/e)\le x^{1-1/e}\le e^{-z/4}.
$$
The initial weight is at most $|\mathcal A|\exp(q(1+z/2)/(h+1))$ and the final weight at least one. Bounding the number of failures and adding one last trial proves (2). These weights guide the choice of vectors only. Success always means an exact replay on every completion, irrespective of its weight.

## Why the count in (2) is affordable

First suppose only that (1) holds on every nonempty $S$. We claim
$$
                    \ln|\mathcal A|=O((q+d)\ln^2(2d)).               \tag{3}
$$
An encoder knowing $A$ starts with $S=[d]$. Among good vectors there are at most $(d^2+1)^h$ different sets of extra cells, by ordering and padding them. Send the addresses and replies on $T_A$ and the extra set of a largest class. At least $p B^n/M^h\ge B^{n/2}$ vectors can now be replayed. The decoder can find all replayable vectors without learning which class was intended. Their products determine the action on their span.

After each phase keep a known subspace $K$ and the action on it. Maintain the direct sum $\mathbb R^d=K\oplus\mathbb R^S$. Initially $K=0$. If $U\subseteq\mathbb R^S$ is the new span, enlarge $K$ by $U$. Choose a fixed first set of $\dim U$ pivot coordinates in $S$ on which projection of $U$ is injective. Deleting those coordinates from $S$ restores the direct sum since a vector in $U$ vanishing there is zero. The next support has size at most $n/2$. The encoder and decoder make identical choices. At termination the action determines every column. Each of at most $1+\log_2 d$ phases sends at most $q+d$ addresses and replies, padded to fixed length, proving (3).

Now use the very same choice of supports for the adaptive strategy but obtain $U$ by (2). At each phase one can start under the original promise since prior reads only help. Equations (2) and (3) give total cost
$$
 O\!\left((q+d)\ln^3(2d)\big(1+\max_S (h+1)/z\big)\right).
$$
Small supports require no limiting argument. At $n=1$ even one nonzero replay fixes the last direction. Alternatively, one can drop (1) on supports of size at most a fixed polylogarithm and send or probe the remaining columns directly there, adding $d\,\mathrm{polylog}(2d)$ bits to (3) and the same order of probes. The decoder in (3) has advice about the table. The trial proof is what removes that advice.

For a known table, independent fair signs have failure probability at most $2\exp(-\lambda^2/2)$ per normalized sum at $\lambda=\sqrt{2\ln(4md)}$, by the usual cosh bound. A union bound gives a shared mask by exhaustive search. Thus (1) gives the sharp probe conclusion even for nonorthogonal sign tables. It provides no near-linear arithmetic algorithm.

## Entropy and a boundary

If for every $A,S$ the Shannon entropy of $P_A(v)$ in nats is at most $a$, a most likely set has probability at least $e^{-a}$. When the product depths are $\widetilde O(d)$ and $a=O(\ln\ln(4d))$, this gives (1) with $h=0$ and inverse-polylogarithmic $p$ for sufficiently large $d$. The most likely set can depend on $A$. A different sufficient condition is that some $q$ cells leave expected outside count at most $b=\mathrm{polylog}(2d)$. Use $h=\lceil2b\rceil$, $p=1/2$ by Markov and handle smaller supports directly.

For a small illustration let $A=W_d\operatorname{diag}(\sigma)$ with public Walsh $W_d$ and unknown column signs, $d$ dyadic. Read cell $(0,0)$ first. On the lower half of the first active grid coordinate, read each remaining needed column on a single row selected by that answer. On the upper half read each such column on the row given by its own grid coordinate modulo $d$. Each read recovers one needed column sign. The first half uses at most $d+1$ common addresses on each table. On full support the second half gives $d^{d-1}$ equiprobable address sets conditionally, so the unconditional entropy is at least $(d-1)\ln d/2$. At $d=4$ the upper half has $64$ sets, one choice of row for each of the last three columns. The table itself is easy to learn. The example separates the two hypotheses about given trees.

Conversely, knowing just that a large class exists on each table proves the **encoding** step whenever its span is large enough. It does not pay for finding the class. A product tree can also vary its addresses arbitrarily by appending unused probes. A lower bound based on failure of (1) for one implementation would therefore be invalid. The unresolved question is whether inexpensive product trees on unrestricted sign Hadamards can always be chosen with sufficient overlap, or whether they can give the [weaker partial projections](partial.md) even where learning the full table is costly.

## On Hadamards one dense grid can suffice

Orthogonality improves the conclusion when the path overlap is good on the full grid alone. Suppose $\mathcal A$ consists of raw sign Hadamards and (1) holds for $S=[d]$. Write $a=\log_M(1/p)$ and define
$$
 k_0=\lfloor(h+a)/10\rfloor,\qquad
 k_1=\lfloor(2h+1+a+\log_M4)/10\rfloor.
$$
Then
$$
 \ln|\mathcal A|=O((q+h)\ln(2d)+k_0^2),\qquad
 Q_{\rm id}=O\!\left(h+1+q(1+1/z)+(h+1)\ln|\mathcal A|/z+k_1^2\right).
$$
Here $Q_{\rm id}$ denotes deterministic identification depth. The encoding in the first phase of (3) determines the action on a subspace of codimension at most $k_0$ by its actual number of replayable vectors. Likewise a successful trial of (2) achieves codimension at most $k_1$. Indeed if the loss factor is $C$ in the number of grid vectors then $B^{d-k}\ge B^d/C$ forces $k\le\log_B C$.

To finish, let $U$ be the known subspace of codimension $k$ and $V=A U$, also known. Any two compatible completions differ by a matrix $Z$ vanishing on $U$ and with image in $V^\perp$, since each sends $U^\perp$ into $V^\perp$. Choose $k$ row positions giving injective coordinate projection on $V^\perp$ and $k$ column positions giving the same on $U^\perp$. Send or read the $k^2$ entries at the intersections. Agreement there forces each selected column of $Z$ to vanish, then forces every row to vanish. This works also at $k=0$. The choices can be fixed by a common pivot rule.

Consequently $\widetilde O(d)$ identification on a family of sign Hadamards is **equivalent in probes** to the existence of exact product trees on just this dense grid with $q=\widetilde O(d)$, $h=\widetilde O(\sqrt d)$ and $(h+1)/z$ at most polylogarithmic. These conditions imply $a=O(1)$ for large $d$. The reverse direction uses the same identification tree for every vector, with $h=0$ and $p=1$. This equivalence restricts the kind of address reuse that could avoid learning the table. The original necessary condition on HS only asks for cheap individual products.

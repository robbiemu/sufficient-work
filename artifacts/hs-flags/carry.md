# When adaptive refinement keeps every point compatible with a reply

The [changing-slice argument](lift.md#a-changing-witness-at-a-shrinking-radius) needs only one feasible point at the next step. Its proof gives more. **Every** normalized point that could have produced the current reply has a boxed representation at anchor one in the next call. This works with a power saving in the number of errors. With an inverse-log fraction of errors the same rule can force a final center that loses a power of $n$ in squared length when scaled into the box.

The obstruction allows new equations, centers and measurement layouts after each reply. It imposes no bound on intermediate peaks or on the number of calls. The slice itself can be known. The argument uses [conditional averages on disjoint blocks of signs](width.md#restricting-to-a-random-block) to amplify a displacement while bounding its total energy relative to its peak.

## Which points must be kept

Fix an affine slice $\mathcal F\subseteq\mathbb R^n$. Initially keep $\mathcal F\cap[-1,1]^n$. At each stage a deterministic procedure either stops or specifies a [flag call](../hs-actions/flags.md#request). We allow any linear subspace $V\subseteq\mathbb R^N$ for its kernel, with linear maps $t:V\to\mathbb R$ and $Y:V\to\mathbb R^n$. A boxed assignment $X\in V$ with nonzero anchor $t(X)$ represents the point
$$
                         y=Y(X)/t(X).
$$
For example $Y(X)=t(X)b+r\Psi(u)$ allows an arbitrary new shift $b$ of the normalized point. The map, the subspace and all parameters may depend on the supplied table and the entire history. The box and the flags apply to the coordinates of $X$, including any measurement registers. The normalized point can lie outside the box.

Each call uses threshold $\tau>0$ and an integer error budget $1\le E\le N$. Each bit is clear at magnitude at most $\tau$, set at magnitude at least $2\tau$, and free in between, with up to $E$ additional errors. The entire report must have one common boxed witness of sufficient length. Assume there is a common $0<\alpha<1/2$ such that **every** boxed assignment at anchor $1$ or $\alpha$ is sufficiently long to witness a report. Calls must meet their input promises as well.

Use the following local rules on every legal history.

1. Before a call, every point currently kept must have a boxed representation in that call with $t=1$.
2. After the reply, keep at least every point in $\mathcal F$ represented by a boxed assignment **in this call** at $t=1$ or $t=\alpha$ for which this reply is legal. These are the only two anchors we use.
3. For every sequence of legal replies eventually stop, giving a center $p$ within $n^{-a}$ in peak of every point then kept. Here $a>0$ is fixed.

The previous set can be discarded. In particular a new point need never have explained an earlier reply. Intersecting the new set with the old one could discard a current witness and would require a separate feasibility argument. The rules also allow a different representation of the same point whenever the layout changes. There is no assumption of a persistent witness.

In the [refinement calls](lift.md#a-changing-witness-at-a-shrinking-radius) there are $P$ copies of $t\mathbf1_n$, the promise uses $S=Pn$, and the reply requires squared length at least $S/W_N$ with $W_N=(100\ln(4N))^c$. Thus $t=1$ suffices for the input promise, and for $N\ge n$ one may take
$$
                        \alpha=(100\ln(4n))^{-c/2}.
$$
The copies alone ensure the required length even at $\alpha$. The correction there puts each current normalized point in the new translated body. Its coefficients at the new radius give the next representation at $t=1$. This explains the two separate uses of the anchor.

## Result

Write $\mathcal F=y_*+U$, where $\|y_*\|_\infty\le1-\Delta$ for $0<\Delta\le1$, and $k=\dim U$. Suppose $n/k$ and $1/\Delta$ are polylogarithmic. Assume uniformly over all calls that
$$
      \frac{N}{E\tau^2}\le D=\operatorname{polylog}(n),\qquad
      \kappa=\frac{1-\alpha}{\alpha}\ge (\ln n)^\xi
$$
for some fixed $\xi>0$. The first condition holds for error fractions and thresholds at least inverse-polylogarithmic in $n$. For every procedure obeying the rules, some legal history gives
$$
                 \frac{\|p\|_2^2}{\|p\|_\infty^2}
                       \le n^{1-\epsilon}                         \tag{1}
$$
for some fixed $\epsilon>0$ and all sufficiently large $n$. This ratio is the largest squared length obtainable by scaling the center into the unit box. It falls short of the [dense target](../hs-actions/dense.md#a-sufficient-problem) at $s\ge n/\operatorname{polylog}(n)$.

### A Walsh slice and a four-coordinate example

In normalized Walsh of order $2n$ take the first $n$ rows and the columns with zero-based labels in $[0,n/2)$ and $[n,3n/2)$. They give two copies of each of $n/2$ orthogonal columns of norm $1/\sqrt2$. Thus the kernel consists of $(u,-u)$, has dimension $n/2$ and has projector diagonal $1/2$. All positive singular values of the block equal one. This gives the dense promises at $s=n$.

Take $z=(\mathbf1,-\mathbf1)$ and $z^\top y=n/4$. The slice has dimension $n/2-1$ and contains $y_*=z/4$. This is the [signed subtotal](lift.md#one-signed-subtotal-despite-bad-edge-information) obtained up to reversal from the uncorrupted witness $z$ with scale $1/2$ and all $n$ positions active. Indeed the signed adjacency is the shift adjacency conjugated by the signs of $z$. Its unsigned power used for initialization has strictly positive entries since the mixing error raised to that power is below $1/n$.

At $n=4$ consider just the registers $(t,y)$ with $y=(u,-u)$ and $z^\top y=t$. At anchor one take $u=(3/4,-1/4)$ or $(-1/4,3/4)$. Denote the assignments by $X_+,X_-$. Take one quarter of their mean plus or minus three quarters of their half-difference. Both assignments are boxed, with anchor $1/4$ and first two data entries $(7/16,-5/16)$ or their swap. The anchor alone supplies squared length $1/16$. At threshold $1/8$ both admit all set with zero errors. Dividing by the anchor gives $(7/4,-5/4)$ or its swap. The displacement from $y_*$ has tripled. Neither point was in the initial box. This illustrates normalization in a small linear system. The proof below handles even layouts designed to distinguish such alternatives.

## Starting many displacements

Use independent fair signs in the proof only. Put
$$
 L=\sqrt{8\ln(2n)},\qquad \lambda=\frac{\Delta k}{2nL},\qquad
 b=\max\left(2,\left\lceil16D\log_2 n/\lambda\right\rceil\right),
 \qquad h=\lfloor\log_b n\rfloor .
$$
After $i$ replies we will have a family of kept points
$$
   y_*+\kappa^i Z(\sigma),\qquad
   \sigma\in\{\pm1\}^J,\qquad |J|=b^{h-i},                         \tag{2}
$$
where $J\subseteq[n]$, $Z$ takes values in $U$, $Z(-\sigma)=-Z(\sigma)$ and $\|Z\|_\infty\le1$. Track
$$
  \pi(J,Z)=\frac{1}{|J|}\left(
       \mathbb E\sum_{j\in J}\sigma_j Z_j
              -\frac{\lambda}{4}\mathbb E\|Z\|_2^2\right).
$$
The first term tracks a large coordinate. The second limits how much energy can accompany it.

Let $Q$ project orthogonally onto $U$. Start with $J$ indexing the $b^h$ largest diagonal entries of $Q$, and extend $\sigma$ by zero elsewhere. Take $Z=(\Delta/L)Q\sigma$ when $\|Q\sigma\|_\infty\le L$ and zero otherwise. This gives boxed points in the slice. Each row has norm at most one, so the probability of discarding a sign choice is at most $2n\exp(-L^2/2)=(2n)^{-3}$ by the sign tail bound. The mean of $\sigma^\top Q\sigma$ is $\sum_{j\in J} Q_{jj}\ge |J|k/n$, and each value is at most $|J|$. Thus the first term divided by $|J|$ is at least $\lambda$. Also $\|Z\|_2^2\le |J|$, giving $\pi\ge3\lambda/4$ initially.

## One reply for many amplified displacements

Suppose (2) holds with $i<h$. For the current layout choose any boxed lifts $X(\sigma)$ of these points at $t=1$, using rule 1. Let
$$
        \bar X=\mathbb E X,\qquad
        A(\sigma)=\tfrac12\big(X(\sigma)-X(-\sigma)\big).
$$
Both are boxed members of $V$. By oddness and linearity,
$$
     t(\bar X)=1,\quad Y(\bar X)=y_*,\qquad
     t(A)=0,\quad Y(A)=\kappa^i Z.
$$
In particular a shift multiplied by $t$ cancels in the half-difference.

Issue the report clear below magnitude $3\tau/2$ on $\alpha\bar X$ and set otherwise. This is legal by the length assumption. The same bits are legal on any sufficiently long boxed assignment differing from $\alpha\bar X$ by squared norm at most $E\tau^2/4$. At most $E$ coordinates can change by at least $\tau/2$, and the others cannot force the opposite answer.

Partition $J$ into $b$ equal blocks $I$. For each block write
$$
      A_I=\mathbb E[A\mid\sigma|_I],\qquad
      Z_I=\mathbb E[Z\mid\sigma|_I].
$$
Both are odd functions of the block signs. The conditional means for different blocks are orthogonal in mean square by independence and zero mean. Also $\mathbb E\langle A,A_I\rangle=\mathbb E\|A_I\|_2^2$. Expanding the square of $A-\sum_I A_I$, and likewise for $Z$, gives
$$
   \sum_I\mathbb E\|A_I\|_2^2\le N,\qquad
   \sum_I\mathbb E\|Z_I\|_2^2\le\mathbb E\|Z\|_2^2 .
$$
For each block sign choice with $\|A_I\|_2^2>E\tau^2/4$ replace both conditional means by zero. Denote the resulting functions by $A'_I,Z'_I$. They are still odd, and the probabilities of replacement sum over the blocks to at most $4D$.

For every block and every choice of its signs use
$$
                        X'_I=\alpha\bar X+(1-\alpha)A'_I .
$$
This is a convex combination of boxed members of $V$. Its anchor is $\alpha$, so it is long enough, and its distance to $\alpha\bar X$ makes the issued report legal. Its normalized point is exactly
$$
                  Y(X'_I)/\alpha=y_*+\kappa^{i+1} Z'_I .
$$
It belongs to $\mathcal F$ and rule 2 therefore keeps it. This argument uses one report for all blocks. The error locations can differ between its possible witnesses.

Before replacements, conditional expectation preserves the sum over blocks of the signed terms in $\pi$. Each replacement costs at most $|I|$ in that block's signed sum, and the energy penalty can only decrease. Since $|J|=b|I|$, we obtain
$$
             \frac1b\sum_I \pi(I,Z'_I)
                        \ge \pi(J,Z)-4D/b .
$$
Use a maximizing block for the next family. Its signs are still taken uniformly over the entire block cube, since the zero displacement is itself available when replacement occurs.

## Keeping the large peak to the end

Through $h$ replies the total loss is at most $4Dh/b\le\lambda/4$, so $\pi\ge\lambda/2$. At every such stage some $Z$ has peak at least $\lambda/2$. Opposite signs then give two kept points at peak distance at least $\kappa^i\lambda>2n^{-a}$ for large $n$. This precludes stopping early under rule 3.

At stage $h$ one sign remains. By oddness the signed term and the squared norm agree at its two values. Hence
$$
                 \|Z\|_\infty\ge\lambda/2,\qquad
                 \|Z\|_2^2\le 4/\lambda .
$$
Fix one point $y=y_*+\kappa^h Z$. In every subsequent call rule 1 gives it a fresh lift at anchor one. Issue any truthful report on that lift. Rule 2 keeps $y$ again. This is how the same point can persist from now on, even though the earlier displacements were changing.

Since $b$ is polylogarithmic, $h=\Omega(\log n/\log\log n)$ and $\kappa^h\ge n^{\Omega(1)}$. At termination $\|p\|_\infty\ge\kappa^h\lambda/2-1-n^{-a}$ while $\|p\|_2\le (1+n^{-a})\sqrt n+2\kappa^h/\sqrt\lambda$. Thus the ratio in (1) is
$$
                O\left(\frac{n}{\lambda^2\kappa^{2h}}
                               +\frac1{\lambda^3}\right),
$$
which proves (1) because $1/\lambda$ is polylogarithmic.

### A fixed logarithmic loss requires a power saving somewhere

Keep the slice and anchor assumptions and let the budgets vary without the polylogarithmic bound on $D$. Suppose the squared length after scaling must always reach $n/(\ln n)^B$ for fixed $B>0$, and $1/\tau$ is uniformly polylogarithmic. Some reachable call among the first constantly many must have $E/N\le n^{-\epsilon'}$ for a fixed $\epsilon'>0$.

Indeed take $q$ with $1/\lambda\le (\ln n)^q$. Repeat the proof with a fixed integer $h$ satisfying $2h\xi>2q+B$ and $b=\lfloor n^{1/h}\rfloor$. If every reachable call through step $h$ had $N/(E\tau^2)\le n^{1/(2h)}$, the total loss $4hn^{1/(2h)}/b$ would be $o(\lambda)$. This suffices for the same argument through the single remaining sign. Later replies use only truthful lifts at anchor one. The final ratio bound is now $o(n/(\ln n)^B)$, a contradiction. A call exceeding that bound on $N/(E\tau^2)$ has $E/N< n^{-1/(2h)}\tau^{-2}\le n^{-1/(3h)}$ eventually.

## Scope

With $E=\lfloor N^{1-\epsilon_0}\rfloor$ and the parameters of [the positive result](lift.md), the original choice $h=\lfloor\log_b n\rfloor$ stays bounded and the amplification is at most polylogarithmic. The [fixed-action experiment](fixed.md) has no space of displacements. Both agree with the bound.

There is no lower bound here on obtaining flags, on the number of table reads or on [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). The Walsh example even has a public long boxed point $z/4$. A decoder could certify just one feasible point for the next call, extract a different direction from the final center, or use a layout where the small anchor no longer guarantees sufficient length. The question is how to do this in charged near-linear work on the general scored instances.

# Simultaneous lower bounds on the coordinates of one boxed vector

Here is one way to acquire actual [large-kernel flags](../hs-actions/flags.md) without learning the witness. It works for any real subspace under the condition below. On supplied sign Hadamards there is a regime specified just by dimensions, with a nearly matching obstruction for any fixed answer. The construction also permits a mixture of set and clear flags on a public partition.

Write $P$ for the orthogonal projector onto a real subspace $V\subseteq\mathbb R^N$, $p_i=P_{ii}$. These are the squared lengths of the coordinate functionals on $V$. We call them leverages. The named set $H$ of positions to be pushed away from zero must satisfy $p_i\ge\lambda$ on $H$, where $0<\lambda\le1$.

## Moving away from prescribed values

Start at any point $b\in\mathbb R^N$. Give any centers $a_i$ on $H$, a radius $t>0$ and a list of $M\ge1$ test vectors $v$. Put $m=\lceil\log_2(32M)\rceil$. **There exists** $z\in V$ such that
$$
 |b_i+z_i-a_i|>t\quad(i\in H),\qquad
 |v^\top z|\le16m t\,\|Pv\|_2/\lambda^{3/2}
              \quad\text{on every test}.                         \tag{1}
$$
No bound on $|H|$ is required. In particular the tests can include every coordinate plus the original direction. We will use existence to justify a deterministic output. Simulating the walk in the proof could be expensive.

At position $x$ starting from $b$, if any $i\in H$ satisfies $|x_i-a_i|\le t$, take the first such $i$. Add either sign with equal probability of
$$
                        2tPe_i/p_i .
$$
The chosen coordinate changes by $2t$. Other coordinates move as well, possibly undoing earlier successes. Stop when none qualify, leaving the process constant thereafter.

### Paying for returns to one coordinate

Take $B=4t/\lambda$, $\phi(u)=(B-|u|)_+^2$. For real $u,h$,
$$
 \frac{\phi(u+h)+\phi(u-h)}2-\phi(u)
 \le h^2-2B(|h|-|u|)_+ .                                           \tag{2}
$$
Indeed expand $(B-|u|)^2$ and subtract the convex function $(|u|-B)_+^2$. At the selected coordinate the negative term saves at least $2Bt$. The sum of the positive terms over the entire space is $4t^2/p_i\le4t^2/\lambda$. Thus the sum of $\phi(x_j-a_j)$ on $H$ has expected drop at least $4t^2/\lambda$ per live step. The expected length is at most $4|H|/\lambda$, by summing up to a finite horizon and taking the limit.

We also need **local** control. Let $n_i$ denote the expected number of selections of $i$, starting anywhere. Apply (2) separately at $j\in H$ to obtain
$$
 2Bt n_j\le B^2+4t^2\sum_{i\in H}\frac{P_{ji}^2}{p_i^2}n_i.
$$
If $H$ is empty take $z=0$. Otherwise let $u=\max_{i\in H} n_i/p_i$. Use $\sum_i P_{ji}^2=p_j$, divide at a maximizing $j$ by $p_j$ and get
$$
          2Bt u\le B^2/\lambda+4t^2 u/\lambda,\qquad
          u\le4/\lambda^2.                                        \tag{3}
$$
For one test $v$, let $Q$ be the sum of squared step sizes in that test. Its expectation from **any** state is therefore at most
$$
  4t^2\sum_{i\in H}(Pv)_i^2 n_i/p_i^2
          \le 16t^2\|Pv\|^2/\lambda^3=:A_v .
$$
This step uses expected visits to each particular index. Charging all visits to one test by the global stopping estimate would lose a factor comparable to dimension.

### All tests on one path

Ignore $A_v=0$, when the test never changes. A single squared increment is at most $4t^2\|Pv\|^2/\lambda^2\le A_v$. Start a new segment whenever the accumulated squared increments since the last start reach $2A_v$. A completed segment contributes at most $3A_v$. Given any start the probability of completing its segment is at most $1/2$ by the conditional expectation bound and Markov's inequality. Hence $\Pr(Q>3m A_v)\le 2^{-m}$.

For any real $\theta$, the exponential of $\theta v^\top(x-b)$ minus $\theta^2/2$ times the **accumulated** squared increments, all inside the exponent, is a nonnegative supermartingale. This follows from $\cosh w\le\exp(w^2/2)$ given the past. Its expected terminal value is at most one by truncation and Fatou's lemma. Taking $\theta=\pm4/(3\sqrt{A_v})$ gives
$$
 \Pr\big(|v^\top(x_{\rm end}-b)|\ge4m\sqrt{A_v},\ Q\le3m A_v\big)
                 \le 2e^{-8m/3}.
$$
The union of the two bad events over the tests has probability less than one. Set $z=x_{\rm end}-b$ on a remaining path. This proves (1).

## A raw algorithm

Use the flags with $W_N=(100\ln(4N))^c$, $c\ge1$, squared-length promise $S\ge1$, and $E$ additional arbitrary errors. Set $m=\lceil\log_2(32(N+1))\rceil$ and suppose
$$
                    \tau\le\lambda^{3/2}/(128m) .                 \tag{4}
$$
Suppose all but at most $E$ positions have $p_i\ge\lambda$ on the kernel. **Output every flag set**, with zero reads and $O(N)$ charged work. The identities of these positions are unnecessary.

Indeed, take any promised boxed $x_*$ of squared length at least $S$. Start at $b=x_*/2$, use $t=2\tau$, centers zero and tests consisting of all coordinates and $x_*/\|x_*\|$. By (1), $\|z\|_\infty\le1/4$ and the scalar in the last test changes by at most $1/4$. Thus $b+z$ is boxed, has norm at least $\sqrt S/4$, and has magnitude above $2\tau$ on every required position. This one vector justifies the flags since $W_N\ge16$. There is no assumption about the nonzero singular values. No randomized operation is performed by the algorithm.

More generally take **any** subspace $V$ of the kernel and a public partition into set and clear positions. Suppose some $x_*$ as above vanishes on the clear positions. Outside at most $E$ total exceptions assume $p_i\ge\lambda$ on the set positions and $\sqrt{p_i}\le\lambda^{3/2}/(32m)$ on the clear positions, using the projector onto $V$. Print the partition. The same argument works because the motion in a clear coordinate is at most $32m\tau\sqrt{p_i}/\lambda^{3/2}\le\tau$. This variant assumes the partition is available. It does not compute any projection diagonal.

## A dimension test and its boundary

Let $C$ be a half-by-half block of a normalized sign Hadamard of order $2N$. For $V=\ker C$ of dimension $K$, every $p_i\le1/2$. Indeed $C$ is a contraction and $\|Ce_i\|^2=1/2\le\|(I-P)e_i\|^2$. Thus
$$
             \sum_i(1/2-p_i)=N/2-K.
$$
For $0<\lambda<1/2$, all set is guaranteed under (4) if
$$
                    N-2K\le(1-2\lambda)E .                        \tag{5}
$$
For $E=\lfloor N^{3/4}\rfloor$ this removes the need for **any** access to the supplied table throughout a band below maximum nullity. For example take $\lambda=1/4$ and $N/2-K\le E/4$. Alternatively $\lambda$ can tend to zero as slowly as an inverse log power if the threshold shrinks accordingly. The same test covers $E=\lfloor N^{1-\epsilon}\rfloor$ for fixed $0<\epsilon<1$.

For comparison, let $N/4\le K\le N/2$, $S=2K$, $E=\lfloor N^{1-\epsilon}\rfloor$, $\tau\le1/(8\sqrt{W_N})$. When $N-2K>E$ **no answer independent of the table** works universally at these parameters for sufficiently large orders. Use the first $N$ rows of order-$2N$ Walsh. They give two copies of each of $N$ orthogonal columns. Select $K$ complete pairs and $N-2K$ singletons with distinct remaining labels. Permute the selected columns arbitrarily while keeping the same public positions. The kernel consists of independent differences within the pairs and zeros on the singletons. Its dimension is $K$, the least positive singular value is at least $1/\sqrt2$, and opposite unit entries on the pairs give squared length $S$.

An answer with more than $E$ set bits can have $E+1$ of them placed on singletons. With at most $E$ set bits, any consistent vector has squared length at most $2E+4N\tau^2<S/W_N$ eventually. This proves the obstruction. Thus at sufficiently small inverse-log thresholds the transition in the **no-read** problem is at $N-2K=(1+o(1))E$, in the sense of (5) and this counterexample.

The full flag reduction can have many more than $E$ small-leverage coordinates. The [comparison](comparison.md) shows that the length requirement can then force a particular aggregate decision. The proof here neither obtains those unknown flags nor constructs a numeric direction from the all-set string.

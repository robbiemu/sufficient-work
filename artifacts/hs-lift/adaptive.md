# Adaptive comparisons of real polynomials

Use the [hidden column signs and one flat input](threshold.md).
The known raw sign Hadamard $A$ has sufficiently large dyadic order
$d$. Given access to $\sigma\in\{\pm1\}^d$ by adaptive queries,
the deterministic algorithm must return $s\in\{\pm1\}^d$ with
$$
      \|A\operatorname{diag}(s)\sigma\|_\infty
          \le B=\sqrt{2d\ln(4d)}
$$
for every $\sigma$. Computation between queries is free.

**Quadratic comparisons require $\Omega(d/\log^3 d)$ queries.**
This allows an arbitrary real polynomial of degree at most two at
each node, compared with an arbitrary real threshold, with either
tie convention. All these choices may depend on the previous bits.
There are no bounds on rank, coefficients, precision or margins.

More generally let $b$ be the least power of two at least
$128\ln(4d)$, and put
$$
      D_k(t)=\sum_{j=0}^{\min(k-1,t)}\binom tj,\qquad
      C_k(b)=1+\sum_{t=0}^{b-1}(t+1)D_k(t).
$$
For real polynomial comparisons of degree at most $k\ge1$, the
worst-case depth $q$ satisfies
$$
                       q C_k(b)>d/4096 .                         \tag{1}
$$
In particular $C_2(b)=1+b(b+1)(2b+1)/6$. For $k=o(\ln d)$ this
requires $d^{1-o(1)}$ observations. Even for $k\le(\ln d)/32$
we get $q>\sqrt d$ for sufficiently large $d$. Indeed
$C_k(b)\le 1+b^2(eb/k)^k$ for $1\le k\le b$, using
$(k/b)^k\sum_{j=0}^k\binom bj\le (1+k/b)^b$. Since
$b\le512\ln d$, the increasing function $k\ln(eb/k)$ on
$[1,b]$ is at most $(\ln d)\ln(16384e)/32 < (3/8)\ln d$
on the stated range.

The [seed construction](seed.md#one-bit-about-many-correlations)
uses $O(\log^2 d)$ comparisons of degree
$2\lfloor\ln(4d)\rfloor$ in this very model, by substituting
$A\operatorname{diag}(\sigma)$ for the supplied table.
Thus the degree needed for polylogarithmic depth has order $\log d$.

**Exact answers with bounded range.** If each query instead returns
the exact value of a degree-$k$ polynomial taking at most $M\ge2$
distinct values, then
$$
      q\left(\sum_{j=0}^{\min(k,b)}\binom bj\right)\log_2 M
              > d/4096 .                                         \tag{2}
$$
For quadratic polynomials with integer coefficients of magnitude
at most $K\ge 1$ we can take $M=1+2K\binom{d+2}2$.
This also permits arbitrary postprocessing of the exact replies.

## Two alternatives per block

Partition the coordinates into $b$ blocks of size $n=d/b$.
Independently draw two uniform words $X_i^0,X_i^1\in\{\pm1\}^n$ for
each block $i$. Equal words are allowed. Their **corners** are the
$2^b$ inputs
$$
           X(u)=(X_1^{u_1},\ldots,X_b^{u_b}),\qquad u\in\{0,1\}^b.
$$
For a transcript with surviving inputs $S$ track the probability
$p(S)$ that every corner lies in $S$. Initially it is one. We will
retain a large set of tuples of word pairs. Different tuples need
not combine freely.

Fix the next query at this node and write $f$ for its reply.
Starting with the all-corners event for $S$, impose successively,
for $i=1,\ldots,b$, the condition
$$
               f(X(u))=f(X(u\oplus e_i))\quad\text{for every }u.
                                                                    \tag{3}
$$
Once all these conditions hold, every corner gives the same reply.

At step $i$ condition on all word pairs except the pair at $i$,
as well as the all-corners event for $S$ and (3) at earlier steps.
Whenever this conditioning has positive probability, the two
words at $i$ are still **independent and uniform on the same
nonempty set**. Indeed each membership test for $S$ uses just one
of these words. Each earlier equality compares two corners using
the same word at $i$, since they differ only at an earlier index.
Both choices of the word at $i$ face precisely the same tests.

For any remaining choice $w$ at $i$, its table of replies on the
other blocks is independent of the earlier selector bits by (3).
We can therefore set those bits to zero and consider just the
$2^t$ contexts $v$ on the $t=b-i$ later blocks. If there are at
most $N$ distinct reply tables as $w$ varies, the chance of (3)
at this step is at least $1/N$. This is the probability that two
independent tables coincide, bounded below by Cauchy–Schwarz on
their probabilities. The estimate is uniform over the conditioned
word pairs and so holds before they are revealed.

## Counting reply tables

Write $P_w(v)$ for the queried polynomial with these substitutions,
subtracting any threshold. Each later block is affine in its selector
bit. For a fixed reference word $w_0$,
$$
        P_w(v)-P_{w_0}(v)=
             \sum_{\substack{J\subseteq[t]\\|J|\le k-1}} c_J(w)
                      \prod_{j\in J}v_j .                         \tag{4}
$$
Indeed a surviving monomial must have used a coordinate of block
$i$, leaving at most $k-1$ later blocks. We used $v_j^2=v_j$.
This argument even allows sums of arbitrary real functions each
depending on at most $k$ blocks of the fixed partition, by
multilinear interpolation on their selector bits.

For a comparison, perturb the constant toward the tie answer by
less than the least nonzero absolute value on the finite input
cube. If all values vanish, any perturbation toward that answer
works. Thus all comparisons have strict signs. The $2^t$ values
are affine forms in the $D_k(t)$ coefficients in (4), with offsets
$P_{w_0}(v)$. In dimension $D$ the number of strict sign patterns
of $m$ affine forms is at most $\sum_{j=0}^D\binom mj$. Indeed
each region is convex, and a new hyperplane splits at most as
many old regions as the preceding planes cut out on this new
hyperplane. This gives the binomial recurrence, with one region
for no planes or in dimension zero. Redundancies can only reduce
the count. The sum is at most $(m+1)^D$ by listing the chosen
indices in increasing order and padding with zeros. Hence we may
take $N=2^{(t+1)D_k(t)}$.

For an exact answer the table is determined by its values at
selectors of weight at most $k-1$. Two such tables agreeing there
have difference (4) with all coefficients zero, by evaluating on
subsets in increasing order of size. Thus $N=M^{D_k(t)}$ suffices.

Multiplying the conditional bounds through the $b$ steps and
choosing a most frequent common reply costs at most $C_k(b)$
bits of $\log_2(1/p)$ per comparison. With exact answers it costs
at most
$$
        \left(1+\sum_{t=0}^{b-1}D_k(t)\right)\log_2 M
             =\left(\sum_{j=0}^{\min(k,b)}\binom bj\right)\log_2 M .
$$
Here the extra one inside the parentheses pays for choosing the
common reply. The resulting child again has an all-corners event
of at least the indicated probability. This is why the next
polynomial can depend arbitrarily on the transcript.

## A large set of pairs forces a peak

Suppose a leaf has $L=\log_2(1/p(S))\le d/4096$. Fix its output $s$.
Let $X$ now be uniform on the all-corners event for $S$. Couple
it to an unrestricted uniform tuple $U$ on $2d$ signs by the
[prefix coupling](threshold.md#width-of-a-large-part-of-a-cube).
The expected number of disagreements is at most $\sqrt{dL\ln 2}$.
Indeed the sum of expected binary entropy deficits in natural
units is $L\ln 2$, each deficit bounds twice the squared conditional
bias from $1/2$, and the coupling disagrees with probability the
absolute bias. Apply Cauchy–Schwarz over the $2d$ positions.

Choose a uniform row $R$ of $A\operatorname{diag}(s)$ independently,
writing $R_i$ for its blocks. The width of its responses among a
tuple's corners is exactly
$$
         W(X,R)=\sum_i|\langle R_i,X_i^0-X_i^1\rangle| .
$$
For $U$ each summand has mean at least $\sqrt{2n/3}$ by the
second and fourth moments of a sum of $2n$ independent fair signs,
as in the same width estimate. Since
$\mathbb E_R|\langle R_i,z\rangle|\le\|z\|_2$ by column
orthogonality, the expected change in width is at most
$$
    \sum_{i,a}\mathbb E\|X_i^a-U_i^a\|_2
     \le \sqrt{2b\sum_{i,a}\mathbb E\|X_i^a-U_i^a\|_2^2}
     \le \sqrt{8b}(dL\ln 2)^{1/4}.
$$
Consequently
$$
     \mathbb E W(X,R)
       \ge \sqrt{bd}\left(\sqrt{2/3}-\sqrt8(L\ln 2/d)^{1/4}\right)
       >\sqrt{bd}/3>2B .
$$
For some tuple and row, two corners differ by more than $2B$ in
their responses. Both follow that leaf, so its output fails on
at least one. Applying this to the path constructed above proves
(1) and (2).

## Example and scope

Take two single-sign blocks and the comparison $xy>0$. For a
fixed pair of $y$ endpoints, the two $x$ endpoints have identical
reply tables exactly when the $x$ endpoints coincide. This has
probability $1/2$. With that condition imposed, the $y$ endpoints
still have to coincide, again with probability $1/2$. Each common
reply retains probability $1/8$ of the original tuples. There is
no requirement that a single large product of word sets survive.

When $k$ reaches $b$, a function of all $b$ blocks can encode
arbitrary reply tables on the selector cube, and the count gives
no useful lower bound. For linear comparisons the
[product argument](threshold.md) gives a stronger bound. The
result here concerns observation depth only. On this known-template
family, $d$ individual sign observations suffice to identify the
input. The lower bounds therefore do not rule out near-linear
selection in the [supplied-table problem](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

# Six transmitted bits per side with coupled private draws

This internal Codex check supports the two binary constructions in
[state-edges](../state-edges/review.md) and the dependence examples in
[finite-matrix](../finite-matrix/review.md) at the [pinned revisions](inputs.sha256).
The local sampler below is a new observation for separate review.

**Verdict.** At $N=2$ the coupled construction saves one bit per side for the
unconditional covariance model in [the product theorem](../../lattices/finite-shifts.md#exact-product-frontier-at-fixed-header).
Keep independent sides, fixed grids and state laws, and the optimal uniform
scalar guarantees. Permit repeated shifts and dependent private draws within
a row or column. The [planned comparison](../../plans/finite-shifts.md) requires
pairwise independent shifts. Its seven bits per side remain necessary.

## One coordinate

In fine units put $M=(L-1)/2$ and write $2(x+M)=j+f$ with $-1/2\le f<1/2$. Let
$z=1/2+(-1)^j f$ and $\eta_h=(-1)^{j+h}$. A private trit $T$ selects
$K=j+\eta_T$ for $T=0,1$ and $K=j$ for $T=2$. Set
$$
 a_0=z^2/2,\qquad a_1=(1-z)^2/2,\qquad
 a_2=1-a_0-a_1,\qquad r_z=z(1-z)/2.
$$
The $a_i$ are the mesh probabilities in (24), indexed by which phase sees
the label change. Indeed for a fair phase $h$ independent of $T$,
substitution in the floor gives
$$
 e=-\eta_h/4-f/2+\eta_h\,\mathbf1_{\{T=h\}},\qquad
 \mathbb E[e\mid h]=-\eta_h r_z .
$$
Averaging the two phases gives mean zero and second moment $1/8$.
At the lower endpoint $j=1$. At the upper endpoint $j=2(L-1)$ and
the upward move has zero probability. Thus all mesh indices are legal.
At $f=-1/2$ the conditional means vanish. With identical mesh centers
$f=0$, reusing the same phase with independent draws gives covariance
$1/64$. A test only at ties misses this failure.

## Depending on another phase

For the first construction let $H,G$ be fair with agreement probability
$3/4$. Use the ordinary first rule at $H$. For the second coordinate let
$v=\Pr(G=g\mid H=h)$, equal to $3/4$ on agreement and $1/4$ otherwise.
At word $(h,g)$ the proposed move probability simplifies to
$$
 a_g\left(1+\frac{(2v-1)r_z}{v(a_0+a_1)}\right).
$$
Here $z,a,r_z$ refer to the second coordinate. The multiplier lies in
$[0,2]$ since $2r_z\le a_0+a_1$. At fixed $g$, averaging over $H$ restores
$a_g$ since the reverse conditional weights are also $v$. At fixed $h$,
the mean correction averaged over $G$ is
$\eta_h r_z/2$ since $\eta_g(2v-1)=\eta_h/2$. This cancels the old mean
$-\eta_h r_z/2$. The private coins are independent given the word, and
the first conditional mean depends only on $H$. Thus
$\mathbb E[e_1e_2]=\mathbb E[\mathbb E[e_1\mid H]\mathbb E[e_2\mid H]]=0$.

At $f=0,g=0$ the second move probabilities are $1/6$ and zero as $h$
varies. This requires an encoder using the extra phase. It preserves the
scalar law given $G$. The private mesh draw in (24) would be independent
of the entire word, which precludes this change. With 62 fresh phase bits
appended as proposed, the construction takes 64 transmitted bits on that
side. Even the support argument applies here at a single vector with every
$f=0$. Each conditional mean given the word projects to a nonzero mean
given its phase. Zero conditional and unconditional covariance make all
64 such means orthogonal to one another and to constants. This requires
at least 65 words.

## Coupling a pair of mesh draws

Use a common fair phase for both coordinates. Write $w,b,r_w$ for the
second set of parameters and $s$ for the product of the two signs
$\eta_h$, independent of $h$. For a joint trit law independent of the
word put $J_h=\Pr(T_1=T_2=h)$. Total covariance gives
$$
 2\mathbb E[e_1e_2]=s(2r_zr_w+J_0+J_1-a_0b_0-a_1b_1).
$$
Thus zero covariance is equivalent to
$$
 J_0+J_1=(\sqrt{a_0b_0}-\sqrt{a_1b_1})^2=(z+w-1)^2/4 .
$$

The proposed mixture works even for full mesh trits drawn before the
word. Mix their independent law with a law having at most one nonzero
mesh move. In the latter law assign masses $a_h$ to $(h,2)$ and $b_h$
to $(2,h)$ for $h=0,1$, with the remainder on $(2,2)$. Both move totals
are at most $1/2$. Give this law weight
$2r_zr_w/(a_0b_0+a_1b_1)$, taking zero for a zero denominator. The square
identity ensures the weight lies in $[0,1]$ and gives the required sum.
At $z=w=1/2$ moves are disjoint and the conditional covariance is
$-s/64$. This is where the support argument above loses its orthogonality.
An encoder can sample the nine cells with at most five fair bits in
expectation by interval refinement. After $b$ bits at most eight cells of
the binary partition can straddle cumulative boundaries.

### A local sampler for the same rate

There is also a way to keep each private trit a function of its own
center and preassigned coins. Take independent uniforms $U,V$ on the
unit interval and independent fair bits $C,D$, all private and independent
of the word. Set $T_1=0$ when $C=0$ and $\max(U,V)<z$, set $T_1=1$
when $C=1$ and $\min(U,V)>z$, and use 2 otherwise. Compute $T_2$ by the
same rule on $(1-U,1-V,D,w)$. Boundaries have probability zero.
The two squares give masses $a_0,a_1$ for the first trit and $b_0,b_1$
for the second. Both trits equal zero with probability
$(z+w-1)_+^2/4$ and both equal one with probability $(1-z-w)_+^2/4$.
Their sum is precisely the target. The two comparisons per uniform
against $z,1-w$ cost at most three fair bits in expectation per uniform
by the same partition argument. Including $C,D$ gives at most eight
expected private bits per pair. Both samplers charge comparisons and
precision to encoder work.

## The charged program

For each side use one uniform six-bit word. For masks 1 through 32
duplicate each parity of the masked word on a fixed pair of coordinates.
Distinct masks give uniform pairs by binary linear independence. Use
fresh private randomness per pair and vector, retaining the shifts across
rows or columns and both batches. The two entire sides use independent
randomness. The weight is encoded once. Different pairs within a vector
have zero covariance, and the construction handles each pair at every
legal pair of centers. In the notation of the product theorem this yields
$P=(m/8)I$ and $Q_i=4d^2 I$. The expected losses at any fixed legal maps
and header therefore agree with the original $N=2$ program.

With this convention preinstalled, the [paid decoder](../../lattices/rotation.md#one-weight-two-given-batches)
receives $16+m+64(4m+512)+12$ bits. The last 12 replace 14 under the
original convention. The decoder computes the parities, uses the same
scalar reconstruction and applies the same output inverse. No coupling
parameter travels. Choosing a convention adaptively would require
accounting for that choice. The least word length with coupling is open
in this check.

## Across the two sides

For $N=4$ with zero factors, zero targets and $m=d=1$, write each private mesh
offset as $S I$, a fair sign times an independent indicator with mean
$1/4$. All indicators are independent. Given $S$, averaging over the
indicator and shift gives error mean $S/16$ and second moment $3/32$ in
both alphabets. The sign can select a half of a private uniform quantile,
with fresh randomness inside that half. This implements ordinary scalar
mesh probabilities for arbitrary centers.

Use signs in the order weight 1, weight 2, activation 1, activation 2.
Under uniform signs of product $-1$, every triple is independent. Both
sides separately retain independent private draws and every cross-side
scalar pair is independent. In a block the four shifts are independent,
so conditional on the signs the four errors are independent. The mixed
fourth moment is $-1/16^4$. Hence
$$
 \mathbb E(w_1x_1+w_2x_2)^2
 =2(3/32)^2-2/16^4=575/32768 .
$$
Independent signs give $576/32768$. Distinct blocks have zero cross
expectation because only two coordinates per side occur in each mixed
term and the private blocks are independent. Applying the sign constraint
to 32 blocks of one column only and using fresh independent activation
draws elsewhere gives $(D_1,D_2)=(18-1/1024,18)$. The shared weight
remains unchanged. This shows the need to control dependence across
the entire sides even with independent transmitted words.

With independent sides and equal weight signs in each pair, opposite
activation signs in each pair, the within-vector covariances are
$1/256$ and $-1/256$. The sign product again equals $-1$, now for every
column. Both losses become $575/32$. This second failure violates the
within-vector covariance condition that the binary samplers preserve.

## Reproduction and scope

The [exact check](check.py) uses Python 3.11.15 and its standard library,
with no random seed. It tests 19 rational centers including both endpoints
and 361 ordered pairs per alphabet, all 496 mask pairs, and conditional
moments for the four-sign laws. From the checkout root run

~~~sh
r=artifacts/tc-followup/reviews/law-coupling
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
(cd "$r" && shasum -a 256 -c SHA256SUMS)
~~~

This checks a restricted part of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
The next question is whether five bits per side can preserve these
moments uniformly with coupled private draws. No numerical screens,
timings, external sources or general clipping and codebook claims were
checked. This is an internal AI check only.

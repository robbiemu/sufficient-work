# Independent audit of the clique and star curve

**Supported for the stated expected-loss ceiling.** I checked [formula (4)](../../coupling/signed/clique.md) at SHA-256
`e3860f0d38520867baa140f62efe24046451cdbeaec326500c823fa97c7f5a0c`,
the sampler and the examples against [the plan](../../plans/signed.md). This internal Codex AI audit pins the [inputs](inputs.sha256), including the signed directory manifest
`dd1e81652f227a2fcdeccc0b29d8bfdcbf5a8ba46238c0c34ada23df23233d44`.
The original replay matched byte for byte.

## Independent lower bound for all budgets

Let $T$ count the one bits among $n$ leaves and let $Y$ be the center bit. The raw squared output norms on a word are
$$
    T(T+n-2),\qquad T+nY+2TY.
$$
There are $T(n-T)$ leaf sums equal to one and $\binom{T}{2}$ equal to two. With $s=\sum p_i$, $r=\sum p_i^2$, the target norms squared are $A=(n-2)r+s^2$ and $B=r+2qs+nq^2$. Unbiasedness lets us subtract $A,B$ from the respective expectations. This gives exactly the constants $C_1,C_2$ in (4).

Each integer star output with mean $p_i+q$ has variance at least $f_i(1-f_i)$ for $f_i=p_i+q-\lfloor p_i+q\rfloor$, by multiplying the displacements from consecutive bounding integers. Summing gives $C_2+2L$. At or above that threshold consider prices $\lambda$ on the second loss. For integers $0\le j\le i\le n-1$, set $\lambda=i-j$. The pointwise bound $(T-k)(T-k-1)\ge0$ with $k=i$ at $Y=0$ and $k=j$ at $Y=1$ gives
$$
 D_1+\lambda D_2 \ge C_1+\lambda C_2+2is-(1-q)i(i+1)-qj(j+1).
$$
The $YT$ terms cancel. Subtract $\lambda b$ to obtain lower bounds on the first loss for every law under the ceiling.

Set $v=\min(qs,(b-C_2)/2)$. The desired overlaps $z_\ell$ can sum to $v$ because their lower endpoints sum to $L$ and the independent overlaps $p_\ell q$ lie in the intervals. With $0<q<1$, the conditional count means at $Y=0,1$ are $(s-v)/(1-q)$ and $v/q$ in decreasing order. Take $i,j$ to be their floors, each capped at $n-1$. When $q=0,1$, $L=qs$, so set both indices to the capped floor of $s$. Thus a zero-mass branch causes no division. In every case $\lambda(b-D_2)=0$ for the proposed draw.

Conditional on each occupied state, the prescribed leaf probabilities are in $[0,1]$, including deterministic leaves. A uniform shift sampled within that state preserves each prefix mean and every prefix difference is binary. The final prefix is one of its bounding integers. This gives equality in the count bound and recovers (4). The same draw serves both products.

Consequently the curve on its feasible domain is the maximum of the displayed affine lower bounds after subtracting $\lambda b$. All segment prices lie in $\{0,\ldots,n-1\}$, with intermediate supporting prices at corners. Every price above $n-1$ favors the left endpoint. The largest finite segment price is sharp when all means equal $1/2$, since the conditional counts start at $n,0$ and immediately enter $(n-1,n),(0,1)$. At a flat tie the sampler can spend more than the least second loss. For two leaves and all means $1/4$, it gives first loss $1/4$ at both second losses $1/2$ and $3/4$. The ceiling objective permits this.

## Decoder, work and boundaries

Switching a bit and its mean reverses the centered error on that input. The corresponding coefficient changes preserve each squared loss. The decoder needs just the common labels and the private columns. With $n=3$ and all means $1/3$, both constants are $2/3$, $L=0$, and $H(v)=1/3-v$ on $[0,1/3]$. The proposed singleton and pair mixture has $v=0$ and expected leaf pair count $1/3$. An independent center with one uniform leaf has $v=1/3$ and pair count zero. The equal mixture gives $(D_2,D_1)=(1,1)$. The six pairwise floors sum to $4/3$, below the attained total $2$. Including all fixed fields costs $2\cdot4\cdot7=56$ bits. With a separate private bit copying the first endpoint of each two-edge path, its mismatch there vanishes and the other mismatch equals the original violation. The shift vanishes and the fields cost $2\cdot10^2=200$ bits. This copy rule needs freedom to couple private labels.

With the statistics supplied, a value takes constant arithmetic including floors. The Python entry points recompute statistics. Two monotone breakpoint lists can be merged in linear work, while `knots` sorts its set. Each center branch has at most $n$ interior prefix discontinuities and hence at most $n+1$ words. `law` materializes these words in quadratic space. Checking each two-entry sum on each word takes at most cubic work. A single draw takes linear arithmetic with uniform randomness. These counts exclude exact number sizes, dense input reads and transmission. Arbitrary rational probabilities need not admit a fixed worst-case number of fair coin flips.

## Information needed

Pairing the complementary leaf sum with the star sum for each leaf gives Gram entries $(17/8,9/4,41/16)$ for both three-leaf rows in the note. The shared squared norm is $13/16$ and the fixed maps agree. The respective star minima $3/16,17/48$ straddle $1/4$. Swapping tasks and using a loose ceiling on the clique exposes this difference in the objective. On the original common feasible range the first optimum agrees. Thus the first three statistics can miss feasibility. No minimal dimension of an arbitrary statistic follows.

For $n=d+1$ a small change to the constant coefficient preserves the opposite endpoint signs around each simple root. The resulting $n$ separate intervals account for all roots. The sole root above $1/2$ moves since no point can solve both equations. This changes $L$. Newton's identities fix the first $d$ sums, and for $n\le d$ they determine every coefficient instead. For a rational check at $d=3$, the lists $(1,5,8,12)/21$ and $(2,3,10,11)/21$ match through cubes but give star minima $30/49$ and $76/147$ at $q=1/2$. The [replay](check.py) also checks degrees two, four and five.

## Verification and scope

The independent replay enumerates integer counts separately for each center state. For each price it subtracts a common integer multiple of the count from both raw priced norms, takes the two minima and restores that multiple of $s$. Slopes through $4n$ cover $n-1+\lambda+2i$ above. Intersections on the upper envelope check that the candidate grid contains every active knot. The decoder check evaluates every pair sum directly from the returned word masses. Quarter-grid means with two through five leaves give 1,230 profiles up to leaf permutation, 1,914 active knots including left endpoints and 4,890 decoded laws. Extra cases include seven leaves with centers as close as $2^{-70}$ to a clamp. See the [output](check.txt).

This settles the specified clique and star subfamily of the [fixed-axis OP4 model](../../coupling/words/README.md#model) with adjacent ternary rounding, a joint sender and ceilings on expected squared errors. This audit leaves the general signed-minor criterion to a separate review. It gives no optimization over transforms, free quantizer design or prescribed within-block laws. A follow-up is whether two distinct center bits still allow a short list of prices independent of the means.

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/coupling/signed
r=artifacts/tc-followup/reviews/clique
shasum -a 256 -c "$d/inputs.sha256"
shasum -a 256 -c "$r/inputs.sha256"
for p in "$d" "$r"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~

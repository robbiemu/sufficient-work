# Finding a hidden Walsh center by comparing whole fibers

Let $d=2^k$. In bits the input is
$$
 M_{ij}=a_i+c_j+x_i\cdot y_j+E(x_i,y_j),
$$
where the labels on each axis run through $\mathbb F_2^k$ once, the signs and labels are hidden and at most $Kd$ error bits are one for a supplied integer $K\ge1$. Suppose each row and column of $E$, in its true coordinates, has Walsh spectral norm at most $K$. This holds for a sign Hadamard by [orthogonality](trade_rank.md#why-the-changed-signs-have-a-short-affine-expansion). Only scalar entries of $M$ are available.

**Claim.** In $d\,\mathrm{poly}(k+1,K)$ deterministic operations one can either read the whole table when $d$ is polynomially bounded in these parameters or find a signed, permuted Walsh table within $(K+12e)d$ entries of the input, $e=100K$. The scan already gives the required reconstruction. The alignment step of [the earlier proof](area_alignment.md) no longer needs a bound on the number of distinct error patterns.

## Budget and sampling

Set $D=10^4(k+1)^2$, $\tau=d/D$, $R=2KD+1$ and $\beta=1/(KD)$. Call a line light if it has at most $\tau$ changes and usable if it has at most $d/100$. On each axis at most $KD$ lines fail the first test and at most $e$ fail the second. Assume $d>16(R+8e+2)(k+1)$, using the scan otherwise. Reserve disjoint sets of at most $k+1$ **selected** rows in each of $R$ attempts, including an anchor. All other reads leave rows available, even if an entire line was read. More than half the attempts select only light rows, counting an aborted attempt by the rows selected before aborting.

For each $p\le k$ use a multiset $S_p$ of polynomial size on $p$ bits with absolute nontrivial character averages at most $\beta$. Over a binary field of size the least power of two $q\ge(k+1)/\beta$, take the bits $\ell(b a^i)$ for $0\le i<p$, for all field pairs $a,b$ and one fixed nonzero binary linear functional $\ell$. A nonzero polynomial of degree below $p$ has fewer than $p$ roots. At other $a$, averaging over $b$ gives zero. A field can be built even by trial division on monic polynomials in time polynomial in $q$. At $p=0$ the singleton suffices. A function of spectral norm $L$ has sample error at most $\beta L$ on every translate. For any line of error bits its average on the fibers of a surjective affine label map has norm at most $K$ as a function of the labels. Averaging kills characters nonconstant on a fiber and retains the others up to signs.

## Limiting errors on both sides of a bucket

Start at any unreserved anchor. After selecting $p$ further rows, read the panel in full and label columns by their observed $p$ bits relative to the anchor, taking differences modulo two. In an attempt selecting only light rows assume inductively that the $p$ true row differences from the anchor are independent. Ideal labels are then a surjective affine map of true column coordinates. Write $u=2^p$, $h=d/u$, $I_z$ for the ideal fiber of size $h$ and $O_z$ for the observed one. Let
$$
 \xi_z=(|O_z|-h)_+/h,\qquad o_z=|I_z\setminus O_z|/h .
$$
Only $\xi$ needs to be computed. Its uniform mean is at most $(p+1)/D$ since each erroneous label adds at most one excess representative. On **any** translate of $S_p$ the average of $o_z$ is at most $(p+1)(1/D+\beta K)$ by the line estimate and a union bound. Choose a translate minimizing the sample mean of $\xi_z$. Its mean is bounded by the uniform mean by averaging over translations. Even direct search costs $u\,\mathrm{poly}(k+1,K)$. When $p=k$ minimize the mean of $\sum_{v\in\{0,e_1,\ldots,e_k\}}\xi_{z+v}$ instead, obtaining at most $(k+1)^2/D$ on each required translate. Here $e_i$ is a coordinate vector.

Take the first $h$ representatives in an observed bucket, padding with arbitrary bits if short. At most $h(o_z+\xi_z)$ of the ideal representatives are missing from the resulting list. Compare the count of ones on row $i$ relative to the anchor with the ideal count on $I_z$. Dividing absolute count error by $h$, its sample mean for **every** usable row, including those chosen after seeing the sample, is at most
$$
 (p+1)(1/D+\beta K)+(k+1)^2/D+1/100+1/D+2\beta K < 1/50.
$$
The last three terms bound the row's and anchor's own errors on ideal representatives. The estimate holds separately for every required translate at $p=k$. Controlling incoming representatives through excess matters. An outgoing-error bound alone does not control which observed addresses an algorithm reads.

## Increasing the dimension

For $p<k$ take any $u+e+1$ unreserved rows as candidates. They exist by the size condition and $u\le d/2$. For each, read the selected lists on the chosen translate. Compute the smaller of the zero and one fractions **within each list** and average these minima. Choose the first candidate with average above $1/4$, reserve it and increase $p$ by one. Abort if there is none.

Ideally this statistic is zero for a dependent difference and $1/2$ for an independent difference, because the corresponding affine bit is constant or balanced on each fiber. Taking the smaller fraction is 1-Lipschitz in the fraction of ones. Thus every usable row is classified correctly. Only $u$ physical rows have dependent differences, and at most $e$ are unusable. A candidate passes. In an all-light attempt the selected candidate is itself usable, so induction continues. This reasoning also rules out aborts in an all-light attempt. Reading whole lists is affordable since
$$
 (u+e+1)h\le(e+2)d .
$$
For example at $d=16,p=2$, ignoring errors, a dependent row has counts in $\{0,4\}$ and an independent row has count 2. Pooling counts across buckets could make a dependent row look balanced. The rule takes the minimum first.

## Decoding and comparing attempts

At $p=k$ read the singleton lists on the indicated translates for all rows. Relative to the ideal anchor the row formula has the form $b_i+u_i\cdot z$, where the $u_i$ are a permutation. Majority on the paired differences at $z,z+e_j$ gives each linear bit since the two error fractions sum to less than $2/50$. A final majority gives the constant. Complete duplicate labels to a permutation arbitrarily, spoiling at most $e$ more rows. At most $2e$ signed row labels are now wrong.

Use the completed row labels and signs to decode every column by the same paired majorities on $S_k$. On each translate at most $2e(1/d+\beta)$ of the accesses are wrong from the labels, by the norm-one expansion of a singleton. On a usable column add at most $1/100+\beta K$ for its own errors. These bounds still sum to less than $1/4$. Complete the columns to a permutation as before. The coordinates are affine changes of the original ones, since the panel differences are independent, so the spectral estimates survive the change. The ideal signs absorb the affine offsets.

Use the [pairwise compatibility test](area_alignment.md#choosing-one-candidate) with $8e+1$ disjoint affine bases, checking at most $4e$ disagreements on each axis. The size condition allows these bases to be chosen greedily. Count aborted attempts in the denominator and each successful attempt as compatible with itself. Every two all-light attempts pass. A candidate passing with more than half of all attempts passes with some all-light one. Hence it agrees with the planted center except on at most $6e$ lines on each axis, giving the claimed distance. All loops, comparisons and sample generation cost $d\,\mathrm{poly}(k+1,K)$ in total.

# Why overlapping windows can all lose the same bits

The loss of $\log\log T$ in [the spine argument](spine.md) is sharp for
its entropy and conditional independence estimates, even using every window
of the same run. Here is a limitation of the proof method. It leaves the
two-logarithm bound for scalar entry probes open.

Keep the independent private permutations and a fixed positive integer
input of the [signed product problem](spine.md#one-window-of-the-private-transform).
Allow extra one-bit observations of intermediate sums, specified below.
For every sufficiently large dyadic $T$ there is a fixed observation
sequence of length
$$
 q=O\big(T(\log T)^2/\log\log T\big)
$$
that determines the exact product on **every** draw. The input can satisfy
the few-repeats estimate of the spine proof. The sequence has all the
following properties.

* At every prefix it satisfies both [private path bounds (1)](private-paths.md#the-table-and-the-information-in-a-probe),
  including the per-reply mismatch estimate. The nonpositive contribution
  of each match to total correlation is asserted only for $s\le k$.
* At completion it satisfies (2)–(9) of [the spine proof](spine.md)
  with $B=0$ for every window. In particular, all the conditional entropies
  $a_w$ vanish. The tail factorization and the specification of its
  conditional law by the indicated side information also hold.
* In the two-draw experiment, averaged over starts and output strings,
  the empirical entropy of the difference falls from $\Omega(\log T)$ to
  zero. The average drop at any one step is $O(\log T/\log\log T)$.

The additional observations combine many physical paths. A variant at
the end makes them functions of the raw table alone. Neither construction
gives an algorithm with the scalar access required by [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## One small residue per layer

Use one core, $n=T$, $D=\lfloor(\log T)/2\rfloor$, $h=T/2^D$,
$m=\log h$. Logs are base two. Write $f_t$ for the vector after $t$
binary layers, before the final moving-label Walsh. Take a fixed
$f_0=x\in\{1,\ldots,T\}^T$ and all positive signs. Every entry of every
$f_t$ has absolute value at most $T^2$. Set
$$
 k=\lfloor\log(D/\log D)\rfloor,\qquad
 b=\lceil(2\log T+2)/k\rceil,\qquad P_a=1+a\,k!\,2^b
 \quad(1\le a\le k).
$$
These integers are pairwise coprime. A common prime divisor of $P_a,P_c$
would divide $a-c$ and hence $k!$, which is impossible. Their product
exceeds $2T^2$, and each needs $O(m/k)$ bits, since
$k\log k=o(m/k)$. Use the periodic schedule $p_t=P_{1+((t-1)\bmod k)}$.

Make the following observations in order.

1. For every $k$-periodic word $z$ truncated at $D$ and every input
   word $u$, put $v=u\oplus z$. Read the full route permutation $\Gamma_{u,v}$
   on the moving labels. These are genuine scalar probes. Use all
   moving labels for this $u$ and the $m$ final Walsh basis rows at this $v$,
   removing the known factor $(-1)^{u\cdot v}$. This costs $Tm2^k$ bits.
2. In increasing order of $t=1,\ldots,D$, read each entry of
   $f_t\bmod p_t$ in fixed-length binary. These extra bits cost
   $O(TDm/k)$ in total.
3. Read $f_D$ exactly in $O(Tm)$ additional bits. The known final
   Walsh gives the product.

For a bit in steps 2 or 3 give it an output string $v^*$ extending the
actual output prefix of its coordinate, padding with zeros. For the label list of
the spine proof assign each such bit a fixed input column and final
Walsh row. The addresses can even be distinct. At any $v^*$ there are
at most $\sum_{t=1}^D (T/2^t) O(m/k)+O(hm)=O(Tm)$ extra bits and
$T(h-m)$ unused addresses. The address is only a label for the extra
observation. Its answer is the specified bit of a sum.

Fix a window starting at $i$ of length $s$ with output bits $w$. As in
the two earlier proofs, $A$ contains the layers before $i$, $U=\Pi_i$,
$M$ the successive restricted layers inside the window after $U$, and
$R_w$ those layers together with the tail at $w$. A string is a match
if its bits $i+1,\ldots,i+s$ equal $w$.

**Propagation.** Given $M$ and the residue observations through $i+k$,
if $s\ge k$ we can recover $f_{i+k}$ along the first $k$ bits of $w$.
Indeed, for each $j=1,\ldots,k$ propagate the observed residue of
$f_{i+j}$ along this prefix to depth $i+k$ using the given permutations
and the integer Walsh operations, modulo $p_{i+j}$. All the needed
ancestors are on the successive restricted slices. The $k$ resulting
residues determine each integer uniquely in $[-T^2,T^2]$. Propagate
exactly along the rest of the window.

For example, with moduli $3,5$ and a known bound $14$ on the absolute
difference of two values, the first shared residue makes the differences
multiples of three. A subsequent Walsh sum of two such differences is
still a multiple of three. Sharing the next residue forces it to be a
multiple of fifteen and hence zero. Repeating modulus three would allow
a difference of six.

## Checks at every transcript prefix

For the [private path inequalities](private-paths.md#the-table-and-the-information-in-a-probe)
fix any preceding transcript $P$ and disclose $A,R_w$. During step 1 a
matching reply depends on at most one input group of $U$ by the actual
path rule. For a matching reply in steps 2 and 3 there are three cases.

* If $s\le k$, fix a line of $U$, specifying an output prefix $v_{\le i}$
  and input suffix $u_{>i}$. Choose a periodic $z$ with
  $z_{i+1:i+s}=w\oplus u_{i+1:i+s}$, possible since these positions have
  different residues modulo $k$. Set $u_{\le i}=v_{\le i}\oplus z_{\le i}$.
  By bijectivity the routes in step 1 for this $u,z$ cover every input
  label of the line. Invert the disclosed tail and window permutations
  and use the known prefix to obtain the whole line. This recovers $U$.
  Thus the matching reply is determined. A periodic **output** word alone
  would fail here. For example, at $i=k,s=k,w=0^k$ it could never visit
  a nonzero earlier output prefix.
* If $s>k$ and $t>i+k$, all residues through $i+k$ were read earlier.
  Propagate to $i+k$ and then use the disclosed permutations along $v^*$
  up to $t$. Again the matching reply is determined.
* If $s>k$ and $t\le i+k$, the matching reply $Y$ can carry dependence,
  but it is determined by the layers through $i+s-1$. Thus
  $$
  I(U;Y\mid P,A,R_w)\le H(Y\mid P,A)
   =\sum_{j=0}^{s-1} I(\Pi_{i+j};Y\mid P,\Pi_{<i+j}).
  $$
  This also bounds the increase in conditional total correlation.

The other matches contribute at most zero to conditional total correlation
and at most one bit to the information term. For a mismatch after $\ell$
agreeing bits, additionally disclose all layers through $i+\ell$.
At any cut after $p$ layers, each observation given those layers depends
on at most the remaining subtree with its own first $p$ output bits.
For a sum observed at depth $t\le p$ it is already known, and for $t>p$
all summands have that same output prefix. Consequently the subtrees
remain independent given the disclosed layers and the preceding
transcript. The later part of $R_w$ lies outside the current subtree.
This proves exactly the mismatch estimate (2) of the private path proof.
The charge at layer $i+j$ from a mismatch or the last match case
occurs only if at least $j$ output bits agree. Its probability over $w$
is therefore at most $2^{-j}$ with both cases combined. The other matches
cost at most $2^{-s}$ bits on average for the information term.
Averaging and adding gives its (1) for any stopping prefix of the fixed
sequence. The order matters here.

## Checks for the common slice

Now take the completed transcript $\tau$ and let $L$ be the list of
labels after $U$ on matching addresses as in [the spine proof](spine.md).
Put $W=(\tau,A,L)$. If $s\le k$, the covering routes in step 1
supply every entry of $U$ from the list $L$ and the known prefix $A$.
If $s\ge k$ use propagation instead. In both cases $W,M$ determine
the window output $Y$, so $a_w=0$. This holds simultaneously for every
window, even if several slices are requested together.

For the stronger tail assertion fix the transcript and disclose all
layers through the window. The cut argument above factors the remaining
law by output string on the window. In the selected tail the genuine
probe constraints use only $W,M$, which route the listed labels to
the cut. For the extra observations beyond the cut, $Y$ specifies their
whole input, and all earlier observations are fixed. Thus the same
$W,M$ specify the conditional tail law. Adding labels for the extra bits
causes no problem, since they are fixed by $\tau,A,U$.

The layer entropy budget and (2), (3) of the spine proof use only
independence of the original layers, the bit count and the definition of
the lists. Equations (5)–(9) then apply directly to the two conditional
draws. Indeed, for **any number of draws** sharing $W,M$, at depth
$i+\ell$ on the selected prefix, every pairwise coordinate difference
is divisible by
$$
 \prod_{j=1}^{\ell}p_{i+j}\qquad (1\le\ell\le\min(k,s)).
$$
This follows by the same residue propagation. In particular the
differences vanish by step $k$ when $s\ge k$, whatever the other
windows require.

## The losses add up across the same run

Choose $x$ by [the repeat estimate (12)](spine.md#ensuring-few-repeats-under-conditioning)
with maximum atom $1/T$ and averaging. For this fixed input the expected
repeat count at every layer is at most $T/16+o(T)$ over the private
permutations. Take $s=\lceil4\log D\rceil$, $r=2^s$, and average
$e_\ell$ of the spine proof over all $D-s+1$ starts and uniform $w$,
writing $\bar e_\ell$ for the result.

For $1\le j<s$, the mean of $d_j(w)$ over these choices is at most
$2^{-j}q/(D-s+1)$ by (2). Thus the mean of $2^jD_j$ in (6) is
$O(q/(D-s+1))$ since $a_w=0$ and the tail weights sum geometrically.
Using (3), (8) and (9) gives
$$
 \begin{aligned}
 \bar e_1&\ge (15/16-o(1))m,\\
 \bar e_\ell-\bar e_{\ell+1}
 &\le O\big(\log(2m)+q/(T(D-s+1))\big)=O(m/k)
 \qquad(1\le\ell<k),\\
 \bar e_k&=0 .
 \end{aligned}
$$
Here $mq/(rT)=o(m)$ and $q/(T(D-s+1))=O(m/k)$. In particular
$\Omega(k)$ different steps have an average drop of order $m/k$.
The net loss is of order $m$ even though
$(q+B)/(T D)=O(m/k)$ and $B=0$. No estimate replacing the factor $s$
in (10) by an absolute constant can follow just from the properties
checked above.

## Making the extra sums functions of the supplied table

There is a version with the same raw table distribution in which the
extra observations do not depend on a hidden choice of moving labels.
At each layer except the last, set the permutation on the bit-zero
input of each Walsh pair to the identity and leave the bit-one input
uniform. Keep both final-layer permutations uniform. All free choices
are independent.

To see the law is unchanged, process the original layers forwards.
After each pair permute both output lines by the inverse of its current
bit-zero permutation. This commutes through the Walsh pair and is
absorbed by precomposing the two next line permutations with the reverse
relabeling. The relative bit-one permutation is uniform, and all future
permutations remain independent uniform conditional on the processed
layer. Omit this operation at the final layer.

For $t<D$ a route with input prefix $0^t$ reaches depth $t$ with its
starting label unchanged. Fix a suffix $u_{>t}$ and the continuation
$v^*$ of the requested output prefix. For an entry of $f_t$ at label
$a$, read the full destination label of this reference column at $v^*$.
Sum the input values of all columns with that suffix reaching the same
destination at $v^*$, weighted by
$(-1)^{u_{\le t}\cdot v^*_{\le t}}$. This gives precisely the requested
entry, since the remaining path on labels is a common bijection.
Destination labels are functions of the raw table by the Walsh basis
reads. At $t=D$ use inversion of the public final Walsh. This describes
what an extra bit measures. Reading all these routes is not charged as
one genuine probe.

The checks above also work in these coordinates. In the entropy
definitions replace the maximal layer entropy by $V/2$ except at the
last layer, retaining the corresponding $2^{-j}$ fraction on a
restricted slice. In (8) use the free bit-one permutation in each
initial pair and allow all $E_i$ repeats on those lines, giving a
repeat term $2m\mathbb E E_i/T$ and still $\bar e_1=\Omega(m)$.
For (9) a single free permutation $P$ gives the sum $X\pm P G$.
If $X$ has larger empirical entropy, reorder the sum by $P^{-1}$
before applying the coding estimate, obtaining $P^{-1}X\pm G$
with the same empirical entropy. Inverting the free permutations
selected this way preserves their conditional joint entropy, since
the line choices are fixed given the current differences. At the
final layer the original proof applies. The repeat estimate still
uses invertible prefixes.

**What is missing for scalar probes?** A bit of the displayed sum can
use all $2^t$ input strings on one suffix. A genuine scalar probe on a
matching path is a function of a single input group after the specified
disclosures, even *without* the preceding replies. Our extra bits pass
the information checks by using earlier observations. Can one exploit
this single-path dependence before conditioning on the earlier replies
to exclude the simultaneous residue constraints?

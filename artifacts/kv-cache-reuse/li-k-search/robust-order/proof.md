# A certified output from a paid approximate score order

Use original finite BF16 keys and values in dimension 128. One or more query heads share a K/V sequence. The physical query is $2^{-133}Q$ for an arbitrary supplied signed integer vector $Q$. Native BF16 queries are a special case. Write $K_i$ for the integer key in the same lattice, $A_i=Q^\top K_i$, and $S=2^{266}\sqrt{128}$. The dense attention weights are proportional to $\exp(A_i/S)$. Let $o$ be their normalized mean value and $M$ their normalized value RMS in Euclidean norm. The protocol returns an actual binary32 vector $x$ with $\lVert x-o\rVert_2\le0.039M$ on every nonempty prefix. Its effective query cost depends on the purchased geometry.

## A one-dimensional order with an interval of score corrections

At sealing time sort by $t_i=K_{i0}$, then the exact sum of coordinates, then chronological ID. Let $u=(1,\ldots,1)$ and let $K_*$ be the first key in this order. Write

$$
 r_* = K_*-t_*u,\quad h_i=(K_i-t_iu)-r_*,\quad
 A_i=\alpha t_i+Q^\top r_*+Q^\top h_i,\quad \alpha=\sum_j Q_j .
$$

Coordinate zero of $h_i$ vanishes. On a dyadic range publish minima and maxima of the other 127 coordinates, rounded outward to signed bytes on a common power-of-two scale. For signed scale-free integers $m_j,M_j$ and the stored shift $b$, the reader gets
$2^b m_j\le h_{ij}\le2^b M_j$. It purchases the original reference key through the permutation. Adding $Q^\top r_*$ to the sum of coordinatewise minima and maxima of $Q_j$ times the purchased endpoints gives integer bounds $l,h$ on the *entire correction* $Q^\top(r_*+h_i)$.

On a rank range with endpoint anchors $t_a,t_b$, set
$P_-=\min(\alpha t_a,\alpha t_b)$ and $P_+=\max(\alpha t_a,\alpha t_b)$. Every dot lies in $[P_-+l,P_++h]$. At least one row has dot at least $P_++l$, since the larger nominal endpoint is represented by a real row. A child can intersect its interval with a paid parent interval. The bounds permit arbitrarily many sign inversions among adjacent true scores. Only $t_i$ is sorted. A range becomes eligible to reuse its correction bounds on all descendants when $32(h-l)\le S$. The implementation compares integers against $\lfloor S/32\rfloor$.

The packed tree stores boxes down to 64 ranks. When child bounds are still needed below a nonpassing 64-rank range, the reader purchases original keys through their rank IDs, computes the exact extrema in that subrange, and caches those purchased rows. A chronological root shorter than 64 uses this exact path from the beginning. Exact bounds have their true maximum as a witness.

## Reference without a dense maximum

Start from the purchased root ranges. Keep the greatest witnessed lower maximum $V$ found so far. While the greatest active upper dot exceeds $V+\lfloor S/32\rfloor$, subdivide that range, buy its children, and update $V$. Let $R$ be the greatest upper dot upon exit. The ranges cover every row, and each witness comes from an existing row or its proven lower bound. Thus

$$
       V\ \le\ \max_i A_i\ \le\ R,\qquad 0\le R-\max_i A_i\le S/32 .
$$

A passing correction-width range can never require a reference split once it is the greatest upper, because it has its own witness within $S/32$. True weights may be normalized using $R$ even when it differs from the exact maximum. Set $p=\operatorname{bitlength}(n)+32$, $W_i=2^p\exp((A_i-R)/S)$ and $D=\sum_iW_i$. Then $D\ge2^p e^{-1/32}>(31/32)2^p$. This lower bound is independent of the total score span.

For any paid dot interval, cap its upper dot at $R$. Use the reviewed deficit routine to get a lower integer tick on its lower endpoint. For its upper endpoint add two to the routine's result and cap at $2^p$. These $L,H$ satisfy $L\le W_i\le H$ throughout the interval. The routine first compares the integer deficit with a cutoff proportional to $p$ in physical score units. Only the remaining bounded exponents enter its integer approximation. It uses polynomial bit work in the supplied operand width and $\log(n+1)$, including on inputs with enormous negative scores. [Reviewed numeric issuer](../../rolling-pilots/length-scaled-regions/dyadic/issuer-proof.md)

## The output certificate

For $L,H$ choose $c=\min(2L,\lfloor\sqrt{LH}\rfloor)$. When $L=0$ set $e=H$. Otherwise use the ceiling of the greater of $(c-L)^2/L$ and $(H-c)^2/H$. Convexity of $(z-c)^2/z$ gives $(W_i-c)^2/W_i\le e$ on each range. Put $U=\sum_B|B|H_B$, $A=\sum_B|B|c_B$, and $E=\sum_B|B|e_B$. From exact signed interval sums form $y=\sum_Bc_B\sum_{i\in B}v_i/A$ when $A>0$. As in the reviewed monotone result, centering at the *true* $o$ and applying weighted Cauchy–Schwarz gives $\lVert y-o\rVert\le\sqrt{UE}\,M/A$. The rowwise domination $c_B\le 2W_i$ bounds the binary32 rounding error by $\sqrt{U/(65536A)}M$, including subnormal coordinates. The latter uses the minimum nonzero BF16 magnitude $2^{-133}$. A zero RMS implies all values are zero. All sums and the final ties-to-even word selection use exact integer or rational operands. The inherited integer test checks

$$
       \frac{\sqrt{UE}}{A}+\sqrt{\frac{U}{65536A}}\ \le\ \frac{39}{1000}.
$$

A passing reader sums only intervals with nonzero coefficient through the stored checkpoints and any needed original signed values. A failing test subdivides a refinable interval with largest $|B|e_B$. This stage starts with the reference frontier and never reads an uncharged key, value, score, or ordering. [Signed RMS argument and rounding](../alternatives/prefix.md) · [Independent review](../review/monotone/review.md)

## Why refinement terminates, and when it is polylogarithmic

Within each maximal passing correction-width range, orient the ranks so $\alpha t_i$ is nonincreasing. Set $\zeta=1/16384$. Freeze a descendant of length $s$ beginning at one-based rank $a$ in this local orientation when $s-1\le\zeta a$. Other ranges can split down to original singletons. For this argument ignore the optional dense budget and consider a completely frozen cover. Treat any remaining exact singleton as its own range. For a passing range with correction $[l,h]$ define the descending ideal sequence $Z_i=2^p\exp((\alpha t_i+h-R)/S)$. For an exact singleton set $Z_i=W_i$. Write $F=\sum_i Z_i$ and $k=31/32$. Rowwise $kZ_i\le W_i\le Z_i$, since $e^{-1/32}>k$, so $F\ge D$. Put $\gamma=n/F<(32/31)2^{-32}$.

Within a frozen cell let $Z_f,Z_b$ be its first and last ideal weights. For any height whose superlevel set in a local sequence ends at rank $r\ge1$, extending it to the final cell endpoint or shortening it to the previous endpoint changes its count by at most $s-1\le\zeta a\le\zeta r$. A height with no members keeps zero count. Integrating over heights and then summing ranges yields

$$
 \sum_B |B|Z_f\le(1+\zeta)F,\quad
 \sum_B |B|Z_b\ge(1-\zeta)F,\quad
 \sum_B |B|(Z_f-Z_b)\le2\zeta F.
$$

In the actual clipped, rounded cells $H\le Z_f+2$ and $L\ge k Z_b-2$. Parent intersections improve these inequalities. Hence $U/F\le1+\zeta+2\gamma$ and $A/F\ge k(1-\zeta)-2\gamma$, using $c\ge L$.

For the residual use $g(x,y)=(x-y)^2/x$ on $x>0,0\le y\le x$. Since $L\le c\le\sqrt{LH}$, both unrounded endpoint errors are at most $g(H,L)$. For the lower endpoint, $(\sqrt H-\sqrt L)^2\le g(H,L)$. When $L=0$ the bound is exact. The partial derivative of $g$ in $x$ is between zero and one. In $y$ the derivative is between minus two and zero. Therefore
$e\le g(Z_f,kZ_b)+7$, allowing two ticks on each endpoint and one for the ceiling. For $d=(Z_f-Z_b)/Z_f\in[0,1]$, use $d^2\le d$ to get

$$
 g(Z_f,kZ_b)=Z_f(1-k+kd)^2
       \le (1-k)^2Z_f+(2k-k^2)(Z_f-Z_b).
$$

Consequently $E/F\le (1-k)^2(1+\zeta)+2\zeta+7\gamma$. Substitution into the actual predicate gives less than $0.038188$, including output rounding. The exact rational comparison is executable. Thus even with unordered true scores the heap cannot run out of refinements before a valid output exists. [Exact constants and edge cases](edge_checks.py)

At depth $j$ of a balanced passing range the rank cells have equal size $s$. A nonfrozen cell must start at $a<(s-1)/\zeta$. There are at most $\lceil1/\zeta\rceil$ such cells at that depth. Hence one passing range needs $O(\zeta^{-1}\log(n+1))$ internal splits in the worst case. With all large roots passing their initial box, the reference search needs zero splits and the whole binary forest has $O(\zeta^{-1}\log^2(n+1))$ interval work before numeric and word-size factors. Restoring a signed range uses at most two checkpoints and $O(g)$ original value rows with spacing $g=64$. Short chronological roots contain at most 63 rows in total. These and one reference key per large root stay within the implemented original-key budget. The conditional query work and line count are polynomial in the operand width and $\log(n+1)$ at fixed dimension and tolerance. Larger worlds need correspondingly enlarged row IDs and addresses. The implementation uses 32-bit row IDs and 64-bit addresses.

When large roots have wide residual boxes, the algorithm is adaptive with no data-uniform sublinear guarantee. It can descend through many boxes, then switch to a fully purchased dense completion when the next distinct original key would exceed $\max(256,\lfloor n/8\rfloor)$. The successful prefix of the attempted computation remains in the address bill. Dense lowering and binary32 emission on original rows satisfy the same tolerance. No query uses a future head or a later cache prefix to choose its sort direction.

## A full-rank example and a failure

In the published 65,536-row shuffled cycling-axis path, sorting by $t_i$ with the sum tie-break recovers path order. Before a cycle finishes, every coordinate is either the current positive BF16 scalar or its predecessor. Coordinate zero advances first. Thus $r_*=0$ and each remaining residual in physical units lies in $[-2^{-10},0]$ throughout this prefix. The shared-byte exponent represents both endpoints exactly. Consequently the initial correction-width gate passes whenever $\sum_{j>0}|q_j|\le32\sqrt{128}$, for physical query $q=2^{-133}Q$. In particular every sign pattern passes when $|q_j|\le2$ for $j>0$, with no constraint on $q_0$. There are positive and negative true score steps for every strict mixed-sign pattern. At a large positive or negative $q_0$ the total score span can be arbitrarily large in the integer-query model although this paid width test still passes. The first 129 keys establish affine rank 128. The previous slope test on this exact root admits only the nonnegative or nonpositive orthants. [Original fixture and slope analysis](../alternatives/README.md)

For a false rejection, use $q=(0,128,-128,0,\ldots,0)$ in physical units and set $k_{i1}=k_{i2}=(-1)^i$. Give $k_{i0}$ strictly increasing representable values. Every score is zero. Each 64-rank box, however, can combine the high first residual and low second residual from different rows. The implemented reader spends its cap attempting to narrow the maximum and switches to dense. A common correction bound discards correlations. Flat true scores alone do not imply cheap discovery with this particular index. [Executable counterexample](edge_checks.py)

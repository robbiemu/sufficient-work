# When a shared flat mask costs as much as exact products

We answer part of the two-flat question in the [supplied handoff](../../records/80ffd7ef-43bd-4a1c-8122-18d78e207c60.md). The handoff exhibited the mixed placement and the transfer to arbitrary products. Here we keep the local product order within a factor two of the actual block width, even for a small minority, and give a converse. These are **deterministic scalar-probe** comparisons with all setup counted. The algorithmic direction also has a charged version.

## A family with both directions

Take $t$ dyadic and large, $B$ the next power of two at least $t\log_2^6(2t)$, and $d=Bt$. Use public block addresses and aligned row addresses. All inner tables $A_b$ are arbitrary, independent, unknown raw sign Hadamards of order $t$. The supplied table is
$$
 M[(a,y),(b,j)]=\sigma_{a,y}W_B[a,b]A_b[y,j]
$$
where $W_B[a,b]=(-1)^{a\cdot b}$ in binary and the row signs are arbitrary. No preprocessing or circuit is supplied. Fix $0<\alpha<1/2$, $s=\lfloor t^\alpha\rfloor$. Take one all-positive flat input and a second flat input with exactly $s$ sign reversals per block in the first $B/2$ blocks and exactly $t-s$ reversals in every other block. Even the exact physical positions can be fixed in advance.

**The following statements are equivalent across dyadic orders.**

1. One shared mask meeting [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for just this prescribed pair takes $\widetilde O(d)$ scalar reads in the worst case.
2. All row sums $A\mathbf 1$ of an arbitrary supplied sign Hadamard of order $r$ take $\widetilde O(r)$ scalar reads in the worst case.

This includes $s=\lfloor t^{1/3}\rfloor$. The vectors are orthogonal. Reversing whole blocks instead preserves both magnitudes and the Gram matrix and gives a direct $O(d)$-read solution. Even a polynomially small *minority fraction* in each block suffices for the equivalence. Neither statement is assumed true.

## Paying for just the disagreement product

For now take any dyadic $B\ge t$, arbitrary flat signs in both inputs, and let $S$ be their physical disagreement set. In block $b$ let
$$
 g_b=\min(|S_b|,t-|S_b|),\qquad E_b\in\{S_b,S_b^c\},\quad |E_b|=g_b,
 \qquad \epsilon_b(1-2\,1_{E_b})=1-2\,1_{S_b}.
$$
Complements are within a block. Absorb the first input's signs into the mask. In the row-zero outer slice use $A_b$ as observed, thereby absorbing $\sigma_{0,y}$ into its rows. Each remaining row differs from the ideal product by an overall sign. If columns are hidden, first recover the blocks up to a common XOR by the [four-sign test](../hs-safe/hidden.md#read-a-bit-only-while-it-matters) for $O(d\log(2B))$ reads. This changes only row signs.

Assign exactly $B/t$ blocks to each inner row $Y$. In each block read row $Y_b$ and copy it as the local sign word, leaving a common sign $v_b$ to be chosen later. For inner output $y$ the two raw coefficients of $v_b$, before multiplication by $W_B[a,b]$ or division by $\sqrt d$, are
$$
 C_{1yb}=t\,1_{y=Y_b},\qquad
 C_{2yb}=\epsilon_b\big(t\,1_{y=Y_b}-2(A_b u_b)_y\big),
 \qquad u_{bj}=1_{E_b}(j)A_b[Y_b,j].                               \tag{1}
$$
Thus exactly one signed product on $g_b$ positions per block suffices. No search over $Y_b$ is needed. At $y=Y_b$ the correction decreases the magnitude to $t-2g_b$. Off that row it costs at most $2g_b$. In particular
$$
 \sum_b C_{1yb}^2=d,\qquad \sum_b C_{2yb}^2\le d+4\sum_b g_b^2.
$$
Apply the [shared Walsh theorem](../../drafts/deterministic-walsh-sign-selection.tex) to $2t$ vectors of length $B$ with these coefficients divided by $\sqrt d$. It bounds the peak by $\sqrt{2\ln(4d)}$ times each vector's norm. So the **final** two-input HS peak $\lambda_2=\sqrt{2\ln(8d)}$ holds whenever
$$
                 4\sum_b g_b^2\le d\ln(2)/\ln(4d).                  \tag{2}
$$
In the opening family $4s^2/t=o(1/\ln d)$. For a flat bank of size $m$, (2) with $\ln(2md)$ in the denominator suffices separately relative to any one reference input, with a single choice of assigned rows. Use $mt$ Walsh vectors in that case.

Write $P(r,s,M)$ for the largest deterministic depth of computing $Av$ on an unknown order-$r$ sign Hadamard for a *fixed* integer vector $v$ of support at most $s$ and magnitudes at most $M$. Write $Q$ for the pair's mask depth. For given labels and under (2) the algorithm above gives
$$
                      Q\le d+\sum_b P(t,g_b,1).                     \tag{3}
$$
The input to each product is known after the copied row is read, so one may use the corresponding optimal tree. If row sums are cheap, simulate a signed subset by half the difference of two full signed products whose inputs agree off the subset and are opposite on it. A full signed product is just row sums with column signs absorbed on reads. In **charged work** under (2), given a uniform row-sum algorithm costing $R(t)$, the total is $O(d\log(2d)+B R(t))$ including mask output. It uses ordinary Walsh selection, with no large-register reduction in the composition.

## Put an arbitrary sparse product inside that same pair

Here $t=2r$, $r$ dyadic. Choose any $1\le s\le r$, and let $n$ count the blocks with $g_b\ge s$. Set
$$
 T=\lambda_2\sqrt d,\quad J=1+\log_2 r,\qquad
 \ell=\lceil\log_2(2sM_0+1)\rceil
$$
for integer magnitude bound $M_0\ge1$. Without assuming (2),
$$
          (n-4J\ell T)\,P(r,s,M_0)\le J\ell Q.                       \tag{4}
$$
If every targeted block uses the same minority orientation, 4 can be replaced by 2. This is the [repeated alignment argument](../hs-safe/align.md) applied to the two different subsets certified by a single answer. In particular the input to the pair solver never has to change.

Fix a maximizing vector $v$ for the product. Put an independent unknown raw sign Hadamard $D_b$ of order $r$ inside each targeted block, with public row permutation $P_b$. Use
$$
              A_b=\begin{pmatrix} P_bD_b&W_r\\ P_bD_b&-W_r\end{pmatrix}
$$
up to public column permutation within that block. Other blocks are public. The block is Hadamard by summing the two halves. Every probe of the pair solver costs at most one private probe. Fix the physical bank **and** partition. In each pass start $v_{b,0}=v$. In call $i$, move exactly the odd private coordinates of $v_{b,i}$ into the physical $E_b$, filling the rest of $E_b$ from the public side. This always fits since the active size is at most $s\le g_b\le r$. Place all other private coordinates outside $E_b$. Apply the returned mask, absorbing the first input signs, and let $u_{b,i}$ be its signs on these odd private sites in private order and zero elsewhere. Set
$$
                       v_{b,i+1}=(v_{b,i}-u_{b,i})/2.
$$
It is integral and the support cannot grow.

Both the half-sum and the half-difference of the two responses are bounded by $T$ in raw sign units. They select exactly $S^c$ and $S$ respectively. At each top position $y$ and outer address zero, either selected channel contains precisely the desired private signed digit from blocks using it as their minority. Contributions of *other blocks* in that channel can vary as well. They do not cancel widths. At a fixed leaf the private tables form a Cartesian product, including across earlier passes, since the whole schedule and all words are fixed by the answers. Each block's range at that position adds independently. The total width is at most $2T$ in each channel and a varying integer digit costs at least two by parity. Across both channels at most $2T$ targeted digit products are variable there.

Keep $P_b$ fixed for $\ell$ calls. Then $P_bD_bv$ is congruent modulo $2^\ell$ to the sum of the digit products $P_bD_bu_{b,i}$ with weights $2^i$. The identity holds on every completion even where a digit varies. The interval $[-sM_0,sM_0]$ contains at most one representative per residue, so at most $2\ell T$ original targets vary at each position after a pass.

Before a pass put each retained block's unresolved targets in the first $u$ positions, starting with $u=r$. This can require exhaustive computation. There are at most $2u\ell T$ unresolved block-position pairs afterwards. Discard any block with more than $u/2$ remaining, losing at most $4\ell T$ blocks. Halve $u$ and repeat down through $u=1$. Discarded blocks can still participate in later calls. Each remaining private product is determined in full. In each private decision tree give a consistent answer lowering the optimal remaining depth for its original product by at most one per private read. Such a branch exists by the depth recurrence. Each solved block has now paid $P(r,s,M_0)$ reads, proving (4).

For the opening family $n=B$ and $J\ell T=o(B)$ at $M_0=1$ since $B/t\ge\log_2^6(2t)$. It remains to check that products this sparse still contain arbitrary row sums. For any dyadic $h\le s$ use an order-$r$ private table
$$
       D[(w,y),(v',j)]= W_{r/h}[w,v']\,F_w[y,j]
$$
with independent arbitrary sign Hadamards $F_w$ of order $h$. Orthogonality follows by summing over $v'$ first. The single fixed product on the $h$ columns at $v'=0$ gives every $F_w\mathbf1$. The same depth argument gives
$$
                  P(r,s,1)\ge(r/h)\,P_{\rm sums}(h).                \tag{5}
$$
Given any desired large dyadic $h$, choose the least dyadic $t$ with $s(t)\ge h$ and $t/2\ge h$. Then $\log d=O_\alpha(\log h)$. Equations (4) and (5) turn $\widetilde O(d)$ into $\widetilde O(h)$ for row sums. This proves the equivalence. It gives **no charged reverse simulation**.

## A direct lower bound without a product assumption

The earlier [partial signed reporter](../hs-safe/repeat.md) permits one guess per inner row, asks for a fixed positive fraction of correct guesses and allows the signing to be chosen by the algorithm. Use just one call in the preceding construction with the same fixed subset of $s$ private sites in each targeted block. By the width count, at most $2rT$ block-position pairs can be variable. All but at most $4T$ blocks therefore have at least half their rows fixed. The local reporter can output the chosen signs and those fixed values by enumeration. More formally the local transcript is a leaf of cost zero for the *remaining* report task on that restricted family: hold the other blocks fixed at the leaf and use the word as a constant. So the depth adversary for the reporter charges separately in each finished block. With $s\le r/2$, $s\to\infty$, this gives
$$
           Q\ge (n-4T)_+\,\Omega\left(r\,\frac{\log^2 s}{\log\log s}\right).
$$
For $g_b$ near $r$ use $s=r/2$. At the opening scale $B\asymp t\log_2^6(2t)$, the opening pair and the fully mixed pair both cost $\Omega(d\log^2d/\log\log d)$, compatible with near-linear HS. The easy placement uses (1) with all $g_b=0$. The growth condition matters. For $B=2^t$, the complete inner tables cost $dt=O(d\log d)$ reads from the zero slice and one may then enumerate a common mask.

## Why this is a real boundary for the construction

Even with completely known Walsh inners a predetermined balanced assignment can fail at half disagreements. Let $B\ge t$ and copy row $Y_b$ in block $b$ as above. On the second input put the sign word $W_t[Y_b,:]\,W_t[Z_b,:]$ in that block, with $Z_b=0$ if $Y_b\ne0$ and $Z_b=1$ otherwise. It is balanced on every block. Copying leaves only $Z_b$ on the second output. The squared norm across blocks at inner row zero after normalization is $t-1$. Parseval on the outer Walsh transform forces peak at least $\sqrt{t-1}$ for **every** choice of outer signs. This exceeds $\lambda_2$ at large $t$ on the opening scale. Choosing the row using the observed pair may avoid the example. In fact this table admits the ordinary shared Walsh algorithm on the whole bank.

Two inputs at Hamming distance $d/2$ can give $g_b=0$ for every $b$ or $g_b=t/2$ for every $b$. The former needs no inner product in (1). In the latter (4) applies with $s=t/2$ and (2) supplies no upper bound. At that endpoint on the opening scale $B\asymp t\log_2^6(2t)$, the stronger, still conditional transfer for $P_{\rm sums}(r)\ge\Omega(r^{1+\delta})$ yields $\widetilde\Omega(d^{1+\delta/2})$ through $r=t/2$. It does not establish that premise.

The [paired replay](profile.py) checks both the construction and the dense boundary. These comparisons concern fixed placements within **known blocks**. With arbitrary hidden permutations and no layout promise, global permutations of a given bank have identical worst-case costs.

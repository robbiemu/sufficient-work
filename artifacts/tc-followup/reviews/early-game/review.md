# The last common row and the cost of an ordering

**Supported under the supplied-list contract.** This internal Codex audit covers the [conditional theorem](../../information/no-early.md) and the [four-row example](../order-law/review.md) at the [pinned revisions](inputs.sha256).

## A crossing that permits each row to move

Assume both strict signs, nonzero visible parts, positive active lengths, arbitrary hidden directions and $0<\rho<1$. For one unknown row, any early decision has the same law on both signs. For two or more, the attainable annulus has interior, and both strict signs occur there by continuity. A path between them can avoid zero and the line through the negative hidden offsets in dimension at least three. When the offsets differ, the two shifted vectors there are independent. Both gradient coefficients vanishing would force $\rho^2=1$. When $a=b$, the margin as a function of $s=\|a+u\|^2$ has second derivative
$$
\frac{\rho(\|p\|^2-\|q\|^2)^2}{2[(s+\|p\|^2)(s+\|q\|^2)]^{3/2}}.
$$
A stationary zero would preclude strict failure. Avoiding $-a$ ensures a nonzero spatial gradient.

At such a zero of radius $r$, let $l$ be the first length and $[D,T]$ the remaining radius interval. Interior gives $|r-l|<T$ and $D<r+l$. Thus even a singleton interval allows a strict triangle. Rotate about its resultant, then rotate the decomposition of the second leg about that leg. Each nonaxial vector has infinitely many images and at most two forbidden directions. Axial vectors in the second rotation are already safe. For gradient $g$ and row tangent projection $w_i=(I-v_iv_i^\top)g$, moving with initial velocity $w_i/(\ell_i\|w_i\|^2)$ gives partial derivative one.

## Adaptive policies

Fix $L$ before choosing a sufficiently small step for all offsets. Decrementing any omitted coordinate maps a good offset to a bad one, including when the omitted coordinate is the dependent last one. With private coins fixed, induction on replies gives the identical stopping path. If two images collide they have the same path and smallest omitted ID, so adding one back recovers both preimages. Caching repeated replies costs no information. A policy restricted to induced Grams can be simulated from the full replies.

Let $N$ count distinct acquisitions, $\alpha$ bound approval on each failure, and $\beta$ lower bound it on each strict pass. Averaging over the good grid and coins gives
$$
\Pr(\text{approve},N<m)\le (1+1/L)^{m-1}\alpha,\qquad
\Pr(N=m)\ge \beta-(1+1/L)^{m-1}\alpha .
$$
Each average is bracketed by the corresponding extrema over strict passes. Take $L$ arbitrarily large for fixed $m$. The nested events $N\ge j$ all contain $N=m$, so expected cost is at least $m$ times the full-read probability on each input. Thus the sharp worst-case prices are $(\beta-\alpha)_+$ for finishing and $m(\beta-\alpha)_+$ for expected probes. The stated mixture attains both. With a cap below $m$, optimum uniform approval is $\alpha$. The worst inputs need only approach the bounds.

[Independent checks](check.py) optimize the difference of approved counts by backward induction on actual rational replies with unequal lengths and different hidden offsets. The maximum was zero for one through five rows. A separation promise can change the result. For opposite visible units, $a=b=3e$, lengths $1,1/4$ and threshold $4/5$, promise final hidden norm at most $5/2$ or at least $7/2$. Both occur. Reading the first row places the current norm on the correct side of 3.

## Four rows

Take opposite unit visible vectors, $a=b=-(23/2)e$, threshold $4/5$ and independent uniform tetrahedral directions with vertex $e$. Compare $(6,4,4,2)$ with $(6,4,2,4)$, coupling directions in reveal order. The tetrahedral Gram $(4I-J)/3$ gives mean zero and covariance $I/3$. The [length condition](../../information/order-law.md) holds at horizon one by $6=4+2$. Enumerating all 256 draws with this Gram confirms that each forced verdict persists. The two orders agree through two probes. At three the only prefix with different stopping status is $(e,e,e)$. Decreasing lengths leave center norm $5/2$ and radius 2, allowing either verdict. Buying length 2 third leaves center norm $1/2$ and radius 4, forcing success. Mean costs are $103/64$ and $102/64$. Replacing each draw independently with a uniform sphere draw with probability $1/1000$ preserves isotropy and gives full support. Only the third tail can differ, so the gap is at least $(65/64)(999/1000)^3-1>0$. This disproves lifetime optimality from first-horizon coverage alone.

## Scope and replay

I counted 645 initial `both` and three `yes` entries among 648 distinct panel and mask pairs in [common.json](../../information/common.json). I used the [existing sign audit](../order-law/review.md) for strict feasibility and positive lengths. I did not rerun the large replay. Each ambiguous request has 42 to 60 active rows. One has an inactive common row. With sure completeness and 5% false assurance, the supremum probability of finishing on strict passes is at least 95% separately in each ambiguous class. It gives no measured stopping rate or simultaneous hard panel. The [earlier assurance game](../../probes/same-function.md) requires coverage only on perfect sets. These supplied lists leave [T cutoff savings](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) and [LESSER ranking fidelity](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) open.

Both transcripts matched using Python 3.11.15 from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/early-game"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/no_early.py" | cmp - "$x/information/no-early.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

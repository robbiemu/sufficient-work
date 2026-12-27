# How far the length order is optimal

**Supported under the [stated information model](../../plans/common-probes.md).** This internal Codex review checks the [order law](../../information/order-law.md) at the [pinned revisions](inputs.sha256). Fix one request and its switched rows. Certificates must hold over arbitrary joint completions. Expected costs assume unit prices and ideal stopping, with the probability law used only to weight transcripts.

## A single input requiring every row

The one-row case follows from opposite answers. With two or more positive lengths the attainable annulus has interior. In hidden dimension at least three a path between open sets of opposite signs can avoid zero and the exceptional line. Off that line $a+u,b+u$ are linearly independent when $a\ne b$, and vanishing of both gradient coefficients would require $\rho^2=1$. When $a=b$, a stationary zero of the convex scalar margin would preclude a negative value. The nonzero visible projections ensure differentiability.

For a regular zero of radius $r$, write $l$ for the first length and $[D,T]$ for the interval from the others. Interior means
$$
\max(0,l-T,D-l)<r<l+T.
$$
Thus $T>|r-l|$ and $D<r+l$. Even a singleton interval permits a nondegenerate triangle. Rotations about its resultant and then about the second leg avoid the gradient line for every summand. Each nonparallel summand has a tangent move to strict failure. These finitely many alternatives persist under a small joint perturbation to strict success.

Couple private coins on this passing completion and each one-row failure. Skipping row $i$ gives identical transcripts, so sure acceptance on the pass implies skip probability at most $\eta$ for each $i$. Expected distinct acquisitions on the passing input are at least $(1-\eta)m$, yielding the rounded cap bound. A different hard completion may be needed for each request.

## Average and lifetime costs

Condition (7) exactly characterizes the ball property for **every** terminal complement. The worst complement contains a largest length and the smallest $m-h-1$ others. Swapping a smaller queried length for a larger one shrinks the radius by the displacement of the center under the permutation coupling. Determination of any fixed measurable total-sum decision is preserved. With independent policy coins fixed, conditioning on the first observation leaves the other oriented directions exchangeable almost surely. Every terminal complement is still covered, so induction gives a fixed best continuation for each first ID. Ties and padded early stops cause no difficulty. The same containment uses displacement at most the shrinkage for unrestricted norm balls.

For last covered horizon $H$ and stopping time $T$, the expected cost truncated at $H+1$ sums the tails $\Pr(T>h)$ for $0\le h\le H$. Each remaining tail can cost at most one extra row. This compares policies for each conditional law and grants each request its own probes.

* In the submitted 16-of-64 example the centered visible parts are $1,-1$, the switched hidden parts both $-2e$ and the oriented lengths $6,2$. The negative visible rows give the second list under query $-p$. The first list is supplied. With $z$ the observed dot against $e$, ambiguity requires $z>5/8$ for 6 first and $z<-1/8$ for 2 first. The simplex Gram is $10/9$ times the centering projection, giving covariance $I/9$. Integrating the sphere density $35(1-z^2)^3/32$ gives ambiguity probabilities about 0.099267 and 0.003654.
* Decreasing order can lose on lifetime cost even with a covered first horizon. Keep $p=-q$ unit and $\rho=4/5$. Set $a=b=-(23/2)e$ and lengths $6,4,4,2$. Condition (7) holds at $h=1$ by equality. Draw independently and uniformly from the vertices of a regular tetrahedron with vertex $e$. For known center norm $d$ and remaining interval $[L,U]$, attainable norms run from $\max(0,L-d,d-U)$ to $d+U$ with success at 3 or above. Enumerating the first three draws gives tails in 64ths of $(64,16,16,7)$ for decreasing order and $(64,16,16,6)$ for $6,4,2,4$. Replacing each draw independently by a uniform sphere draw with probability $1/1000$ gives full support, centering and isotropy. Only $\Pr(T>3)$ can differ. Conditioning on three tetrahedron draws gives expected excess at least $(65/64)(999/1000)^3-1>0$.

## Recorded requests

The [independent replay](check.py) matched the switch refusals to 648 saved chains. It reconstructed one numerical summary at a time using the recorded binary64 summation order, then fixed $2^{64}$ units and rational row reduction on the paid query block. Two-sided integer roots decided (7) at all 33,777 positive horizons below full acquisition. There were 34,425 active rows, 25,150 covered horizons and 446 recorded stops within coverage, including three immediate approvals. Stop counts use the [saved chains](../../information/common.json). This check independently verifies the initial signs.

Every initial common sum fills a ball. A shift along $a+b$ rounded inward gives strict success throughout the bank. Taking $a+u=(j/64)(a-b)$ gives strict failure at $j=32$ in 641 cases and at $25,28,37,41$ in the other four ambiguous cases. On the last three requests completing the square in the hidden shift proves universal success with $\lambda$ among $117/128,1,134/128$. The checked inequality is
$$
[2-\rho(\lambda+1/\lambda)] [2p^\top q-\rho(\lambda\|p\|^2+\|q\|^2/\lambda)]>(1-\rho^2)\|a-b\|^2.
$$

The length-only ceiling sums to 8,627 expected excess returns under conditional exchangeability. Excluding the three forced approvals gives 8,586. The bank establishes incidence alone. Exchangeability, observed-order optimality, runtime and the [T cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remain open.

## Replay

Both transcripts matched from the repository root with Python 3.11.15 and its standard library.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/order-law"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/order_law.py" | cmp - "$x/information/order-law.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

# Four extra rows for a uniform approval gain

**Supported and reproduced.** This internal Codex review checks the
[four-row claim](../../information/four-rows.md) at the
[pinned revisions](inputs.sha256). The threshold concerns approval before
fallback, with a worst-case cap on additional individual row reads. Scores,
both lists and all switches are already paid.

## Why the bound works

The common orthogonal projection gives $4Z\ge R_0-D$. Under (8) this implies
$Z\ge-(4/5)\|p\|\|q\|\ge-(4/5)\sqrt{XY}$. Thus $P=25Z^2-16XY\le0$ on
failures, including equality at cosine $-4/5$. Without this safeguard,
$x=-y\ne0$ gives $P>0$. The length checks exclude zero updates.

In the four independent ordered draws, multiplying the probability mass by
the signed statistic cancels all four radii. Summing the two products of
inner products yields $Z^2$ and $XY$, including repeated indices and paid
rows. Zero-mass terms contribute zero. Cauchy–Schwarz bounds the conditional
approval probability between zero and $1/10$. The mean is
$\alpha(1+P/(41C^2F^2))$. At cosine at least $807/1000$, the two
length checks give an excess over $\alpha$ of at least
$11249/205000000000000$.

## A direct realization of the obstruction

The first two coordinates give the genuine projected readout. Its normalized
scores, and the full scores with query $(1,0,1)$, each have exactly 16
positive entries. They swap rows 16 and 17 in one-based order. Direct
centering gives $\|p\|^2=\|q\|^2=53/200>(24/50)^2$, $R_0=529/500>D=1$.
The [zero-logit construction](../../information/wide-gap.md) gives these
individual gradients using an extra readout coordinate with zero gradient.

Use the target's $H,W_0,h,t,G,U$ and write $J=H-4G/9$. The four sign
triples with product one, scaled by $\sqrt{h+t^2/W_0}$, give the tetrahedron.
Here is an explicit choice for all the fixed rows. Give the 11 remaining
winners and one loser hidden part $\sqrt H f$. Give the other 46 losers
23 pairs $m f\pm\sqrt{H-m^2}\,z$, with $z$ a spare orthogonal unit and
$$
 m=(16\sqrt H+\sqrt{H-W_0/4}+6\sqrt J-\sqrt U)/23 .
$$
Since $0<U<1$, $0<J<1/4$ and $\sqrt H>20/23$, we have
$0<m<20/23$. Every row has unit length. Adding the fixed switch and
variable-winner offsets leaves exactly $\sqrt U f$ in $x+y$.

The [independent calculation](check.py) checked all 16 sign choices. The
minimum squared update length is $2/5$. Product $+1$ gives cosine above
$0.807$ and product $-1$ gives cosine below $0.8$. Every assignment on
three sign positions has one extension of each kind. Fixing private coins
therefore gives equal transcript laws under uniform even and odd parity,
including adaptive stopping. The mean approval on the good class is at
most the failure cap, precluding a strict gain everywhere. This uses
local row responses and excludes aggregate reads of hidden features.

## Prices on the supplied lists

I used the [frozen cohort](../../plans/nondegenerate.md) and its
[prior ambiguity checks](../common-replay/review.md). The independent
replay adds the stored binary64 blocks in order, converts each entry at
$2^{64}$ and eliminates the query Gram by rational pivots. Each length is
rounded up in those units. The eligibility calculation accesses only paid
entries. All 645 requests have $D>0$ and pass both length checks. The
archived helper assumes $D>0$ and reports the length checks separately.
A general implementation should enforce them and allow $D=0$, for
example when the two selections coincide.

| Gate | Pairs | Pass | At least 0.807 | Switches |
|---|---:|---:|---:|---:|
| $R_0\ge D$ | 559 | 339 | 325 | 5,668 |
| Relaxed only | 77 | 1 | 1 | 1,196 |
| Neither | 9 | 0 | 0 | 158 |

For offline accounting put $v=x+y$, $w=x-y$, $R=\|v\|^2$, $T=v^\top w$.
Then $16P=9(R^2+D^2)-82RD+64T^2$. Excluding a common ID $i$ changes
$v$ to $v-2c_i g_i$ and leaves $w$ fixed. Using the reduced draw masses
with the original denominator gives the joint probability of approval
and missing $i$. Subtracting this from approval gives the probability
of approval and touching $i$. Refusal pays every remaining row once.

As a small check, take $(1,0,0),(0,1,1)$ and two copies of $(-2,0,-2)$
with query $(1,0,2)$. The projected and full winners are the first and
second rows. The scaled updates are $(7,-1,3)$ and $(3,3,7)$, a failure.
Enumerating all 256 ordered draws gives approval $36963/762190$ and
expected cost $6657571/1676818$, matching the exclusion calculation.

Across 22 panels the [replay](check.txt) gives 17.015675 expected approvals
on 340 passes and 14.782719 on 296 eligible failures. The largest failure
probability is below $0.049999920$. Nine ineligible cases pay all 64.
The draws-first rule spends 7,022 switches, 1,885.776 new rows and
30,774.571 remaining rows on refusal, totaling **39,682.347**. Blind
approval at 5% costs 39,588 on the same gate and 39,567.1 on all cases.
The recorded ordered certificates cost 28,946. These totals count
candidate returns per request, with the same prior scoring work excluded.

For [LESSER](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
this isolates a randomized direction check after selection. The
[Qwen proxy](../qwen-angles/review.md) can differ from an orthogonal
readout. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
also requires cutoff certification and saved score evaluations. Whether a
four-row policy can beat the gated coin in expected returns remains open here.

## Reproduction

Use Python 3.11.15 and its standard library from the repository root.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/four-rows"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/four_rows.py" | cmp - "$x/information/four-rows.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

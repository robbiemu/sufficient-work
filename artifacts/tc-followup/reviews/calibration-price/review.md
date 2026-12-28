# What can one shared sign cost?

**Supports.** This internal Codex audit covers the all-budget prices and
the exact middle row of the [calibration note](../../moments/calibration.md)
at the [pinned revisions](inputs.sha256). The corrected proof treats
$\lambda\ge1$ separately, needed when $b<Q_0$. It imports only the
[encoding and loss rules](../../moments/separation.md#the-one-bit-contract)
since here $Z^2\le Z$. The two asymptotic rates are outside this review.

## All allocations

The right unit sign uniquely minimizes ternary loss for both magnitudes.
Hence $B<d_2$ is infeasible. Sending $R$ with both fixed words one gives
excesses $(C,0)$ with $C\le1/4$. A first alphabet missing a sign costs
at least $3/8$ extra since $R$ is fair even given $Z,S$. A constant
second product costs at least $17/32$ extra. By $b=1/2$ both senders can
already minimize the first error among both signs for their observations.
The joint sender flips on reversals, costing at most $4q$. The separate
sender flips where $p>1/2$, costing at most $8q$. A separate first-private
index sees no $R$ and incurs at least $2\ell-1$ excess.

This leaves a shared sign with two fixed nonzero words. Opposite orientation
costs at least $4\ell^2(1-q)$ in summed excess from agreements alone,
so cannot help below $b=1/2$. With equal orientation, the joint sender
can fix all agreements. Separate switching probabilities given $x,R$
are independent of $S$, and averaging over $R$ preserves both losses.
This gives exactly the two rows. For a nonnegative multiplier take every
positive net gain and split zero net gains to meet a binding budget.
Where cost is positive, ratios are bounded above by $1/\ell$, so this
multiplier supports zero spend.
Conversely the spend of this policy minimizes $P(b)+\lambda b$.
Each transform is 1-Lipschitz in the sup norm, proving (1) and (2).

## A direct check of the radius

On reversals the common sign costs at least $4\ell^2$ in summed excess,
so $P(b)\ge(Q_0-b)_+$. Put $t=\int(p-1/2)_+$.
Moving that mass into unused capacity below $1/2$ loses at most $Lt$
in weighted integral. Under this cap the rightmost interval of length
$2q$ maximizes the integral because $Z$ increases. Thus $C\le M+4Lt$.
Flip on $p>1/2$ with probability $\alpha/14$ for
$\alpha=\min(1,b/Q_0)$. This costs at most $8q\alpha/14\le b$ and
saves at least $8\ell t\alpha/14=4Lt\alpha$. Consequently
$P(b)\le M+4Lq(1-\alpha)\le M+(Q_0-b)_+$.

At the maximizing capped law $p_0$ no separate flip helps. At $B=1$
the midpoint estimate lies $M/2$ below this law's attainable minimum.
Freeze all $k$ query functions on its transcript. On $n$ equal cells
of its upper interval, each expected reply is affine in the replacement
probabilities. The laws there are dominated by twice the original law,
preserving integrability. A vertex matching the replies and $q$ has
at most $k+1$ fractional coordinates by linear dependence. Identical
replies force identical deterministic queries and stopping. Only the
fractional cells contribute to the optimum excess at $B=1$, at most
$4q(k+1)/n$. Taking the supremum forces error at least $M/2=127/1024$.
The adversarial law may depend on the transcript.

## Exact checks

Number eight equal cells of $[7/8,1]$ in $x$ from zero. Replace $p_0$
there by the indicator of cells $0,3,5,6$. The selected and remaining cells have equal
counts, index sums 14 and square sums 70, matching both reversal totals.
At the second floor both prices agree. At $B=1$ their first losses are
$389/1536$ and $1/192$. The [check](check.py) integrates these losses.
On a separate finite control it minimizes each supporting weighted loss
by observation across all 108 installations. Tied optima in one common
book cover consecutive spending intervals up to the flat part.

Replay the [transcript](check.txt) from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/calibration-price
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

This addresses [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
only for a fixed public Cartesian ternary installation, one transmitted bit,
exact observations and deterministic single-draw expectation queries.
The signed product pair itself reveals the reversal. Supplying its joint
law would change the oracle. General vector books, clipping, coupled
rounding and charged transforms remain open here. How does finite
magnitude precision affect the calibration radius?

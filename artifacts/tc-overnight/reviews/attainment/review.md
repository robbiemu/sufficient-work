# Independent review of finite-bit nonattainment

**Verdict — supports the scalar theorem and reproduces the supplied replay.**
I checked [the argument](../../shared/theory/attainment.md) at
`09304a344d9ac1038af36f8c82351b8ce01dcdd43292683e9507025e5bec632f`.
[Input hashes](inputs.sha256) pin the proof, checker, output and
[OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
I found no material objection. Each choice of field sizes has its own source.
The sharp exponent concerns a cap on the individual real words at a fixed positive
second-loss budget. The model charges for three indices and shares a single weight
word between the products. The books are public, chosen before a draw and otherwise
unrestricted. This gives an impossibility result for a scalar reuse model within
OP4. The full criterion still requires other codebooks, transforms, clipping,
side-information accounting and the wider matrix setting.

## Why randomization leaves the obstruction intact

For the stated equiprobable source, if both losses meet the small-error
conditions then the sum over states of the conditional expected total squared
error is strictly below $1/4$. In each state at least one supported triple has
both absolute errors below $1/2$. This is a counting witness only. All later
bounds on the zero state apply to its *entire* conditional distribution.

The low and high states require $(p-1)q+1$ separated second predictions since
$a_{i+1}>qa_i$. Thus those witnesses use all $p$ weights. For the first words,
the high ratio intervals follow from $a_i\ge4$. At a fixed $b$ the adjacent
cross-product difference is $(6b-2l-1)/8>0$ for $l<q$. Between $b$ and $Qb$
it is $(q+1)(6b-1)/8>0$. With $b$ the largest first high input, the gap from
the largest upper endpoint to $2c-1$ is $(20b-8)/7>0$. Hence the low ratio
adds a distinct value, including a negative ratio or infinity. No ratio
has both numerator and denominator zero. The resulting $(h-1)q+1$ ratios
require all $h$ first words. These calculations also cover $q=1$.

Every weight and first word therefore participates in a product above one.
Under cap $A>0$ each must exceed $1/A$ in magnitude. Every zero-state first
prediction has squared loss above $A^{-4}$. Combining this with the case
$L_1\ge\eta$ gives the claimed minimum of the two lower bounds. Any finite
real books have some finite positive cap, excluding attainment at zero.

The separate construction makes only the zero state's first error and the
zero and low states' second errors nonzero. Their magnitudes are
$c a_* b_0/A^2$ and $c a_*/A^2$ respectively. In addition to the stated
word bound, $A^4\ge 2(ca_*)^2/(NB)$ suffices for feasibility. This gives
the matching exponent for either encoder class. At finite cap the product
of closed word intervals with the finite deterministic choices or the joint
probability simplices is compact. Feasibility is closed. A finite menu
inherits the lower bound and may lack the upper construction. Rescaling
all inputs and books by $d$ transports the budget and losses by $d^4$.

## Positivity and its hypotheses

For a finite source with both targets positive on each supported state,
absolute values of all words weakly improve both losses. A convergent
subsequence of kernels exists in the allowed compact class. Any retained
pair has positive limiting probability in some state, hence bounded product
there by bounded expected squared error. Take simultaneous product limits on
these finitely many pairs. Discarding vanishing probabilities can strictly
lower a limiting loss. The required inequality goes in this direction.

Within each component of positive limiting products, a root weight normalized
to one gives finite positive limits recursively along a spanning tree.
The same sequence certifies all other edges of the component. Changing an
isolated zero word as proposed perturbs each incident product by at most
$1/n$. Normalizing isolated vertices then works even when one endpoint of a
retained edge was always zero. Any zero-limit edge must run between distinct
components. Its weight scale divided by its private scale tends to zero.
Using the limiting normalized words with one common sufficiently late set
of scales preserves every positive limit exactly and moves every retained
zero into the interval between zero and the smallest positive target.
Both losses weakly improve. The limiting kernel remains admissible because
kernel membership is independent of the numerical words. This proves
existence including the case of a tight second constraint.

[The independent check](check.py) exercises two positive components,
isolated words and a disappearing tuple of probability $n^{-4}$ with
first product $n^2(1+1/n)$. Its loss contribution tends to one despite
its vanishing probability. This illustrates why lower limits suffice.
As a boundary example, take equally likely $(1,1,1)$ and $(1,2,1)$ with
one weight, two first words and one second word. Require the first index
to flip with probability $0<e\le1/2$. At fixed $e$ the best first predictions
are $1+e,2-e$ and the loss is $e(1-e)$ with second loss zero. Excluding
the $e=0$ kernel destroys compactness and gives an unattained zero infimum
even for strictly positive targets.

## Additional words

The three escapes in the reviewed revision check out. An extra second
word gives zero loss on both tasks. An extra weight gives $(0,\delta^2/N)$.
A joint encoder with one extra first word gives $(0,2\delta^2/N)$ since
both zero and low now use weight $\delta$. Choosing
$0<\delta\le\sqrt{NB/2}$ works for either construction.

Even an arbitrarily enlarged first alphabet cannot give exact first
products locally at the stated budgets. The marginal law of the first
word at $b_0$ must avoid zero on the high states, hence also on the zero
state when that law depends only on the local observation. A zero weight
is then necessary. The remaining $(p-1)q$ possible second predictions
fall short on the positive-first states. Independence across fields is
stronger than this argument needs.

## Exact one-bit boundary checks

With $p=h=q=2$, in zero, low and the two high states in order, the targets
are $(0,0),(4,0),(8,4),(8,8)$. The proposed cap-16 books give losses
$1/256,1/512$ and doubling the cap divides both by 16. The four index
triples for the unrestricted function example are $000,010,100,101$.

The theorem's $0<B\le1/32$ range is conservative. For this source with no
cap the construction approaches zero first loss for every positive budget.
Nonattainment continues for $0<B<2$ locally and $0<B<4/3$ jointly. I
checked the following endpoint optima.

| Optimization | Separate local | Joint |
|---|---:|---:|
| Minimum $L_2$ with $L_1=0$ | $2$ | $4/3$ |
| Minimum $L_1$ with $L_2=0$ | $4$ | $10/3$ |

A zero expected loss forces exact products on every supported tuple.
For a joint kernel one can choose a best such tuple per state for the
other loss. Local independent stochastic choices are mixtures of
deterministic maps at fixed books, so randomization cannot improve these
zero-loss endpoints either.

* **Exact first products.** If one weight is zero, normalize the other
  to one. The second targets $0,4,8$ on the positive-first states have
  two free centers, giving minimum total squared error 8. This case is
  forced locally because $b_0$ is shared. With both weights nonzero the
  first alphabet must contain zero. Normalize its other word to 4.
  The low and high weights are then $1,2,2$. At the zero state weight
  1 minimizes the second error for any second word. This leaves two
  centers for $0,2,4$ with weights $2,4,4$. Centers $4/3,4$ give minimum
  total $16/3$. Dividing by four yields the first row. A joint witness
  uses $(1,0,4/3),(1,4,4/3),(2,4,4/3),(2,4,4)$ in the same state order.
* **Exact second products.** If both second words are nonzero, the zero
  and low weights must vanish. The low state alone costs 16 and the high
  first products can be exact. This case is forced locally since the
  common observation $X=4$ must produce both 4 and 8 using the second
  words. With just one nonzero second word, normalize it to 4. The high
  weights must be $1,2$ and each of zero and low may use either weight.
  Minimizing over those four choices and the two first words gives
  minimum total $40/3$. A witness uses $(u,v,w)$ equal to
  $(1,10/3,0),(1,10/3,0),(1,8,4),(2,10/3,4)$. This shows the importance
  of $B>0$ in the theorem.

The enumeration optimizes each assigned center exactly as
$\sum_i m_i t_i/\sum_i m_i^2$ for targets $t_i$ and weight multipliers
$m_i$. A zero denominator makes that center immaterial. It checks
explicit feasible triples at all four minima, locality where required,
three extra-word constructions and cap scaling at eight field sizes.
These finite checks complement the general proof.

## Reproduction

From the project root, with the review installed at the path below, use
the following commands. Each Python 3.11.15 run matched its saved output
byte for byte, both the [theory replay](replay.txt) and the
[independent check](check.txt).
The [supplied checker](../../shared/theory/check_attainment.py) covers
225 alphabet triples and 10,575 states at three cap scales. The
independent checker uses only the standard library.

```sh
set -e
set -o pipefail
review=artifacts/tc-overnight/reviews/attainment
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd "$theory" && python3.11 -B check_attainment.py) | cmp - "$theory/check_attainment.txt"
cmp "$review/replay.txt" "$theory/check_attainment.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```

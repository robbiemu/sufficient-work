# Can a direction be certified before membership is known?

**Supported under the observation contract.** This internal Codex review checks
the [proof](../../gate/safety.md) and [rule](../../gate/rule.py) at
[manifest](../../gate/SHA256SUMS) SHA-256
319d28a2afa2a56ffcd0dfbb841a4dd528f77ddadeb18373e1e314dd18d23532.
The gate can certify a defined centered cosine of at least $4/5$ even
when several top sets remain possible. It can refuse a good direction.
I checked safety and small synthetic cases. The panel census, checkpoint
savings, validity of the recorded Grams and timing require separate checks.

## Information and costs

The [plan](../../plans/direction-gate.md) fixes the projection before the
gate. The [observation model](../../omission/theorem.md) requires an
orthogonal split, nonzero visible query and candidate norms, and consistent
inner products. The integer implementation assumes exact inputs on its
stated scale. A rounded Gram would need a separate argument connecting it
to the underlying gradients.

The pilot sees visible dots, hidden query energy and any stipulated lengths.
The callback adds one whole score numerator, its hidden squared length and
hidden dots against earlier purchases. The [angle tests](../../gate/angles.py)
consume paid hidden Gram contractions. No hidden cross term involving an
unpaid row is required. The [simulator](../../gate/replay.py) has access to
the full matrix. In cap mode its all-row validation occurs **before**
running the pilot. The pilot alone cannot detect a violation on a skipped
row. The reference lists and hindsight computations need no role in the
stop decision.

The shared path continues after an assurance to measure other policies.
Missing certificates and failed caps cost 64 under the
[accounting](../../gate/summary.py). Cost at an early stop counts distinct
full rows on that prefix. Acquiring exact lengths or checking the cap by
64 full passes eliminates any first-pass row saving. Query, projections,
decision, storage and update work also matter.

## Score intervals and orders

At radius $r$ the upper key without the common query normalization is
$(a+br)/\sqrt{d+r^2}$. Its derivative has numerator $bd-ar$.
For $a>0$ the peak is at $bd/a$, including zero when $b=0$.
The cap contains this radius exactly when $b^2d\le a^2$.
For $a\le0$ the upper value is at the cap or tends to $b$ at infinity.
Negating $a$ and the result gives the lower side. At fixed radius,
rounding the square root in the numerator up increases even a negative
quotient. For a negative numerator the ceiling is the negative floor
of the absolute value. The free peak uses the ceiling of a square root,
unchanged by rounding its radicand up to an integer first.

The visible key $a|a|/d$ preserves the signed order. Comparing endpoint
ticks followed by increasing ID is exact because one tick outranks every
ID difference. The packing applies to integer endpoints. Comparisons of
true scores with those endpoints use lexicographic order. Tied scores
therefore cause no false separation.

For $h$ hits it suffices that $h$ insiders beat $32+h$ outsiders,
leaving at most $16-h$ outsiders that could displace them. At most 504
possible inversions among 2,016 pairs gives $\tau\ge1/2$. Separating the
sixteenth lower key from all excluded upper keys proves the set.
The stricter direct decoder also buys every winner. For hindsight,
an optimal threshold can move to the weakest certifying insider lower
key. At a fixed threshold each deficient row needs one purchase and
insider and outsider deficits use disjoint rows. Testing all before and
after insider lower keys therefore prices the best such interval proof.

Each admitted set has one smallest selected upper key. Every greater
lower key must be included, then any higher upper keys can fill vacancies.
The required count never decreases down the upper order. This proves
disjointness, coverage and the early break. Oversized lists yield no
assurance. Outward intervals can include sets excluded by the actual
geometry. Testing all listed sets still suffices.

## Directions and boundary checks

The fourfold centered coefficients are $3,-1$. Adding four times
the switched difference to the proxy sum gives the proposed full sum.
Both visible sums must be nonzero, which prevents vacuous approvals even
at equality. With equal sets a nonzero proxy sum suffices. Otherwise the
unknown switched contribution to the hidden difference has norm at most
$4W$. Every common contribution drops out of the difference.

For $s>0$ the quadratic $10 X^\top Y-4(s\|X\|^2+\|Y\|^2/s)$ lower
bounds the desired margin by AM–GM. At fixed hidden difference,
the change to common and difference coordinates preserves determinant
$-9$. The common quadratic coefficient is $A=10-4(s+1/s)$.
For $1/2<s<2$, completing that square gives the penalty
$9\|\delta\|^2/A$ in (1). The implementation rounds the norm bound up,
then multiplies by positive factors at each rational trial.

For a sharp small check, use the same visible vector of squared length
$x$ on both sides and hidden scalars $-2,2$. With zero paid difference
and $W=1$, (1) at $s=1$ gives $2x-72$. At $x=36$ the actual cosine
is exactly $32/40$. At $x=35$ it is $31/39$, below the threshold.

Refinement (2) requires that **all proxy winners have been bought**.
This holds on the specified path after 16 probes. A different adaptive
order must defer refinement until this condition holds. The missing
terms then have coefficients $(1,1)$ on the negative common loser sum
and $(-1,3)$ on the missing winner sum. Rounding the longest length down
and subtracting the other upper lengths gives a safe lower bound $L$.
The term $t(\|c\|^2-r_*^2)$ is nonpositive with $R$ for $t\ge0$
and $L$ otherwise. After minimizing over the unrestricted common vector,
the switched quadratic is concave and isotropic. Its minimum on the ball
is attained on the sphere against the linear term.

For example take visible scalars $1,-1$, zero paid hidden sums,
$L=R=10$ and $W=1$. At $s=1,t=-1$ the common coefficient becomes 1.
Formula (2) gives $-18+100-70-4=8$. Dropping the lower bound allows
both missing sums to vanish, giving cosine $-1$. The negative multiplier
and its choice of radius matter.

For $s=p/q$ the code scales the form by $pq$ and the multiplier by the
same amount. It checks positivity of the scaled common coefficient,
then the sign of the remaining scalar before squaring. The direct
zero-radius test also checks the dot sign. Floating search can miss
witnesses. Every approval has an integer check. A proved guarantee
persists on later prefixes and can be joined to a later rank guarantee.

## Controls and scope

The [check](check.py) tries 14,688 signed endpoint cases with integer
radical comparisons. It enumerates 10,000 assignments across 1,296
four-row interval boxes at the cut, checks both hit targets and decoding,
and exhausts purchase subsets on a sample for hindsight. It tests 256
versus 257 sets, and 504 versus 505 inversions. For 1,890 multiplier
trials it reconstructs the common minimum by finite differences of the
original quadratic and the remaining sphere minimum from four axis values.
All decisions agree, including 140 successful witnesses.

The proof's two-set example passes with either hidden sign. Without the
bound, a hidden value of 128 gives a negative update dot and the gate
abstains. Other controls exercise a bounded release, a cap violation,
zero visible sums and exact ties. Equal irrational scores can leave
paid intervals overlapping even at 64. The simulator charges completion.
An actual fallback must sort the full scores with ID priority.
The strict-panel verifier assumes separate paid intervals and distinct
scores, so the tie controls call the pilot directly.

This addresses a deterministic diagnostic for the projected ranking or
centered direction in the repository's [LESSER framing](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
It supplies no uniform coverage, training outcome or elapsed-time
guarantee. Even the exact decoder uses a data-dependent top-16 boundary.
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks
for individual decisions at a fixed score cutoff and their savings.
That criterion remains separate. A useful follow-up is to price a
validated length bound acquired before full candidate gradients.

## Reproduce

Use Python 3.11.15 with assertions from the repository root.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/gate-proof
shasum -a 256 -c "$d/inputs.sha256"
(cd artifacts/tc-followup/gate && shasum -a 256 -c SHA256SUMS)
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

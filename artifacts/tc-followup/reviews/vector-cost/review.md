# The cost of returning full gradient vectors

**Supported under the stated access rules.** This independent Codex audit
covers the [vector supplement](../three-query-lower/vectors.md) and the
randomized and countable-library arguments in the [scalar review](../three-query-lower/review.md).
The [input hashes](inputs.sha256) include the [original construction](../../information/three-queries.md)
and the [path check](../three-query-path/review.md).

## Deterministic preprocessing

Take the public instance with every ordered pair of basis masks attainable.
For the centered direction test at $4/5$ the sharp worst-case counts
before learning the request are **63 arbitrary weighted vector sums or
64 individual rows**. The scalar lower bound supplies a common positive
gap of unspecified size. Full scores and orders are already available.

Write the candidates as $[P,H]$, where $P$ contains the prescribed blocks.
Giving $P$ and the actual query vectors to the simulator costs no information
about $G$ on this family. They are identical across completions, and all
queries and readout coordinates vanish on the free block. The features
determining $H$ must remain unavailable for direct inspection.

At step $j$ the weights are fixed by earlier replies. Each $w_i^\top G w_j$
for $i\le j$ is one legal scalar linear measurement, using its symmetric
coefficient. Subtract the known public-block dot. The resulting numbers
determine the projection of $H^\top w_j$ on the earlier hidden replies
and the length of its perpendicular part. A zero length needs no new
axis. For every prefix, equality of Grams identifies the two lists up to
one common orthogonal map, even with dependencies. Every prefix therefore
occurs on a valid array. In particular the simulator cannot overrun a
worst-case cap. A single map for the **stopped** list realizes the whole
adaptive path by induction. Rotation preserves all correct answers.

For arbitrary weights, 62 returns use at most $62\cdot63/2=1953$ scalar
replies. For 63 individual rows the same bound holds because their norms
are public. Both contradict the 2,016 lower bound. Conversely the 63 row
differences from one reference determine every centered sum since its
coefficients sum to zero. All rows also suffice. If a distinct pair is
announced first, two weighted sums suffice and one fails by the known-pair
scalar lower bound. The [finite example](library.md) still forces 64
individual rows for one announced pair.

## Coins and finite sets

The scalar argument works for jointly measurable strategies with independent
coins and a hard cap. Use normalized volume on the bounded open strict
promise region, shrinking the common gap as in the scalar review. Freeze
the coins and pad early stopping with constants. Given any prefix, the
next functional is fixed on that affine section. Slicing along its projected
normal has constant Jacobian there. Induction therefore gives uniform
conditional volume on the remaining section almost surely. A constant
functional leaves the law unchanged.

With positive probability the final section hits the open all-negative
ball chosen by the first nonconstant coefficient. Below 2,016 replies
a kernel direction remains. The uniform shift argument gives relatively
open pieces of this section with different strings. Thus every fixed seed
errs on positive input volume, also immediate for constant transcripts.
Fubini and the finite request grid exclude pointwise almost-sure correctness.
For bounded error, omitting a uniformly chosen difference norm and guessing
its bit fairly costs at most $1/(2\cdot1953)$ error per fixed request.
Guessing the entire table this way fails with probability $1/2$.

For a known countable family of Grams a single exact norm can separate all
distinct matrices. Each pair excludes a null quadratic zero set of weights.
This uses unrestricted real coefficients and decoding. The finite grid in
the lower bound concerns requests, while possible completions vary openly.

### Additional observation on random vector access

The completing rotation above may depend on the seed. For pointwise
almost-sure correctness, instead average over an independent Haar orthogonal
rotation of a fixed factor for each $G$. Conditional on the strategy coins
and prior replies, the unobserved action is uniform between the orthogonal
complements. Indeed fixing the images of the earlier vectors leaves exactly
this orthogonal freedom, and the next weights are already determined. Draw
each nonzero residual uniformly on its prescribed sphere. This scalar
simulation reproduces the rotated transcript law by induction. Fubini over
coins and rotations for each $G$ transfers pointwise almost-sure correctness,
so the same hard caps apply under joint measurability.

## Scope and replay

The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks how many exact cutoff evaluations can be saved. This result prices an
[update diagnostic](../../../tc-overnight/plans/training.md) after scoring.
One sum can touch all rows. No training speed, trained-model prevalence
or cutoff savings follow. The [archived panels](../../plans/direction-information.md)
have different observations. A remaining question is how much bounded
error helps weighted sums on the continuous family.

Run from the repository root with Python 3.11.15 and its standard library.
All referenced outputs matched. The [new check](check.py) uses a rational
four-row toy in which rotation changes the second weight, with zero,
repeated and dependent returns. It also checks the finite library and
all 65 randomized caps. The [output](check.txt) records those controls.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
d="$x/reviews/vector-cost"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/three_check.py" | cmp - "$x/information/three_check.txt"
for name in three-query-lower three-query-path margin-geometry vector-cost
do
    r="$x/reviews/$name"
    python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
done
~~~

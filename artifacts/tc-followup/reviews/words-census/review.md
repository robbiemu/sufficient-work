# Direction certificates with three bits per candidate

**Reproduced on the retained panels.** This internal Codex audit covers the
[angle census](../../angle-bits/README.md) at [manifest](../../angle-bits/SHA256SUMS)
SHA-256 `5258bb32efabf378a85674849d39ee461b912e4ca746df8b92b9d00bb3b897e3`.
The split check, decision log and counts reproduced byte for byte. I found
no incorrect assurance or reference leakage. A numerical limit of the
pair decoder appears below.

## What passed

The [plan](../../plans/angle-bits.md) includes 64 primary, eight additional
and 32 paired panels. The paired panels have a second projection. Each
uses a first query and a four-query mean, giving 272 comparisons. The
queries share examples and earlier results were known. All proxy
rankings reached Kendall .5. Ten directions failed. At every tested
width from two bits through exact lengths, all 262 good directions were
certified before probe 64 and all ten failures paid 64. With one bit four
good directions also paid 64. With zero bits 153 did.

First queries with three bits gave the following full candidate charges.
The set decoders recover the full winners. The direction gate certifies
the centered cosine for the proxy winners.

| Projection | Good | Direction at zero | Direction paid | Global upper order | Adaptive pairs | Joint rank and direction |
|---|---:|---:|---:|---:|---:|---:|
| Primary suffix | 64/64 | 17 | 973 | 1,551 | 1,018 | 1,668 |
| Extra suffix | 8/8 | 0 | 271 | 316 | 294 | 337 |
| Paired suffix | 28/32 | 1 | 1,176 | 1,295 | 1,211 | 1,405 |
| Paired key lines | 29/32 | 0 | 1,357 | 1,459 | 1,391 | 1,534 |

On primary first queries direction preceded identification on its own
path 60 times. It beat adaptive pairs 36 times and cost more 28 times.
At `challenge5-text` the order changed and the fourth bit raised the
direction cost from 28 to 30. On `70-math` the first-query suffix had
14 hits and failed direction. The [check](check.py) lists all ten failures.

For `challenge7-letter` the first-query suffix kept 15 of 16 winners.
At zero probes the score intervals permitted 158 sets. The numbers with
zero, one, two and three replacements were 1, 41, 93 and 23. For each
one let $P,Q,T$ be the visible squared lengths and dot product of the
two centered sums with coefficients $3,-1$. Let $W$ sum the upper lengths
of the switched rows. At scale one the [gate inequality](../../gate/safety.md)
gave $10T-4(P+Q)-72W^2>1.27P>0$ throughout. Common hidden terms may
vary freely. Direction was certified immediately. Adaptive pairs paid
eight for the true set. The gate path identified it at 18 and the rank
proof arrived at 36.

## Information and arithmetic

I reconstructed the dyadic Grams from the compact files. The
[integer congruence check](../../scales/positive.py) passed for 2,088
components, including each paired key projection and its attention
remainder. These permit one orthogonal realization of all proper suffixes
and the key lines in the summaries. I formed 49,664 six-bit candidate
fields across those projections before selecting a depth. Coarser words
use their leading bits. The shallowest proper suffix reaching 90% was
determined by the query alone in every case.

I bracketed the boundary cosines by bisection at 224 fractional bits
and exact double-angle comparisons. Testing both endpoints and any
interior maximum gave the recorded outward score ticks and rounded
length bounds on all 121,856 candidate cases. This check assumes resolved
comparisons. See the [angle review](../angle-theorem/review.md) for
contacts and the [gate review](../gate-proof/review.md) for the proof.

Each policy started with fresh purchase history. The reply supplies one
full numerator, hidden squared length and dots with earlier purchases.
The pilot can use only the selected field, visible data and query before
the first reply. The simulator sees full lengths to generate the fields
and checks the reference separately. I rebuilt the stops, orders and
Gram contractions, reusing the reviewed scalar searches. Grouping the
possible sets by the largest excluded lower key gave the same 22,988
oversized lists and 588,035 enumerated sets. The original shared paths
made 70,852 angle calls in this branch. The reporting grid delays an
existing proof. It saved 3,024 primary first-query rows at three bits
against 3,123 with immediate reporting.

## What gets cached

Three bits read for each of 64 candidates cost 24 bytes per request.
Storing every proper suffix costs 144 or 288 bytes per panel before
identifiers and validation. Count one or four full query gradients on
either route. Logical block visits omit forward passes, readout, other
parameters, decision work, storage and the selected update.

For both primary queries a separate full setup costs 4,096 candidates.
The two subsequent requests cost 1,995 full candidates or 1,540 distinct
ones. Including that setup and all projected rows gives the following
block totals. In the reuse row I held both paths fixed and used cached
first-query purchases for either projected or full work on the mean.

| Primary service | Restart after projection | Resume after projection |
|---|---:|---:|
| Direct on each request | 49,152 | 49,152 |
| Setup and both requests | 54,274 | 50,028 |
| Same, retaining the first purchases | 49,368 | 46,116 |

Direct scoring with the same number of gradient slots per panel between
requests would cost 43,314 visits. That storage allowance is computed
after the first path. With room for all gradients direct scoring pays
24,576 once. A fair next comparison would fix storage in advance. These
counts establish no runtime or training outcome. I ran no model. The
top-16 boundary depends on the panel. The individual fixed cutoff in
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) has a
separate [theorem](../../angle-bits/theorem.md).

## Boundary of the pair replay

Every fully paid score interval was strictly separated from the next on
these panels. Outside them, the [pair loop](../../angle-bits/replay_words.py)
can encounter two already purchased rows that its integer ticks cannot
separate. A service needs exact comparison with ID priority or charged
completion here.

In Gram ticks put $M=2^{32}$ and $t=0$ or $1$. For orthonormal axes
take $h_i=\sqrt M(e+e_i)$ and $u_i=\sqrt M v+\sqrt t\,y_i$, $0\le i<64$.
Use hidden query $\sqrt M v$ and visible query
$$
p=2\sqrt M e+\frac{t}{\sqrt M}\sum_i i e_i+
\sqrt{5M-\frac{t^2}{M}\sum_i i^2}\ z .
$$
The projection retains exactly 90% of query energy. Every full key
$(3M+it)/\sqrt{3M+t}$ lies strictly between ticks 113511 and 113512.
At $t=0$ the keys tie and at $t=1$ they strictly increase. Both three bits
and exact lengths lead to the assertion after 17 purchases in either
case. The unresolved pair consists of IDs 15 and 16. Both have already
been bought. The check preserves all four stops.

## Reproduce

From the repository root with Python 3.11.15 and NumPy 2.3.5, run

~~~sh
set -eo pipefail
x=artifacts/tc-followup
a="$x/angle-bits"
r="$x/reviews/words-census"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(cd "$a" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$a/data.py" | cmp - "$a/split.txt"
python3.11 -B "$a/replay_words.py" | cmp - "$a/outcomes.json"
python3.11 -B "$a/results.py" | cmp - "$a/counts.txt"
python3.11 -B "$r/check.py"
~~~

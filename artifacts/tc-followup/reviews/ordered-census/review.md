# Ordered selection and one-pass cost audit

**Reproduced.** This internal Codex audit covers the numerical censuses
for [priority selection](../../exact-set/README.md) and
[streaming](../../stream/README.md). The respective manifest SHA-256 values are
`d714b6cc35d8639bfee5733a2018519e5f09c89df888be978fa59b3e8723615d` and
`fef95f0b137ce87d520aabc5b31064e60731fd39395db26898b3f59bc314a5ad`.
The [inputs](inputs.sha256) pin the plans, readers and summaries. Both CSV
files and both count reports reproduced byte for byte. Every receipt field
agreed with the [checks](check.txt). All 18 cost rows in the two reports
passed the [table comparison](tables.py).

## Decisions and self-check

I reconstructed the 64 primary, eight extra and 32 paired panels directly
from their packed component Grams. [The reader](panels.py) uses units of
$2^{-192}$. After the head there are $L$ backward blocks, six or twelve.
The first includes the final normalization and the last includes the
embedding. Each panel uses the 15 nonempty subsets of four query
gradients. Scaling a subset sum to a mean preserves rankings and energy
fractions. All 208 first and mean top-16 lists agreed in order with the
earlier reference logs.

Each of the 1,800 component matrices passed an integer positive definiteness
check. At a positive pivot $p$ with trailing row $z$, subtract
$\lfloor z_i z_j/p\rfloor$ in the remaining square of size $m$, then
subtract $m$ from its diagonal. The exact Schur complement exceeds
that integer matrix by a symmetric matrix
with diagonal above $m-1$ and off-diagonal magnitudes below one. Strict
diagonal dominance and induction justify the certificate. All 1,560 calls
had positive visible candidate lengths and positive remaining query energy
at every proper depth. No call required refusal.

The [independent calculation](check.py) assigned ordinal ranks to all exact
signed squares with open-end and ID tags. For the upper search I sorted
all proper prefixes at or above the last winner in decreasing key order.
Each such prefix purchases the next block. Nesting makes this the heap's
purchase order. For the opposite search I reversed the entire order.
I checked both actual readers against the full callback sequences, ordered
IDs, winner masks, terminal depths, charges and bounds on the opposite
price. The two bounds use only the unselected rows at their observed depths
and the acquired prefixes of the selected rows.

The upper search certified its minimum on every call. Both cut neighbors
were strictly positive with no cut tie. The opposite procedure reached
full depth everywhere. A simpler certificate also worked throughout.

* On 63 first calls the upper cost was at most $48L$, already a lower
  bound on the opposite price. At `openbook0-letter` it was 164 against
  384 direct. Only the 16 winners were completed. The reported opposite
  price interval was $[350,384]$.
* Each of the remaining 41 first calls had a fully observed outsider with
  nonnegative score. Every unfinished winner could still fall below that
  score, forcing the opposite price to $64L$. Across all subsets the two
  cases numbered 999 and 561. These receipts leave the incremental benefit
  of retaining every prefix for the full self-check open.

## One active row and batches

For each arrival I used the true kth key of **all** prior rows, including
discarded ones. A discarded row was already below a nondecreasing
boundary, so this independent reference gives the same threshold as a
heap of completed rows. I froze the threshold before each chunk.
All ten deterministic streaming and storage controls returned the true
set. Their ordered callback requests agreed with separate calculations
using fresh histories. The fixed screens used the first depth reaching
the specified query fraction. The wave calculation advanced exactly
the required upper-search prefixes.

For uniform order I conditioned on each possible number of predecessors.
Among all subsets of that size I counted those with fewer than 16 true keys
above the current upper key. The exact average agreed with the reported
rank formula for both visits and full rows. A six-row example with an open
upper contact and a tie at the cut passed all 720 permutations, five cuts
and four chunk sizes. The original four-row controls also reproduced.

**Order can cost a factor of four here.** Take query $(1,1)$ with the first
coordinate visible. Give the first 48 rows $(-1,1)$ and the final 16
$(1,1)$. Before all the winners arrive the completed boundary, when
defined, is zero. Every remaining negative head could beat it. ID order
pays 64. Reverse order and the optimum pay 16 because each negative head
has upper score one, below $\sqrt{2}$. A given negative row is skipped
exactly when it follows all 16 winners. The uniform expectation is
$64-48/17=1040/17$.

## Comparable charges

The first 104 queries cost 744 common query blocks. Add at least 6,656
candidate forwards and heads. The following costs count candidate
transformer blocks. Dense execution advances every lane through its chunk
maximum. The final column counts the resulting full traversals.

| Policy | Visits | Logical full scores | Dense visits | Slots reaching last block when dense |
|---|---:|---:|---:|---:|
| Direct | 47,616 | 6,656 | 47,616 | 6,656 |
| ID stream | 43,502 | 5,175 | 43,502 | 5,175 |
| ID chunks of 4 | 43,868 | 5,287 | 46,988 | 6,428 |
| ID chunks of 8 | 44,193 | 5,391 | 47,424 | 6,592 |
| ID chunks of 16 | 44,763 | 5,576 | 47,616 | 6,656 |

The ID stream makes 33,079 proper-prefix comparisons plus heap work.
Head order takes 41,081 visits and 13,312 candidate forwards if the initial
tapes are discarded. Priority and waves take 36,929 visits with continuation,
completing 3,212 candidates. The peak of six counts depth groups per wave.
Either method may keep 64 tapes. Repeating the entire prefix for every
purchase costs 156,868 visits. If the initial heads and every such purchase
each need a fresh forward, that convention costs $6,656+36,929=43,585$
forwards. Restarting once per survivor at 90% and 15/16 query energy costs
58,150 and 58,308 visits respectively.

For means and all subsets the reported query totals of 744 and 11,160
count one batch per call. Individual examples without reuse cost 2,976 and
23,808 blocks respectively. The subsets overlap and reuse studied panels.
Dot products, norms, sorting, activation storage, numerical verification and
any selected update require separate accounting. The simulator can read
complete matrices and cache evaluations across policies. Each policy pays
its own logical costs.

This verifies retrospective counts under the independent completion
oracle. I did no timing, model execution or training evaluation. The
panel-dependent sixteenth score leaves [T's fixed-cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
separate. The general competitive proof and the earlier pair comparison
are outside this audit. A useful next check would fix the tape budget in
advance and charge both recomputation and idle lanes.

## Reproduce

Run from the repository root with Python 3.11 and assertions. I used 3.11.15.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
x=artifacts/tc-followup
r="$x/reviews/ordered-census"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$x/cutoff/inputs.sha256"
for d in "$x/exact-set" "$x/stream"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
  python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
done
python3.11 -B "$x/stream/controls.py" | cmp - "$x/stream/controls.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B "$r/tables.py"
~~~

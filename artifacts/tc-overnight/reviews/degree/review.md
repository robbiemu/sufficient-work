# Independent review of the degree and cover pilots

**Verdict — supports both notes under the stated assumptions.** A fresh
Codex review checked [the degree rule](../../t/theory/pilot-degree.md) and
[the count cutoffs](../../t/theory/pilot-cover.md). The checkout base was
`40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The
[input hashes](inputs.sha256) identify the exact texts, code, transcripts
and supporting arguments reviewed. Both original replays matched their
transcripts byte for byte. The [independent calculation](check.py) uses
only the Python standard library. Its [output](check.txt) agrees.

## What the bounds settle

Use two fixed total orders on 64 IDs with a consistent priority for ties.
Draw 32 distinct IDs uniformly before seeing the other scores. A bad
order has at least 505 discordances since 504 gives Kendall $\tau=1/2$.
Each probability concerns approval on a fixed bad panel. The fraction of
bad panels among approvals can still reach one.

| Approval rule | Population assumption | Finding |
| --- | --- | --- |
| $D\le5$ or $X-D\le4$ | Any two orders | Upper bound $89928547421271608/\binom{64}{32}<0.049071$ |
| $X\le57$ | Deleting nine rows can remove all inversions | Exact maximum $3637169/82346418$ |
| $X\le57$ | Nine deletions leave at most two inversions | Upper bound $28825194571/597752648262$ |
| $X\le58$ | Even with all inversions covered by nine rows | Witness $21540077/408580074>0.05$ |

The largest unrestricted 5% count cutoff lies **between 48 and 57**. The
[earlier bound at 48](../../plans/selection-supplement.md#two-more-single-task-kendall-gates)
replays with hinge radius 61 and divisor 13. The upper bound at 57
requires separate knowledge of the population. Finding a cover in the
pilot alone cannot establish the population hypothesis.

## Proof checks

**Degree rule.** In the inversion graph let $X$ count sampled edges and
$D$ be the maximum sampled degree. The residual $X-D$ is the minimum
edge count after deleting one sampled vertex. Both test statistics are
monotone in the edges, so dropping to 505 edges is safe. Conditional on
including the chosen maximum population degree vertex with six or more
sampled neighbors, deleting anyone else leaves at least five edges.
Consequently a pass needs at most four edges on the remaining 31 IDs.
Each such set contributes at least ten to the radius-14 hinge. Shifting
two neighbor lists to their union and intersection preserves the paired
sum of edge counts and weakly increases their spread. Convexity justifies the
hinge upper recursion even though its branches can maximize separately.

The ordered incident-edge count is bounded by concentrating the degree
sum into entries at the maximum degree and one remainder. Its coefficient
in the second moment is nonnegative. Every passing sample satisfies
$2X\le160$ and $2X\le128+n_5$ where $n_5$ counts its degree-five vertices.
The residual branch has $2X\le70$ by itself.
The independent replay evaluates both hinge tables by vectors indexed by
edge count. It solves the first centered moment inequality by canceling a
positive pass count and the second by integer bisection. The feasible
counts form an initial interval by concavity of the square-root side
minus the affine side. This recovers the bound without using quadratic roots.

For example, two reversed sixes and two interchanges of adjacent fives
give $X=80,D=5$. Conversely, sampling both leading rows and exactly six
of the next 24 in the block exchange gives $X=12,D=6$. The degree rule
rejects this second sample. The two rules can thus disagree in either
direction. Their separate guarantees do not justify taking the union.

**Cover rule.** The 531 pairs touching nine rows allow at most 26 missing
edges, or 28 after dropping two residual edges. Three sampled special
rows already force at least $90-28=62$ inversions. Two sampled special
rows yield 61 possible edges and need four absences at cutoff 57.
The replay counts failure by enumerating at most one ordinary row with
two missing incidences. It maximizes over overlaps separately for each
pair and uses a dynamic program for which special pairs are missing.
This relaxation includes every feasible configuration. The 8,424 and
12,463 profiles give the reported upper counts. Conditioning on each
special subset and convolving the ordinary rows by their numbers of
sampled neighbors verifies the strict-order witnesses directly. Both
have 505 inversions. The first attains the 57 bound for zero residual
edges. The calculation gives only an upper bound with two residual edges.

## Adaptive scope

Under the [pre-ranking oracle](../../t/theory/prehead.md#information-and-an-extension-principle),
unprobed rows reveal only IDs. Neither the cover identities nor a complete
head ranking are given. Under a uniform relabeling, after each history
the remaining positions are uniformly assigned to the unprobed IDs.
Fix the private randomness and pad any early stop to 32 distinct probes.
A passing restriction extends to the corresponding population promise
by appending all missing IDs in common order. This adds isolated vertices
and preserves any inherited deletion bound. Conversely each promise is
hereditary, including the degree disjunction.

Probability-one approval on every promised panel forces approval on
each extendible history except for a null set of seeds. For a fixed
scored hard panel there are finitely many relabelings and probe lists.
Choose one completion per extendible history before taking the union
of those null sets. Averaging then gives a fixed bad relabeling with at
least the stated extension probability. The lower bound for numerical
replies uses the oracle's free score intervals to append unseen vectors
while keeping every observed reply unchanged. The toy replay checks all
six-row relative orders for two analogous promises and all 720 labelings
for one adaptive four-probe policy.

Thus the degree rule is minimax for probability-one coverage of its
population disjunction. Its numerical risk bound may have slack.
For the degree-only promise, the four universal vertices and six
reversed tens force approval with probability at least
$565750599880365/10717100239430354>0.05$ at degree seven. Five is feasible
and six remains open here. For coverage of every population count up
to the cutoff, the 57 maximum is minimax under the nine-row cover.
The 58 witness rules out probability-one coverage through 58 at 5% risk
even in the unrestricted oracle.

These findings concern prospective Kendall decisions. They give no
joint guarantee with other gates, update-direction guarantee, observed
coverage or timing result. No panel outcomes were consulted.

## Replay

Run from the project root with Python 3.11. The review used 3.11.15.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/degree
theory=artifacts/tc-overnight/t/theory
shasum -a 256 -c "$review/inputs.sha256"
for pilot in degree cover
do
    python3.11 -B "$theory/pilot_$pilot.py" | diff -u "$theory/pilot_$pilot.txt" -
done
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
(cd "$review" && shasum -a 256 -c SHA256SUMS)
```

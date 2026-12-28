# What ordered block access costs for top-k membership

**Supported under independent unrestricted completions.** This internal Codex
review covers the [theorem](../../exact-set/README.md) at SHA-256
`89de9de0f066099eb422a3422cd858f8655bee64613c2edd4acf9c06b0f90b48`
and [manifest](../../exact-set/SHA256SUMS) at
`d714b6cc35d8639bfee5733a2018519e5f09c89df888be978fa59b3e8723615d`.
I checked the proof, the two search directions and the single-purchase
comparison against the [plan](../../plans/progressive-set.md). The full
progressive census has a separate audit.

## What the transcript forces

At hidden length $t$, Cauchy gives the best possible unnormalized key
$(a+\sqrt v\,t)/\sqrt{d+t^2}$ by aligning all remaining coordinates with
the hidden query. Its derivative has the sign of $\sqrt v\,d-at$.
For $a>0$ the unique maximum occurs at the hidden vector
$(d/a)q_{\rm hidden}$. For $a\le0$ the function increases strictly
towards $\sqrt v$. Negation gives the lower end. This works even with a
single remaining coordinate.

At a numerical contact an outsider can beat a winner only if both ends
are attained and the outsider has smaller ID. For example, with
$q=(1,1)$, row 0 with head $-1$ has open supremum 1. Row 1 at $(1,0)$
wins outright. The open tag must precede ID in the comparison. With a
strict gap in the other direction two sufficiently close finite choices
give the reversal. The choices can coexist since hidden blocks are
unrestricted across rows. They give the same replies up to the stop
even for an adaptive procedure.

Every unfinished row can take both signs. Thus the unresolved comparisons
between unfinished winners and unfinished outsiders form a complete
bipartite graph. A sufficient transcript must finish one side. After all
winners finish each outsider needs just the first prefix with upper key
below the last winner. Finishing the outsiders instead gives the dual
test. This proves $\min(P_+,P_-)$ for **unordered membership**. A
nonnegative best outsider forces every winner to finish by a single-row
change. A nonpositive last winner forces the opposite side. If the
remaining query can vanish, $q=(1,0)$ and heads $+1,-1$ already settle
top one for free.

When the upper queue advances an outsider, an unreported winner remains.
The outsider thus has upper key at least the true cut key. Once below it, the
outsider can never return to the front before the stop. When the last
winner leaves, all outsiders must be below that key. This gives exactly
the required depths. The [reader](../../exact-set/scan.py) reverses ID
priority as well as score for the bottom search. The strictly increasing
signed square preserves the order in common Gram units.

## What the reader knows

The best outsider lies between the two maximal remaining endpoint keys.
The cost to finish the opposite search increases weakly with that
threshold. An upper search costing at most the lower estimate certifies
optimality. A cost above the upper estimate certifies excess work. The
bracket can be genuinely undecided. At $q=(1,1)$ and $k=2$, take
$(1,1),(1,1),(-1,y)$. Upper pays two with bracket $[1,3]$. For $y=-1$
a single purchase certifies the loser at $-\sqrt2$. For $y=1$ the zero
score forces both positive rows to finish too.

The [simulator](../../exact-set/replay.py) prepares all replies but passes
only the query energy schedule and the requested successive dot and
squared norm to the reader. I found no reference-dependent purchase.
Consistency with a fixed scorer matters. For energies $[1,2]$ and two rows
each reporting $(0,2)$ then $(0,1)$, the guards accept nested intervals
despite the impossible decrease in squared norm. This falls outside the
stated contract.

## Sharp factor

Write $C>0$ for the full cost of one row under the common schedule.
Choosing the smaller side costs at most $nC$. If the other side is
cheaper, even its completed rows cost $\max(k,n-k)C$. To force the ratio,
run any deterministic policy on the two extreme groups. Alter only the
last coordinate first completing a group. All earlier replies agree.
This row moves to zero, preserving membership. Each unfinished opposite
row can independently cross zero, forcing total cost $nC$. In hindsight
the unchanged group alone suffices since its extreme score lies strictly
beyond every opposite head's range. Its size is at most $\max(k,n-k)$.
Zero intermediate coordinates preserve the argument at any depth. The
sharp $4/3$ at 16 of 64 concerns continued candidate block visits.
Common setup, restart costs and randomized policies need separate analysis.

## The earlier pair comparison

The [replacement](../../exact-set/keys.py) compares exact paid keys with
closed ticks. If both critical rows are points then their distinct ID
keys already order them by the lower sort. Every unresolved iteration
therefore buys at least one new row and strict separation certifies the
answer. The [old loop](../../angle-bits/replay_words.py) asserted after
17 purchases on both the tie and strict examples at both widths. The
replacement paid 64 and recovered each set. Widening the initial boxes
can still raise the cost relative to exact attainable endpoints.

In all 1,904 retained comparisons the two loops matched the same ordered
purchase paths and charges. The old loop returned 1,690 early sets matching
the reference. On the other 214 it returned `None` after buying every
row, leaving the answer to direct scoring. The replacement returned all
1,904 reference sets. Its interval inputs use the chosen projection and
the declared word or exact length. The full data provide the encoded
fields, individual paid scores and the separate reference.

## Scope and replay

This supports the membership part of
[T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
and gives a refinement for a nominated
[head set](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md).
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks about a fixed individual cutoff. The cut here depends on the panel.
Preservation of full rankings or update direction in the
[LESSER framing](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
remains a separate question. The oracle lower bound need not hold with
extra model constraints. No model timing or training outcome was checked.
One follow-up is how a limit on live activation tapes changes the price
when interrupted rows must restart.

The [commands](commands.sh) reproduced `controls.txt` and `pairs.txt`
byte for byte. I independently checked both cuts on three rows with two
purchasable blocks, four queries and 18 choices per row. At each of the
46,656 cuts I tested all 27 depth assignments against explicit finite
completions. These alternatives alone give a lower bound for unrestricted
completions. It matched the proved sufficient procedures under all four
schedules, including a free first or last block. The implementation reports
unit prices. I rescored its depths separately. Both opposite brackets and
the deterministic factor held.

From the repository root with Python 3.11.15 and assertions enabled, run

~~~sh
set -e
r=artifacts/tc-followup/reviews/ordered-price
(cd "$r" && shasum -a 256 -c SHA256SUMS)
bash "$r/commands.sh"
~~~

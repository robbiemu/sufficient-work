# Batched top-16 selection

**Supported and reproduced.** This internal Codex review covers the
[batch proofs and counts](../../batches/README.md) at the [pinned
revision](inputs.sha256). All five published outputs matched byte for byte.

## Prices and information

Under the [ordered oracle](../../exact-set/README.md#the-observation-model),
independent tails and positive remaining query energy let any unfinished
outsider beat any unfinished winner. Thus a sufficient transcript completes
one side. Completing the winners forces the depths $a$ and completing the
outsiders forces $c$, including open endpoints and ID priority. A fixed
group pays its maximum required depth, floored at the common start. Each
priority advance has a member still able to reach the last winner because
some winner remains unreported. Nested bounds prevent overspending. The
reverse search uses the reversed ID priority too.

With free regrouping each level needs enough whole issues for its required
rows. Sorting required depths once packs every level tightly. This proves
the hindsight minimum $\min(J(a),J(c))$. For supplied groups at depth zero
with $b$ dividing $k$ and $n$, the smaller-side search spends at most $nL$
against the other side's floor $\max(k,n-k)L$. The matching adversary
works because homogeneous groups keep the two sides from completing on
the same issue. Changing one final coordinate on the first completing
issue to yield zero preserves the path to that issue and forces every
opposite group to finish. The opposite side alone would have sufficed.

[Independent checks](check.py) enumerated all 21 reachable depth profiles
on 1,296 two-step panels of four rows, with three cuts, three pairings
and all three common starts. Direct interval separation agreed with both
minimum prices. On the four-row fork only two advances of pair $(1,2)$
attain four visits for $y=2$. Those advances force eight visits for $y=-3$
where six suffice. Swapping the first two IDs preserves this conflict.
The contender with upper endpoint one would then win an exact tie, so the open
tag is essential to exclude it at depth one.

## First queries

I rebuilt the first query (ID 64) and candidate summaries from the packed component
Grams. Recomputing the cutoff among completed rows gave the exact ordered
callback sequences for the fixed 15/16 and adaptive readers on all 104
panels at six widths. Serial, priority and adaptive answers all matched
the full sets. The public query sets the common depth. The simulator
preloads summaries. Each decision was reproducible from the paid
prefixes. The certificate calculation received only those histories.
The greatest observed outsider lower key lies below or at its true best
key. Using it can only shorten the competing depths. Even this lower bound
on the opposite price covered the charge in all 624 cases.

At width 16 the charge was 39,184 against 39,072 in hindsight and 47,616
direct. Exactly 100 certificates proved equality. The prefix added 32 on
`openbook0-letter` and 16 on `160-same`. Grouping added 48 on
`openbook2-letter` and 16 on `70-program2`. Serial order matched every
row's stopping depth at this width. Repeating the prefix on the 5,168
relaunched rows raised the charge to 58,736. Taking all relaunched rows
to completion cost 61,824. Add 6,656 initial candidate forwards and heads,
another 5,168 on restart, and 744 common query blocks.

These are retrospective block counts with full-width synchronized issues.
Timing, storage costs and training utility remain unmeasured. The sixteenth
score depends on the panel, leaving [T's fixed-cutoff
criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
open here.

## Replay from the repository root

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
x=artifacts/tc-followup
r="$x/reviews/dense-selection"
d="$x/batches"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$x/cutoff/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
python3.11 -B "$d/certificate.py" | cmp - "$d/certificate.csv"
python3.11 -B "$d/check_report.py" | cmp - "$d/certificate.txt"
python3.11 -B "$r/check.py"
~~~

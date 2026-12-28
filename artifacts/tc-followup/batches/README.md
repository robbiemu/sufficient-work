# What if the backward pass runs in batches?

**One reordering nearly eliminates the cost of choosing the groups.** For the first query on each of 104 archived Pythia panels, advance all rows until the query's visible gradient contains at least 15/16 of its squared norm. Sort once by each row's upper score and keep consecutive groups of 16 intact. The exact top-16 search used **39,184** candidate block visits, versus 47,616 direct and 39,072 for the best sufficient transcripts even with free regrouping. It certified optimal cost from its own observations on **100 of 104** requests. Every selected set agreed. Without continuation, rerunning the prefix for groups that needed more work cost 58,736 visits.

[Retrospective plan](../plans/dense-selection.md) · [Self-check plan](../plans/group-check.md) · [Reader](reader.py) · [Costs](counts.txt) · [Certificates](certificate.txt) · [Individual row theorem](../exact-set/README.md)

## Price of keeping the group intact

Use the [ordered oracle](../exact-set/README.md#the-observation-model). There are $n$ rows and $L$ blocks. The full query is public and has positive energy remaining at every proper prefix. Each block issue advances $b$ rows at the same depth, costing $b$ visits. Assume $b\mid n$. A fixed partition can be given at the head or once every row has advanced through $d$ blocks, all charged. In the second case the partition can depend on the observed prefixes. Store states for continuation. Score bounds have the priority and unattained-end tags from the individual rule. There is no cost credit for an idle lane.

Write $a_i$ for the row depth needed by the **upper** certificate. Each winner needs $L$ and every outsider needs the first depth with upper key below the true last winner. Define $c_i$ by reversing the order. For any fixed grouping $\mathcal G$ after a mandatory common depth $d$, put
$$
 A=b\sum_{G\in\mathcal G}\max\{d,\max_{i\in G}a_i\},\qquad
 C=b\sum_{G\in\mathcal G}\max\{d,\max_{i\in G}c_i\}.
$$

**The exact minimum is $\min(A,C)$.** An unfinished winner and an unfinished outsider can always be inverted, since both signs remain possible. Thus all winners or all outsiders must be known. Completing either side forces its listed depths and these are sufficient. A fixed group pays its largest needed depth on every row.

The following procedure always spends $A$ without knowing the winners. Compare the greatest remaining completed key with every unfinished group's maximum upper key. Output that completed row when it leads, otherwise advance the leading group one block. When a group finishes, put each of its exact rows into the completed queue. Stop at $k$ reported IDs. Every reported row dominates all remaining ones. Each advance has a member with upper key at least the true kth key, since some winner remains. At that depth this member still needs a step for the upper certificate. Hence the group never exceeds its required depth. Reversal realizes $C$. At positive best outsider score the upper search is always optimal for its fixed groups.

For $d=0$ with $b$ dividing both $k$ and $n$, the deterministic worst factor $n/\max(k,n-k)$ remains sharp over **supplied** partitions. Choose the direction completing the smaller side. The opposite price is at least $\max(k,n-k)L$. For necessity, use the [two-head adversary](../exact-set/README.md#a-sharp-deterministic-worst-case), with heads constant on each group. Make one score zero in the group whose last block would first complete a side. All opposite groups must finish, while buying just that opposite side from the outset would suffice. The hidden change can be put in the last block.

## The price allowing regrouping

For depths $a=(a_i)$ define
$$
                     J(a)=b\sum_{h=0}^{L-1}
                     \left\lceil\frac{\#\{i:a_i>h\}}{b}\right\rceil .
$$
For free use of any groups from the head, the minimum sufficient transcript costs $\min(J(a),J(c))$. Counting the needed rows at each step proves necessity. **Even a single partition suffices in hindsight.** Sort by decreasing required depth and form groups consecutively. Every level's required rows then form a prefix. The last partial group at each level pays its idle lanes, exactly the indicated rounding. The groups can advance together from the head. This uses the answer in hindsight. One fixed rule can try this particular certificate first and fall back if it fails on another input.

**Check with only the observations already paid for.** On finishing the upper search, all true winners are known in full. Every outsider's first sufficient depth can be read from its observed upper keys. Thus $J(a)$ is known. Let $\ell$ be the greatest observed outsider lower key at its stopping depth. In defining $c_i$, leave each outsider at $L$ and for a winner take the earliest lower key above $\ell$. These depths $\underline c_i$ cannot exceed the true $c_i$, since $\ell$ is at most the best outsider's actual key. The quantity $\min(J(a),J(\underline c))$ is therefore a lower bound without requiring any extra scores. Equality to the issued cost proves optimality even against a reader allowed to regroup freely. When $J(\underline c)\ge J(a)$ the exact minimum is known even if the policy used more.

### Why a reader cannot always match it

Take $n=4,k=1,b=2$, readout the first coordinate, query $(2,1,1)$ and rows
$$
                   (4,0,y),\quad (1,-2,0),\quad(-1,4,0),\quad(-1,0,0).
$$
Both $y=2$ and $y=-3$ give a positive best outsider and winner 1 using one-based indices. For $y=2$ the winning unnormalized score is $\sqrt5$. Only rows 1 and 2 need the first step and only row 1 the second. Optimal cost four requires advancing the first pair twice. The inputs are identical through the commitment to that second step.

For $y=-3$ the winning key is one. All four need the first step. Only rows 1 and 3 need the second. Row 2 has **open** upper endpoint one after the first step. The ideal cost is six. Continuing the first pair twice forces another two batches for rows 3 and 4, making eight. Reading the second pair earlier would lose optimality in the other panel. The [exact control](controls.py) also tests fixed groups and the first-completion adversary.

## What ran

The [replay](replay.py) checks every individual group depth against the fixed-partition optimum on the retained Grams. Every true 17th score was positive, checked only after running the policies. All choices include one forward and head per row and one full validation batch per request. The first queries require 744 common validation blocks. Accumulating dots and squared lengths and checking the inequalities are extra. The priority implementation can use a heap of groups and completed keys, updating a group maximum in $O(b)$ key comparisons per advancement. At the common prefix charge a sort of $n$ keys. Retain the observed bound histories, at most $n(L+1)$ keys of each kind for the optional self-check. Ordering a live batch can move its activations. The counts assume these states can be permuted and resumed. They include no timing or claim about actual training utility.

**First query per panel.** Each column is candidate block visits at the named width. ID order, readout cosine and head upper bound fix the partition at the start. The energy columns pay a common prefix then sort once by the upper key. The adaptive control starts from the head. At each step the leading unfinished upper key determines the depth to serve. Advance the highest $b$ remaining keys at that depth. Full keys compete individually for reporting. Since the number at any unfinished depth is a multiple of $b$, each issue has a full group. The mixed-group count in [the log](prices.csv) counts advances using rows from multiple predecessor batches, excluding the first step.

| Width | Hindsight | Adaptive | ID | Readout cosine | Head upper | 90% | 15/16 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 36,929 | 36,929 | 36,929 | 36,929 | 36,929 | 36,939 | 37,006 |
| 4 | 37,256 | 37,272 | 44,828 | 42,832 | 42,888 | 37,404 | 37,384 |
| 8 | 37,808 | 37,888 | 46,976 | 45,616 | 45,632 | 37,992 | 37,944 |
| 16 | 39,072 | 39,472 | 47,600 | 46,784 | 46,816 | 39,280 | 39,184 |
| 32 | 40,352 | 41,216 | 47,616 | 47,360 | 47,360 | 40,480 | 40,416 |
| 64 | 47,616 | 47,616 | 47,616 | 47,616 | 47,616 | 47,616 | 47,616 |

At width 16 the $15/16$ policy finished 3,824 full candidate slots and saved visits on 77/104 first queries. Its totals for primary, extra and paired cohorts were 17,456/24,576, 4,432/4,608 and 17,296/18,432. The adaptive control mixed groups 1,192 times. It was optimal on 93 panels. With the mean of four queries the $15/16$ policy cost 37,312 against the 36,848 minimum. Across the 15 overlapping subsets per panel it cost 576,192 against 571,008. The 90% schedule was slightly cheaper at both of these wider query sets. These comparisons are retrospective.

### A certificate and a simpler execution order

After seeing the preceding totals, [check the fixed 15/16 schedule](certificate.py) on the 104 first queries. For every width the opposite lower bound was at least the issued cost. Thus the upper optimum under free regrouping was identifiable on every request. At width 16 the [four excesses](certificate.csv) split exactly as follows. The mandatory prefix adds $J(\max(a,d))-J(a)$ with coordinatewise maximum. Keeping groups fixed adds the remainder.

| Request | Minimum | Prefix | Grouping | Paid |
|---|---:|---:|---:|---:|
| openbook0-letter | 176 | 32 | 0 | 208 |
| openbook2-letter | 208 | 0 | 48 | 256 |
| 70-program2 | 304 | 0 | 16 | 320 |
| 160-same | 704 | 16 | 0 | 720 |

A second execution finishes or excludes each group in its initial sorted order, using the current kth completed key, with no further interleaving. This is safe since that threshold can only increase. It matches every width-16 first-query cost here. At width one it loses four visits across two requests. Only groups whose initial maximum upper key reaches the true kth key need any continuation in this execution. Every group with lower maximum comes after all groups containing winners. At width 16, starting these groups again costs 5,168 additional forwards and 58,736 total candidate block visits. Another control that runs every such group all the way to full after restarting costs 61,824. Both lose to direct. The [streaming comparison](../stream/README.md) gives the cost of dispensing with simultaneous tapes.

## Reproduction

From the repository root with Python 3.11 and assertions. The checks use only the retained component summaries. The serial and priority schedules each charge their own inputs.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/batches
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
for pair in controls:controls.txt replay:prices.csv report:counts.txt certificate:certificate.csv check_report:certificate.txt
do
  python3.11 -B "$d/${pair%:*}.py" | cmp - "$d/${pair#*:}"
done
~~~

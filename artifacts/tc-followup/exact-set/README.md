# What must a backward pass read to recover the true winners?

**On each of 104 first queries the decoder certified its own minimum work.** Given a full query and the readout of each candidate, it found the top 16 of 64 under the full gradient cosine. It used 36,929 candidate block visits against 47,616 direct. There was no saving on 27 requests. The count assumes continuation. Restarting every time would have cost 156,868 visits.

There is a sharp guarantee beyond these examples. With unrestricted hidden gradients and ordered access, at 16 of 64 the best worst-case factor for a deterministic decoder is **4/3** relative to the smallest sufficient transcript on that same panel. We give the exact price on each panel, a matching adversary, and a condition that can certify instance optimality from what the decoder actually read.

[Retrospective plan](../plans/progressive-set.md) · [Reader](scan.py) · [Counts](counts.txt) · [All receipts](prices.csv) · [One-step checks](controls.py) · [Earlier fixed cutoff](../progressive/theorem.md) · [Earlier one-purchase set certificates](../set-price/README.md)

## The observation model

Fix $1\le k<n$, deterministic gradient vectors and a nonzero full validation gradient. Reveal a positive-length projection of each candidate onto the readout. Then allow one more disjoint gradient block of one candidate at a time, in backward order, up to a common depth $L\ge1$. The query must have **positive remaining energy at every proper depth**. This can be checked from the full query itself. The readout and common full-query cost are separate. Each further candidate block costs one, including the last one. The same argument works for a common nonnegative schedule of block prices with positive total, under exact continuation.

A frozen untied network with disjoint parameter groups offers such a decomposition. Tied or omitted coordinates require justification. At each prefix allow arbitrary vectors in every unobserved block, separately for every candidate. There are no prior candidate measurements, weights, hidden sums, or activations available for inference beyond the shown coordinates. Correctness holds for any consistent gradients. The lower bound concerns an algorithm required to be correct for **every** such completion. It need not hold when extra model structure restricts the oracle. The target is the unordered set of winners. We do not ask for scores of all winners as an additional output.

As in [the cutoff proof](../progressive/theorem.md), with visible candidate squared length $d>0$, visible dot $a$ and hidden query squared length $v>0$, the unnormalized key $s$ has
$$
 U=\sqrt{v+\max(a,0)^2/d},\qquad
 L_{\rm key}=-\sqrt{v+\max(-a,0)^2/d}.
$$
The constant full query norm cancels. Equality at the upper end is possible exactly for $a>0$, using the hidden query multiplied by $d/a$. Otherwise unbounded positive multiples approach it. Negate for the lower end. Crucially **every unfinished interval straddles zero** and both signs can be realized. At full depth use the known key.

Order keys by larger score, then smaller ID. Use tags $(s,0,-i)$ on a realized or attained score, $(U,-1,-i)$ on an open upper end and $(L_{\rm key},1,-i)$ on an open lower end. At unequal scores these tags have no effect. At equal scores they encode both attainability and priority. With common integer units for Gram entries use the strictly increasing change $s\mapsto s|s|$ in the first field. Thus all comparisons use rationals. In what follows $U_i(h),L_i(h),s_i$ denote these ordered keys at depth $h$ or on the realized panel. For the bottom set reverse the **whole** order including the priority.

## A pointwise price and an online algorithm

Let $F$ contain the actual $k$ winners. Let $w$ be their least key, $o$ the best outsider key. Define
$$
 P_+ = kL+\sum_{j\notin F}\min\{h:U_j(h)<w\},\qquad
 P_- = (n-k)L+\sum_{i\in F}\min\{h:L_i(h)>o\}.
$$
For nonuniform block prices replace depths by cumulative costs and $L$ by the cost of a complete row.

**Theorem.** The minimum sufficient transcript price is $\min(P_+,P_-)$. Two fixed procedures, each ignorant of $F,w,o$, achieve the respective prices on every instance. The upper procedure is optimal whenever the best outsider score is nonnegative, the lower whenever the last winner score is nonpositive.

Every sufficient transcript must separate each winning lower end from each losing upper end. Otherwise the independent completions admit an inversion by a limiting or attained pair of scores. A winner and a loser cannot both be unfinished, since both can change sign. Thus **one side is known completely**. When all winners are finished, separation requires precisely the loser depths in $P_+$. Finishing all losers gives the other formula. Each choice suffices. With a nonnegative best outsider, any unfinished winner could fall below that actual outsider. This forces all winners. Argue symmetrically for a nonpositive last winner.

**Upper procedure.** Keep a priority queue by current upper key. If its first row is full, output its ID and remove it. Otherwise read just its next block and update its upper key. Stop after $k$ outputs. Any removed row dominates every remaining row. When an outsider is advanced, an unreported winner remains, so the outsider's upper key is at least $w$. An outsider cannot advance past its first sufficient depth because the upper endpoints are nested. Conversely when the last winner is output every outsider is already below $w$. Hence the cost is exactly $P_+$. This also returns the order within the selected set. Reverse the procedure for $P_-$.

**Self-check.** On finishing the upper search, take $\ell$ and $u$ as the largest lower and largest upper keys of the remaining rows. Then $\ell\le o\le u<w$. All winner prefixes have been observed. Substituting $\ell$ for $o$ in $P_-$ gives a lower bound, and substituting $u$ an upper bound. A cost $P_+$ at most the lower bound proves optimality with no more purchases. If $P_+$ exceeds the upper bound the opposite search was cheaper. A gap leaves this comparison undecided. All numbers needed for these checks were available on each of the 104 first queries.

## A sharp deterministic worst case

When $k\le n/2$, use the upper procedure. If it loses to $P_-$, that price is at least $(n-k)L$ and it spends at most $nL$. For larger $k$ use the reverse. The sharp factor is
$$
                     \frac{n}{\max(k,n-k)} .
$$

Here is a matching adversary even at one step. Query $(1,1)$, first coordinate visible. Give $k$ candidates head $+1$ and $n-k$ head $-1$. Consider the path of any correct deterministic algorithm on which each hidden coordinate equals its head. It must finish at least one group. Fix the ID whose purchase first completes either group on this path. Change **just that hidden coordinate** to minus its head. The first completed group and this purchase are unchanged. That ID now has score zero between the two extreme groups, with the same top set. Every unfinished opposite row can cross it by changing its own tail. All $n$ purchases are necessary along this path. In hindsight the unchanged opposite group alone certifies the set. For example a paid $-1$ row with tail $-1$ has unnormalized score $-\sqrt2$, below every possible positive-head key. The pointwise cost is the opposite group size. This gives the lower bound even though the entire adverse panel can be fixed before execution. For any prescribed depth, put zero query and candidate entries in the intervening blocks and the same hidden coordinate last. The opposite side is then needed to full depth.

At 16 of 64 the upper search on this construction can pay 64 against 48. It must process the positive heads first. Give its last such ID a zero score. A guarantee that only charged the first 16 purchases would miss the work of excluding every unfinished negative head. The argument gives a deterministic worst case. A randomized expected-cost comparison is a different question.

## Replay and costs

Use the [frozen bank definition](../cutoff/bank.py) and positive component checks in the [independent audit](../reviews/words-census/review.md). Each request is treated separately with its own query. The scorer uses exact dyadic sums of the stored component Grams. These are retrospective checks. The thresholds, projections and tasks have been studied previously. The primary, extra and paired rows partition the first 104 requests. The mean uses the same panels. The 15 subset queries per panel overlap and include both.

| Queries | Panels | Saved on | Common query blocks | Direct | Upper | Full candidates | Restart at each check |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary first | 64 | 60 | 384 | 24,576 | 15,672 | 1,340 | 43,452 |
| Extra first | 8 | 2 | 72 | 4,608 | 4,359 | 425 | 23,335 |
| Paired first | 32 | 15 | 288 | 18,432 | 16,898 | 1,447 | 90,081 |
| All first | 104 | 77 | 744 | 47,616 | 36,929 | 3,212 | 156,868 |
| Mean | 104 | 92 | 744 | 47,616 | 34,112 | 2,568 | 139,356 |
| All subsets | 1,560 | 1,282 | 11,160 | 714,240 | 532,750 | 42,994 | 2,213,339 |

Every selected set matched and every request certified its own optimality. Separately the full reference shows both neighbors positive throughout, with no cut tie. The reverse procedure always went to full. In `openbook0-letter` the upper procedure used 164 of 384 visits, completing 16 candidates. In `challenge7-text` it needed all 384. A correct implementation must still charge every candidate's forward and head, the entire query, per-block dot and squared norm computation, and validation of the numerical contract. The queue takes $O(n+(P_++k)\log n)$ comparisons at unit prices. The optional self-check can retain all prefix keys and scan them once. Continuing an interrupted sweep can require $n$ live activation tapes. Restarting for every block at final depth $h$ costs $h(h+1)/2$ visits and can require further forward passes. No time saving is implied. The [input guards](scan.py) check format and necessary inequalities. Consistency with one fixed scorer is a precondition. Unsupported inputs require an independent full scorer.

### A correction to the earlier single-purchase comparison

The [old pair implementation](../angle-bits/replay_words.py) can stop at an assertion when two paid keys occupy one integer tick interval. The [reproduced example](../reviews/words-census/review.md#boundary-of-the-pair-replay) includes both a tie and a strict order. [The replacement](keys.py) represents each paid dot $a$ and squared norm $d$ by $(a|a|/d,-i)$. Unbought rows retain the enclosing ticks. The last tentative insider by lower key and the greatest outsider by upper key either separate or include at least one nonpoint interval. Buy just the nonpoint members of that pair. Every such round reduces their number, and point keys obey the intended order. Correctness follows from separation of the boxes. Wider boxes may cost extra probes. The twice-optimal guarantee for exact attainable endpoints in [the earlier theorem](../set-price/README.md) requires those exact endpoints.

Both tie controls and both strict controls now pay all 64. In [the 1,904 earlier comparisons](pairs.txt), no ordered purchase path, charge or winning set changed across seven widths. These tests use a fixed projection and one purchase per full row. They do not supply extra information to the progressive theorem.

### Reproduction

From the repository root with Python 3.11, assertions and the archived summaries. The reader receives only cumulative dots and squared norms up to each purchased depth. The replay simulates those callbacks, then computes the true winners and both minimum prices from the full data.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/exact-set
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/controls.py" | cmp - "$d/controls.txt"
python3.11 -B "$d/pairs.py" | cmp - "$d/pairs.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
~~~

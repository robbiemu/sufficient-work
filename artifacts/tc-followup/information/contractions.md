# How often should the service check?

The [public reader](access.md) uses all pairwise dots of the rows it buys. That replay took 678,204 pair contractions. It is enough to maintain **two running vectors**. In the same arithmetic model, checking after every common row then takes 46,386 vector reductions. Checking in batches of eight takes 8,584 reductions and buys 2,185 more rows. Both totals are sums over 2,040 supplied requests, with setup shared within a panel and fresh row acquisitions per request.

## Two vectors

Take $c,d$ to be the two four-times-centered masks. Let $J$ contain the purchased rows, beginning with every switched ID. Accumulate
$$
 w=\sum_{i\in J}(c_i-d_i)g_i,\qquad v=\sum_{i\in J}(c_i+d_i)g_i .
$$
Only $v$ changes on common probes. Once, measure $D=\|w\|^2$. Apply the [stored switch thresholds](switch.md) to $D/16$ in the original units. On refusal, at any tested prefix buy the two reductions $R=\|v\|^2,T=v^\top w$. Subtract the respective projected values computed from the known query entries on those purchased IDs, giving $D_h,R_h,T_h$. The hidden moments on the purchased set are
$$
 (P,Q,U)=\tfrac14(R_h+D_h+2T_h,\ R_h+D_h-2T_h,\ R_h-D_h).
$$
Add the projected moments of the **entire proposed updates** to get the known total offsets of the [annulus test](common.md). Every other positive-length row contributes to a single unknown common sum. A residual of length zero is already known.

Keep $w,v$ and one incoming gradient at most, apart from query data, arithmetic and working space. Each acquired row contributes to one or both vectors by signed scaled addition. Storing a full representation of a gradient may itself be expensive. The two reductions per common checkpoint, the switch norm and the earlier 330 entries are real costs. Repeated evaluation of projections can use four query coordinates per aggregate. By contrast the [checker](contractions.py) works directly on exact rational Gram data, simulating each reduction by its corresponding weighted bilinear form. This tests the information used and all verdicts. It gives no clock for a running-sum implementation or guarantee about floating-point reductions on a model.

## Audit of every prefix

The [plan](../plans/contractions.md) uses the known archived data. At the 648 refusals of the preceding switch check, inspect all 35,073 possible prefixes in decreasing order of absolute weighted residual length. The 21,924 strictly ambiguous prefixes precede the earlier stops. Every remaining prefix has a determined answer, 7,041 failures and 6,108 successes. No further precision limit intervened. Thus in this bank one can safely evaluate a coarser schedule by the first tested prefix at or past the initial decisive index. In deployment test the actual state and acquire more if the proof abstains.

| Method | Gradient returns | Full-vector reductions |
|---|---:|---:|
| Direct, three moments per request | 130,560 | 6,120 |
| Direct after 798 constant verdicts | 79,488 | 3,726 |
| Switch threshold then full | 45,542 | 2,538 |
| Also test prefix zero then full | 45,374 | 3,828 |
| Common batches of 1 | 33,040 | 46,386 |
| 2 | 33,356 | 24,778 |
| 4 | 33,941 | 13,956 |
| 8 | 35,225 | 8,584 |
| 16 | 37,387 | 5,876 |
| 32 | 40,487 | 4,608 |
| 64 | 45,373 | 3,828 |

The direct convention forms the two updates and measures both squared lengths and a dot. With switch screening it keeps the difference norm and uses two more reductions for every full comparison. The screened variants pay for 11,116 switched gradients and 1,242 difference norms. Batches include the prefix-zero test and a short final batch. One common residual is zero in a remaining ambiguous request, explaining the one saved row in the last line. The alternatives do not all minimize their scalar work on easy cases. Acquiring, certifying and storing the initial metadata, executing any eventual training update and arithmetic on scalar summaries are extra. If results can be retained across requests, the [basis or precomputed answers](rank.md) can be preferable.

## A schedule with a sharp worst-case price

After an inconclusive prefix zero let there be $m>0$ active common rows. Suppose indices $1,\ldots,m$ have an unknown first decisive index $\tau$, with every later check decisive too. Fix the order. A prescribed deterministic sequence $0=b_0<b_1<\dots<b_J=m$ checks at $b_j$ and stops at its first success in determining an answer. Charge one per additional gradient and $p>0$ per full-vector reduction. Compare with a reader knowing $\tau$ in advance, paying for $\tau$ rows and one two-reduction check. On each interval the largest excess is at $\tau=b_{j-1}+1$. Therefore the optimal worst excess is the least $r\ge0$ such that
$$
             \sum_{j=1}^m\max(0,\lfloor 1+r-2(j-1)p\rfloor)\ \ge\ m .
$$
Each summand bounds its interval's length. Conversely take those lengths in order, stopping when the total reaches $m$ and shortening the last one. This is a finite monotone search for rational prices. It optimizes over schedules with only the inconclusive outcome so far as feedback, treating every index as possible. Extra state, a distribution on the inputs or a random schedule would be a different problem.

For example $m=52,p=1$ gives lengths $14,12,10,8,6,2$. Excess at most 13 suffices. At 12 the maximum total length is $13+11+9+7+5+3+1=49$. The large first interval leaves room for the checks already paid at later stages.

| Price $p$ | Returns with that schedule | Reductions | Returns plus priced reductions | Switch threshold then full |
|---:|---:|---:|---:|---:|
| 1/64 | 33,079 | 33,082 | 33,595.90625 | 45,581.65625 |
| 1/4 | 34,163 | 10,564 | 36,804 | 46,176.5 |
| 1 | 35,564 | 6,874 | 42,438 | 48,080 |
| 4 | 37,654 | 5,072 | 57,942 | 55,694 |

At the highest illustrated price the simpler switch policy wins on the archive. The minimax schedule assumes prefix zero was already checked and optimizes a different criterion. The prices serve as sensitivity parameters. None is an empirical exchange rate.

Run `python3.11 -B artifacts/tc-followup/information/contractions.py`. The [recorded output](contractions.txt) includes an exhaustive check over 4,092 small schedules across the four prices.

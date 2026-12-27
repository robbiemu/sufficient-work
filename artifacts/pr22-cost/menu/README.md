# Which weights should we install at each step between two objectives?

[Comparison tables](RESULTS.md) · [Fixed request](plan.md) · [Decision procedure](menu_rules.py) · [Proofs](lean/README.md) · [Calibration study](../README.md)

Suppose one projection serves two batches. A user deciding how much error to allow on the second wants to compare a range of weight choices. The natural endpoints are the best possible performance on the second batch and the budget at which the first batch gets its own best answer. Ask for weights at both endpoints and 63 equally spaced positions in between. **The service has to find the endpoints itself.** The caller gets 65 masks in one visit. The request supplies no earlier minimum, and the reply carries no prices.

**The interval method beat all four direct controls in every order on each of three refreshes.** On Qwen2.5-7B it also beat every other certified screen. Simpler screens ran slightly faster on the two smaller models. This is an exact mask service on previously inspected inputs. Asking for prices changes the problem.

## The budget moves with the table

Use the [same W4A8 rules](../plan.md#the-deployment-decision). For an unsigned mask $m$ minimize $(A(m),m)$ under a ceiling on $C(m)$, the first and second losses in integer ticks. Write $r$ for the mask minimizing $(C,A,m)$ and $q$ for the one minimizing $(A,m)$. For $D=64$, the ceiling at position $j$ is

$$\left\lfloor \frac{(D-j) C(r)+j C(q)}{D}\right\rfloor, \qquad j=0,\ldots,D.$$

If $C(q)=C(r)$ every position returns $q$. Otherwise several choices can first fit at the same grid position. The rule must take the last one in increasing cost order, which has the best first key. A finite grid need not visit every possible winner at an absolute allowance.

**An example that defeats two obvious checks.** Take two tiles. Starting from first loss 3 and second cost 0, the low bit saves 1 for a cost $u\in[1,2]$ and the high bit saves 2 for $v\in[3,6]$. The winners always enter in unsigned order at $0,u,v,u+v$. At position 16, mask 1 fits if $3u\le v$.

| $u$ | $v$ | Integer ceiling | Winning mask at one quarter |
| ---: | ---: | ---: | ---: |
| 1 | 3 | 1 | 1 |
| 2 | 6 | 2 | 1 |
| 2 | 3 | 1 | 0 |
| 1 | 6 | 1 | 1 |

All-low and all-high agree. A mixed corner gives the other answer. Conversely, if the underlying source only allows $v=3u$, the answer is certain although the independent intervals cannot establish it.

## What the interval screen certifies

1. Bound both losses for each option. Compute the [possible winners](../rectangle/README.md) and check for a common order throughout the box. If the order test fails, do an exact solve. Even a changing list can give identical replies on a coarse grid. A failed test does not assert ambiguity.
2. For a listed mask $m$, set $a=C(m)-C(r)$ and $b=C(q)-C(m)$. The budget test is $(D-j)a\le jb$. The first position that admits $m$ is $\lceil Da/(a+b)\rceil$, taking zero for a zero denominator. Shared options cancel in each difference. Taking the costs chosen by $m$ low and the others high minimizes $a$ and maximizes $b$ simultaneously. The opposite corner reverses both. These two choices give the earliest and latest first positions of $m$.
3. If the two indices agree for **every** listed mask, the whole menu is certain. A disagreement for even one mask changes the affordable prefix at some position in the stated box. Its length determines the winning mask because the complete winning list is common and its entries are distinct. In that case, obtain the true second costs. They suffice to put all the thresholds in their correct places. No first prices are needed to return the masks.

The [Lean guide](lean/README.md) links the two implications, equality cases and fallback to the all-mask specification. [The executable](menu_rules.py) stops the relative check at the first differing index. An unrecovered cap or terminal failure makes the comparison incomplete.

## Did this create real tradeoffs?

Yes. Of 376 projections, 241 had different masks at the endpoints. Of 24,440 requested positions, 15,183 had a ceiling strictly between the endpoint costs and **10,352 returned neither endpoint mask**. Across projections the menu reached 3,169 of the 5,505 winners obtainable with arbitrary absolute ceilings. A request for the entire list would require more information.

The interval method certified **374 complete menus** from the bounds. These bounds still use integer code products. Only two Qwen2.5-7B down projections, in layers 12 and 21, required exact second losses. All 977,600 certified replies across the ten methods and four orders matched the integer reference. The floating rule also happened to give the right masks at these positions. It was faster, but [deliberate boundary probes](../thresholds/README.md) show why it cannot promise exactness.

## How much time did it save?

The first three columns of seconds are four-order means from capture through disposal. Choose the fastest **fixed** method by its mean within each comparison group. The last column instead lets the fastest direct method change with the order, removes even its nonproduct work apart from shared costs, then subtracts the full interval time. A positive number favors the interval method.

| Checkpoint | Best direct | Intervals | Best other screen | Saving vs direct products alone |
| --- | ---: | ---: | ---: | ---: |
| Qwen2.5-0.5B | 31.2023 | 30.2423 | 30.2215 | 0.8927–0.9085 |
| Pythia-160M | 11.5164 | 11.4002 | 11.3942 | 0.1004–0.1072 |
| Qwen2.5-7B | 506.9261 | 482.6871 | 505.4781 | 23.1944–23.5118 |

The winning direct means used the shared repair route on both smaller models and the signed handoff on 7B. Relative to those means, intervals saved 3.08%, 1.01% and 4.78%. The fastest other screen was tile on the smaller models and the exact-first switch test on 7B. Even after giving every certified rival free polling and reply encoding, intervals led on 7B by 22.2235–23.4791 seconds. The margin on the smaller two models went the other way by 0.0156–0.0307 and 0.0052–0.0083 seconds. These are four order checks on the same work. We would need replication to estimate how reliably such small differences persist.

## What was compared

* Four exact controls compute both losses for every option. They use the shared repair route, compact arithmetic, separate task calls, or an exact signed packet handoff. They solve the frontier once and may reuse it for all 65 answers.
* Four screens bound the endpoints and test the two enclosing absolute allowances at each interior position. If a mask wins at both it wins throughout, since the best key can only improve as the affordable set grows. The screens use local, common-radius, width-selected and exact-first optimistic rules. An unresolved call triggers exact completion.
* Two screens compute relative switches. The main one bounds both tasks. A second starts with exact first losses. Every eligible method gets the [stronger digit test](../wide/README.md). The ordinary floating rule is a separate uncertified reference.

This is a retrospective test on the **same** 376 comparison projections. It follows the [absolute-budget test](../RESULTS.md) where few calls needed intermediate choices, and the observation that [retaining every waiting 7B service](../rectangle/README.md#does-this-fit-in-16-gib) could take more than the worker's 16 GiB limit. The menu visits each projection once per method and order, then releases it. The only reuse within a layer is the method's own input preparation. A caller may retain the delivered masks. With a different tolerance, a new menu, or exact pricing, another visit may be needed.

The [measurement](menu_trial.py) made four paired comparisons with different orders. The common cost includes the complete refresh capture once, reads, checks and setup. The comparison charges the candidate for construction, verification, fallback, solving, reply encoding and release. The ordinary discount gives competing methods free internal polling and reply encoding. The deeper sensitivity leaves the direct control only its product pieces and shared costs. These pieces include preparation and reduction. The [worker table](RESULTS.md#verification-and-accounting) keeps all stopped attempts and external reference checks separate.

After [checking the study](../REPRODUCE.md) run from the repository root

~~~sh
A=artifacts/pr22-cost/menu
python3.11 -SB "$A/test_menu.py"
python3.11 -SB "$A/replay_menu.py"
python3.11 -SB "$A/report_menu.py" | cmp "$A/RESULTS.md" -
python3.11 -SB "$A/lean/verify.py"
~~~

The replay reconstructs the output bytes and checks their recorded digests. It uses the measured cells and repeats the target comparison with exact cross-products on a separately checked frontier. Raw activations and checkpoints are needed for a new timing. [Review, credit and corrections](../REVIEW.md#combining-the-interval-proof-with-a-relative-menu)

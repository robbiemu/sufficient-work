# What 31 and 62 full probes buy

**Verdict — supports the three caps under the stated oracle.** The [selection report](../../../tc-overnight/reports/selection.md#a-barrier-specific-to-updates) correctly requires defined directions. Dropping that proviso can change the direction answer to 64 or make the requirements inconsistent. The [zero-contrast example](#where-the-direction-claim-breaks) below distinguishes the cases.

I checked revision `8e0069e1566e73d77940a5c363b619a09b0ceaa7` against the [recall game](../../../tc-overnight/t/theory/minimax.md), [corrected pilot](../../../tc-overnight/t/theory/pilot-rank-revised.md) and [direction claim](../../../tc-overnight/t/theory/direction-cap.md). The scope here is probability-one coverage on perfect sets and the corresponding fractional coverage bounds. The calculations use no panel outcomes or earlier review as evidence.

| What is assured about the head selection | Minimum cap out of 64 | Insiders + outsiders | Worst bad-panel pass probability at that split | Best guaranteed perfect-set coverage at cap 32 |
|---|---:|---:|---:|---:|
| At least 12 of the full top 16 | 31 | 9 + 22 | 1683/39104 | 1 |
| Same 16 winners | 62 | 16 + 46 | 1/24 | 3/40 |
| Centered full-gradient cosine at least 4/5 | 62 | 16 + 46 | 1/24 | 3/40 |

## The decision being priced

* A panel is fixed before the private random draw. A tentative head ranking is already available. Its first $k=16$ IDs form $S$, leaving $n=48$ outsiders. The full ranking gives $F$, also of size 16. Perfect means $S=F$ with arbitrary internal orders. Sort by decreasing score and then increasing ID in each ranking. Probe replies must agree with the fixed reference even when batched differently.
* The rule either assures **this** $S$ or abstains. It must assure with probability one on every perfect panel and with probability at most $1/20$ on each fixed panel failing the stated target. Other panels have no coverage requirement. An all-bad population can have 100% wrong assurances among passes. A retry or selection among several tests needs its own risk analysis.
* A cap limits distinct full candidate reads before assurance. Choices can be adaptive and randomized. Repeated reads can be simulated from the first reply. A request to go past the cap commits the rule to abstention. A fallback can finish the reference at 64 cumulative full reads with reuse. Query setup, the head pass, sorting, checking any extra promises and computing an actual update cost extra. These are logical counts. For instance, mixing the clean 61- and 62-probe tests with weights $2/5,3/5$ uses $61.6$ probes on average on perfect panels at exactly the risk limit.
* For ranks the oracle returns a candidate's full key. For directions it can give every projected head, the full query, all candidate norms and logits for free, then one entire gradient per probe. No unqueried table entries, absolute full ranks, aggregate gradients or other hidden side information are supplied. Uniform guarantees range over panels admitting the independent real-valued assignments below. A fixed public model with access to its internals can have additional information.
* For any $k$-set $A$ let $D_A=\sum_{i\in A}g_i-\tfrac{k}{N}\sum_i g_i$, where $N=k+n$. The test compares $D_S,D_F$, using **full** candidate gradients for both. This is the cosine of the two selected means after subtracting the pool mean. The mean defines the target but is unavailable to the rule. Assume the compared directions exist. For the upper bound it even suffices to know that $D_S\ne0$ whenever $S=F$, counting other undefined comparisons as bad.

## The calculation and a small example

Let $r$ be the first bad number of exchanges, 5 for 12 hits and 1 for exact identity. Sample $s$ insiders and $t$ outsiders independently and uniformly without replacement. A sample is clean when no probed outsider beats any probed insider. In a bad ranking mark $r$ displaced insiders and $r$ winning outsiders. Hitting both groups prevents a clean sample. Put

$$
u=\frac{\binom{k-s}r}{\binom{k}r},\qquad
v=\frac{\binom{n-t}r}{\binom nr},\qquad
q(s,t)=u+v-uv,\qquad q_b=\min_{s+t=b}q(s,t)
$$

over feasible integer splits, with impossible binomials zero. This clean probability bound is attained by the order $I^{k-r}O^rI^rO^{n-r}$ where $I,O$ denote the two strata. For $r=5$ the trailing count is 43. For the direction test use $r=1$ since a perfect panel succeeds. The construction below makes the one-exchange word a direction failure too.

For $k=n=2$ sample one from each side. In `IOIO` just one of the four possible cross pairs contradicts the perfect word `IIOO`. Thus $q(1,1)=3/4$ for $r=1$. With $r=2$ the bad word is `OOII` and every such draw detects it. ID priority matters even in this tiny case. If the insiders have IDs 2 and 3 and all full scores tie, IDs 0 and 1 beat them. A rule treating tied cross pairs as clean can accept a bad panel with certainty.

All perfect samples are clean. At a minimizing split assure on clean samples with probability $\min(1,\alpha/q_b)$, interpreted as 1 for $q_b=0$, where $\alpha=1/20$. This attains the claimed coverage. The [independent count](check.txt) scans zero- and one-inversion subsequences of the bad word, then checks the formula on all 833 splits per target. The preceding caps give $q_{30}=6697/131976>1/20$ for recall and $q_{61}=1/16>1/20$ for identity. The [frozen pilot](../../../tc-overnight/plans/training.md) used a different 10 + 22 design allowing one inversion, with risk $1189/25662$.

## Lower bound for any adaptive rule

Couple the perfect word $I^kO^n$ to the bad word above using the same independent uniform within-stratum permutations. For an ordered list $L$ of distinct queried IDs, the two restrictions agree exactly when $L$ misses at least one of the crossing groups. Conditional on the **relative order of this fixed list on the perfect word**, its positions within each stratum are independent uniform subsets. Each pair of position subsets permits $(k-s)!(n-t)!$ completions with that relative order. Thus the conditional probability of agreement is $q(s,t)\ge q_b$ if $|L|\le b$. The inequality follows by extending a split to the cap. The replay checks every list and feasible relative order for $(k,n)=(2,2),(2,3)$ with both possible $r$.

Here is a direct proof for numerical replies using only terminal events. Let $p_L$ be the unconditional probability over seeds that the rule probes exactly $L$ in that order and then assures. It is a function only of the listed replies and the common public information. It includes the choices leading to $L$. There is no assumption that adaptively stopped samples remain uniform.

1. Allow all assignments of distinct levels from a common infinite set, with each reply determined by ID and its own level. For integer $M>0$, color each $d$-element subset of a countable grid by the vector of $\lfloor M p_L\rfloor$ over every length-$d$ list and every assignment of the subset to that list. These are finitely many colors. Thin to an infinite homogeneous subset successively for $1\le d\le b$. The empty list needs no thinning.
2. For completeness the thinning follows by induction. For singletons use infinite pigeonhole. For size $d+1$, pick one point and thin the remainder by the size-$d$ assertion applied to colors with this point adjoined. Repeat on nested remainders. Infinitely many picked points have the same induced color. Each $(d+1)$-subset of these has that color by its first picked point.
3. Use the same $N$ surviving levels in descending order on both words. Now $m_L=\lfloor M p_L\rfloor/M$ depends only on $L$ and its relative order. Whenever the two restrictions agree, the bad panel contributes at least the perfect word's $m_L$ for this list. Conditional on the perfect restriction to $L$, the chance of that agreement is at least $q_b$. Sum over all $H=\sum_{d=0}^b N!/(N-d)!$ lists, including early stops. Rounding loses at most $H/M$ mass on a perfect panel. If every perfect panel has coverage at least $p$, the mean bad assurance probability is at least $q_b(p-H/M)$.

Every fixed bad panel must meet the risk limit. Sending $M$ to infinity gives $\alpha\ge q_b p$. For a comparison rule use $p_L$ directly. The hard grid may depend on the rule, never on the realized seed. This proves the converse without taking a limit of policies. Ties are allowed by the upper rule and unnecessary for this lower bound.

## A full-gradient reply can carry just one unknown number

The geometry behind the one-exchange obstruction is cancellation. Opposite unit residual directions within each stratum nearly cancel in the original sum. Removing one insider and inserting one outsider adds two large components in orthogonal coordinates. A small visible signal suffices for strict head ranking but offers little protection against that change.

Here is a quantitative version specialized to 16 and 48. Use $U=10^6$, $d=12500$, $i=0,\ldots,63$ and

$$
a_i=d\,\mathbf1_{i<16}+64-i+\mathbf1_{i=0},\qquad
T_i\in[-100,100],\qquad
z_i=T_i-a_i,\qquad
c_i=(-1)^i\sqrt{U^2-d^2-a_i^2-z_i^2}.
$$

Take the first three coordinates as the head. The full query is $m=(0,1,0,1,0,0)$. Use

$$
g_i=U^{-1}(0,a_i,d,z_i,c_i,0)\quad(i<16),\qquad
g_i=U^{-1}(0,a_i,d,z_i,0,c_i)\quad(i\ge16).
$$

Every candidate has unit norm. Its head cosine $a_i/\sqrt{a_i^2+d^2}$ strictly decreases with ID. Its full cosine is $T_i/(U\sqrt2)$, so all permutations are available with the same visible data. The $a_i$ sum to 202081, indivisible by four. Thus every 16-set has a nonzero centered second coordinate. The entire gradient response is determined by ID and the one real level $T_i$. This also embeds the recall adversary in the same oracle.

The [checker](check.py) encloses the radical by integer square roots at the extreme attainable values of $z_i^2$, then forms interval sums for $4D_S$ and $4D_S+4(g_j-g_i)$ in units of $1/U$. For each of the 768 exchanges it bounds the absolute dot by summing the largest absolute coordinate products and lower-bounds each squared norm by summing distances squared from zero to the coordinate intervals. The resulting upper bounds, rounded up, are **0.141461 centered** and **0.231260 raw**. They hold over the entire box of real levels, including every assignment in the lower-bound proof. These are bounds for this particular construction.

To realize the gradients split each vector as $(h_i,b_i)$ and use a binary classifier with logit $u^\top(2h_i+M_i\theta)$. At $u=e_1,\theta=0$ take the table value $M_i=2e_1 b_i^\top$, and likewise for the query. All logits are zero. With label zero the logistic loss derivative is $1/2$, giving exactly $(h_i,b_i)$ for the readout and body gradients and zero derivative for the table itself. The head is an orthogonal projection. The table values vary across panels and stay fixed during each test. Direct table access would invalidate this simulation. The [earlier one-row construction](../../../tc-overnight/t/theory/pilot_direction.md#a-limit-for-randomized-row-probes) changes norms and gives a weaker obstruction by itself.

## Where the direction claim breaks

The [training plan](../../../tc-overnight/plans/training.md#decisions-fixed-in-advance) counts undefined comparisons as failures. A strict head, true projection and identical known full norms do **not** by themselves guarantee that a perfect set has a defined centered update.

Use $k=n=2$ or $k=16,n=48$. Number pairs $j=1,\ldots,N/2$ consecutively in ID order. Set $t=j/100$ for the first $k/2$ pairs and $t=4+j/100$ for the others. Within each pair use the two signs of

$$
g_\pm=\tfrac18(1,1\pm t,1\mp t,\pm\sqrt{61-2t^2},0),\qquad m=(1,0,0,0,1).
$$

Project onto the first two coordinates. One can prepend a zero readout coordinate to every vector and the query for the classifier above. Norms are one for all candidates, and the distinct $|1\pm t|$ put the first $k$ IDs strictly ahead by head cosine. All full scores tie, so ID priority makes $S=F$. Each pair has the same mean. Hence $D_S=D_F=0$.

* If every perfect set must pass and undefined means failure, this panel simultaneously requires probabilities one and at most $1/20$. No cap suffices.
* If every **defined** perfect panel must pass while undefined panels remain bad, the sharp cap is **64** for the larger example. Flip only the fourth coordinate of any one row. This preserves all public information and scores. It changes the centered sum by a nonzero vector since the row's coefficient is $1-k/N$ or $-k/N$. Each of these 64 modified panels is defined and perfect. Outside a finite union of null seed sets all 64 alternatives are accepted. With fewer than 64 probes the original panel leaves at least one row unread. Its transcript agrees with the corresponding accepted alternative using the same seed. Thus the original panel is accepted almost surely, violating risk. Reading all rows suffices by testing set identity and nonvanishing.
* If the oracle excludes undefined perfect panels, the 62-probe upper rule applies. Nonzero projected $D_S$ is a sufficient visible check. Equal full candidate norms and nonconstant full scores are another sufficient promise in exact arithmetic. The mean score of the top set then strictly exceeds the pool mean, so $m^\top D_F>0$. Nonconstant scores alone need not suffice with unequal norms. With query $(1,0)$ take pairs $(1,1\pm t)$ for $t=1/2,4$ and use both coordinates as head. Both orders are strict, yet the pair means agree.

## Scope and follow-up

The numerical domain matters. Suppose all 64 distinct levels in a known alphabet occur once. Every score reveals its absolute rank. Probing all 16 insiders determines set equality. For 12 hits, sample seven insiders and assure if all are winners. The risk is at most $\binom{11}{7}/\binom{16}{7}=3/104$. This illustrates why the free-real lower bound cannot automatically be assigned to a particular finite scorer. A natural next question is which certified constraints on a scorer's unseen values reduce its probe cap.

The question in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) is taken here as framed by the [repository report](../../../tc-overnight/reports/selection.md). These results bound a prospective diagnostic at one checkpoint after head scoring. The [pre-ranking game](../../../tc-overnight/t/theory/prehead.md) has different observations. No inference follows about the incidence of good panels, realism of the hard family, actual training steps or elapsed savings. The empirical readout contribution for tied weights in the report need not be a projection. The projection claim concerns the constructed classifier.

The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic certification of individual score-cutoff decisions, resolution of ambiguous examples and an evaluation count. All three tests allow false assurances and concern a fixed top set or an aggregate direction. Even the exact-set target permits positive error. This evidence does **not** settle T. The [separate cutoff argument](../../../tc-overnight/t/theory/cut-order.md) addresses another decision.

## Verification

From the repository root, using a shell supporting `pipefail`, run

```sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/probes
theory=artifacts/tc-overnight/t/theory
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
for replay in pilot_rank minimax check_direction_cap
do
    python3.11 -B "$theory/$replay.py" | cmp - "$theory/$replay.txt"
done
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
```

All four stdout comparisons matched under Python 3.11.15 with assertions enabled. The [independent replay](check.py) uses only the standard library, deterministic enumeration and exact integer or rational bounds. Its [output](check.txt) records the finite checks. The infinite-grid argument and classifier derivative were checked analytically. No new model runs, traces, external source verification or timing comparisons entered the audit.

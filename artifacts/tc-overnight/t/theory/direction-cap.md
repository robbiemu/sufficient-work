# A sharp probe limit for update direction, even with equal norms

A high recall guarantee can cost far fewer probes than an alignment guarantee. With the same 64 candidates and a per-panel false assurance limit of 5%, there is a sharp difference even if we ask only to cover **perfect top sets**.

| Assurance | Minimum cap for 100% coverage on perfect sets | Best guaranteed coverage there at cap 32 |
|---|---:|---:|
| At least 12 of the full top 16 | 31 | 100% |
| Exactly the full top 16 | 62 | 7.5% |
| Centered full update cosine at least 0.8 | 62 | 7.5% |
| Raw full update cosine at least 0.8 | 62 | 7.5% |

The first two rows are [rank results](minimax.md). The last two hold even when a probe reveals the **entire gradient**, the head is a genuine projection, *every* candidate gradient has the same known norm, all logits are zero and the head order is strict. The counterexample is a single binary classifier family. There is no need for a hidden row of unbounded norm as in [the single-change argument](pilot_direction.md). Extra structural information, such as [certified control of within-label variation](signal.md), changes the problem.

## What is promised

There are $k\ge1$ insiders and $n\ge1$ outsiders, $N=k+n$. Let $S$ be the first $k$ by head cosine to a query and $F$ the first $k$ by full cosine, with the same fixed priority for ties. For a $k$-set $A$ put
$$
 R_A=\sum_{i\in A}g_i,\qquad D_A=R_A-\tfrac{k}{N}\sum_i g_i .
$$
The directions are those of the two means or their centered versions. Fix $0<\rho<1$ or $\rho=1$. Take as target $\cos(D_S,D_F)\ge\rho$, or separately $\cos(R_S,R_F)\ge\rho$. Assume the directions under comparison exist. For example it suffices that the projections onto observed coordinates are nonzero for the two sums. If undefined directions must be treated as failures without such a promise, the upper bounds on assurance coverage below still apply. The matching lower bounds then need a separate nonvanishing check.

All heads, their order, the query and candidate norms may be given for free. A probe returns the full gradient of one ID, exactly as in the reference. Adaptive choices and internal randomness are allowed. No other observation of the hidden inputs or parameters is permitted. The panel is fixed before the draw. Require assurance probability at most $\alpha$ for each panel failing the chosen target. Maximize the minimum coverage over all panels with $S=F$, interpreting minimum as infimum. This is a guarantee before issuing a selection, after the head stage. It is neither conditional reliability given a pass nor a probability model for the panels.

**Theorem.** For $0\le b\le N$ full candidate probes before assurance, write
$$
 q_b=1-\max_{\substack{s+t=b\\0\le s\le k,\ 0\le t\le n}}\frac{st}{kn}
$$
with integer splits. For either direction target, the exact optimal guaranteed coverage is
$$
 \boxed{\ \min(1,\alpha/q_b)\quad(q_b>0),\qquad 1\quad(q_b=0).\ }
$$
The same value holds for requiring both directions, or also requiring any recall threshold up to one. The result assumes arbitrary real-valued gradients. The converse for observing numerical values uses an infinite score domain. It gives no identical minimax assertion for a specific finite-precision implementation.

**Attainment.** Draw independent uniform subsets with a maximizing split. A clean sample has no sampled outsider ahead of any sampled insider in the full order. Assure on a clean sample with probability equal to the displayed value. Perfect sets always look clean. Any failure requires at least one exchange. Sampling a fixed winning outsider and a fixed missed insider together, with probability $st/(kn)$, refutes cleanliness. On abstention the caller can complete the full ranking and use it. With probe reuse this means $N$ full candidates in total, versus $b$ on approval. Query, head pass, randomness, comparisons, checks and any determination of nonvanishing are extra work. There is no runtime comparison here.

## A family where any one exchange fails both direction targets

Use three visible coordinates and five hidden ones. The query is
$$
 m=(0,1,0\,;\,1,0,0,0,0).
$$
Use two orthogonal planes in the last four coordinates. Give the $k$ insiders unit vectors $u_i$ in the first plane, equally spaced on a circle. Give the $n$ outsiders unit vectors $v_j$ in the second plane in the same way. A group of at least two has zero vector sum. A singleton gets one unit vector. Denote the appropriate vector by $w_i$.

Set $\delta=\rho/(4k)$. For now set $a_i=\delta$ on insiders and 0 on outsiders. Give each ID a variable $\tau_i$ close to zero. Use
$$
 g_i=(0,a_i,\delta\,;\,\tau_i-a_i,\,
      \sqrt{1-\delta^2-a_i^2-(\tau_i-a_i)^2}\,w_i).
$$
The full norm is one. The head and full scores are $a_i/\sqrt{a_i^2+\delta^2}$ and $\tau_i/\sqrt2$ respectively. Varying the small scores can produce every permutation of the $N$ IDs.

First evaluate the updates at $\tau_i=0$, for the fixed insider set and **any** single exchange of $i$ for outsider $j$. Write $A=\sqrt{1-3\delta^2}$, $B=\sqrt{1-\delta^2}$, $e$ for the third visible unit vector, and $w$ for the second visible unit vector minus the first hidden one. The two types of gradients are
$$
 \delta(e+w)+A u_i,\qquad \delta e+B v_j .
$$

* For $k\ge2$ the raw insider sum is $k\delta(e+w)$. The exchanged sum has a component $-A u_i+B v_j$ orthogonal to $e,w$ and a remaining component of norm at most $\sqrt3\,k\delta$. Thus the absolute raw cosine is at most $\sqrt3\,k\delta/\sqrt{2-4\delta^2}<\rho$. For $k=1$ the raw cosine is $\delta^2<\rho$.
* For $k,n\ge2$ let $d=kn/N$. The centered insider sum is $d\delta w$. The exchanged sum is $(d-1)\delta w-A u_i+B v_j$. Since $1\le d\le k$, the absolute cosine is at most $\sqrt2\,k\delta/\sqrt{2-4\delta^2}<\rho$.
* For $k=1<n$, the centered insider sum is $(n/N)(\delta w+A u_i)$. The exchanged sum is $-(\delta w+A u_i)/N+B v_j$. For $n=1<k$ the corresponding sums are $(k/N)(\delta w-B v_j)$ and $-(\delta w-B v_j)/N-A u_i$. In either case the dot is strictly negative. If both groups are singletons the centered sums are opposites.

All examined sums are nonzero. By continuity and finiteness of the exchanges, the strict inequalities persist throughout some open box in the $a_i,\tau_i$. Choose $a_i$ once and for all in that box, strictly ordered by the desired head order. They may also avoid the finitely many hyperplanes $\sum_{i\in A}a_i=(k/N)\sum_i a_i$ for $|A|=k$. Now **every** centered sum has a nonzero visible projection. All raw sums have third coordinate $k\delta$. Keep a common open interval of allowed $\tau_i$ around zero. Every single-exchange pair fails both assurances, uniformly over these score choices. With no exchange both direction cosines are one.

### Realization by a model

For input $i$ let $h_i$ be the three visible coordinates and $b_i$ the five hidden coordinates above. Take binary logit $u^\top(h_i+M_i\theta)$ at the checkpoint $u=(1,0,0)$, $\theta=0$, with $M_i=u b_i^\top$ as the **value** of a separate input table entry. Give the query its corresponding vectors from $m$. Use label zero throughout. At this checkpoint all logits are zero. Twice the logistic-loss gradient is $(h_i,M_i^\top u)=(h_i,b_i)$. If the table itself is trainable its additional gradients are zero. The head derivative is exactly the readout component. The factor two cancels in every cosine. For literal unit candidate gradients double the base features and the input table entries throughout, including the query. This preserves the zero logits and every score. Reading a table entry directly reveals information equivalent to a probe here. The construction is about information from a head and occasional full gradients. It does not lower-bound a white-box algorithm with arbitrary model access.

### Why numerical probes do not beat the bound

For the fixed visible features, simulating a full-gradient reply only requires the ID and its individual real key $\tau_i$. This simulation makes the rule into a numerical-key tester on any infinite subset of the allowed interval. The [perfect-panel proof](minimax.md) with $r=1$ needs only two classes of full orders. It couples $I^k O^n$ to $I^{k-1} O I O^{n-1}$, with the same independent within-group permutations. These have exactly zero and one exchange. They are respectively perfect panels and failures of both direction criteria in our family.

For relative comparisons, conditional on any terminal history on the first word with counts $s,t$, the chance to have observed both crossing ranks is $st/(kn)$. The observed ranks inside each stratum are uniform subsets conditional on their relative order. Otherwise the two transcripts are identical. For numerical keys use the [Ramsey reduction](minimax.md) on the allowed interval. At every ordered ID history and relative order, the probabilities of following that history and taking each possible next action can be approximated uniformly on a common homogeneous subset of levels. This is a finite collection of finite colorings at each precision. Passing to a limit gives the comparison bound because there are finitely many histories and the risk and perfect-coverage constraints hold for *all* placements of the two words. Thus a rule with perfect-panel coverage at least $p$ would have bad-panel assurance probability at least $q_b p$ in the worst case.

At $b=32$ the best split is $16,16$, giving $q_b=2/3$. With risk $1/20$, coverage on perfect panels is at most $3/40$ in the worst case. At $b=61$, $q_b=1/16$ and unit coverage is still impossible. At 62 the split $16,46$ gives $q_b=1/24$. The 31-probe threshold for approximate recall does not transfer. This is a statement about a uniform guarantee over adversarial data. A [bank decision](../../plans/training.md) for predicting performance on an unseen collection pays for a different experiment and has a different failure event.

## Exact example and limits

[The checker](check_direction_cap.py) verifies the cap tradeoff, all singleton cases on a small grid of sizes and, for 16 insiders and 48 outsiders, all 768 single exchanges on a **strictly** ranked construction. It uses opposite unit vectors within each even-sized group and rational enclosures of the square roots. It tests each possible pair at the two crossing ranks, using one full order per pair. The visible perturbations are powers of two in integer units. The pool sum on that coordinate is odd, so no 16-set can take exactly one quarter of it. The upper cosines in these examples are 0.228559 raw and 0.136240 centered. The analytical proof handles all internal orders. Run `python3.11 -B check_direction_cap.py` and compare with [the output](check_direction_cap.txt).

The limiting construction has small centered signal relative to the possible exchange. When every possible exchange has norm at most $E$ and the head-selected centered sum has a certified norm much larger than $E$, a single swap cannot have this effect. Such a structural promise is absent here. Even a high empirical frequency of alignment alone supplies no deterministic lower bound on this norm.

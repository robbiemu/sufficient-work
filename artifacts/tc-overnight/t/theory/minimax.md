# How often can a panel earn a top-set assurance?

This is an oracle result for the [individual recall diagnostic](pilot-rank-revised.md) under `artifacts/tc-overnight/t/theory`. It uses no training outcomes. The frozen test in `plans/training.md` stays unchanged.

With 16 insiders and 48 outsiders, a target of 12/16 recall and risk 1/20, **31 full probes are necessary and sufficient to assure every perfect top set with probability one**. A randomized rule capped at 30 can guarantee $32994/33485$ coverage on those sets. If every panel with up to four misses must pass with probability one, the cap must be **64**. At cap 32 the optimal guarantee on this wider class lies between 0.07857 and 0.11210. The distinction comes from the panels on which coverage is promised.

## Game

Fix an arbitrary head order, its first $k$ IDs (insiders I), and the other $n=N-k$ IDs (outsiders O). All head information is free. The full keys give a fixed total order with a consistent ID tie rule. Scoring a single candidate reveals its key. Each future probe may depend on all prior replies and independent private randomness. There is no other information restricting the unknown keys. A panel is fixed before the random bits. A partial evaluation must give the same key as the reference.

Write $h$ for the number of O in the first $k$ full ranks. Recall is $1-h/k$. For a target $\rho$, failure begins at $r=\lfloor k(1-\rho)\rfloor+1$. Use exact arithmetic. Assume $0\le g<r\le\min(k,n)$ and $0\le\alpha\le1$. A rule may assure the head set after at most $b$ distinct full probes, or abstain. Queries after the cap on a path committed to fallback are immaterial. With reuse, completing the full ranking on fallback costs $N$ candidate scores in total. Repeated probes supply no new information.

For each fixed panel $W$, let $P_W$ be the probability of assurance. The rule must satisfy $P_W\le\alpha$ for **every** $h\ge r$. Maximize $\inf_{h\le g}P_W$. Panels in the gap are unconstrained. The risk applies per fixed panel. Wrong among assurances can reach 100% on a bad panel. Combining gates or retrying after a failure needs a separate analysis.

The results apply to relative comparisons and, under the assumptions below, to arbitrary numerical score queries. They are worst-case statements conditional on the head. They give no lower bound on a real model's incidence of favorable panels, and candidate counts exclude head work, query setup, sorting and other costs.

## Perfect sets ($g=0$)

For $s$ insiders and $t$ outsiders define

\[
q(s,t)=1-
\left(1-\frac{\binom{k-s}r}{\binom{k}r}\right)
\left(1-\frac{\binom{n-t}r}{\binom{n}r}\right),\qquad
q_b=\min_{s+t=b}q(s,t),
\]

using feasible splits, $0\le b\le N$, and zero binomials when the upper argument is too small. The exact optimal coverage is

\[
\boxed{\quad 1\ \text{if }q_b=0,\qquad
\min(1,\alpha/q_b)\ \text{otherwise}.\quad}
\]

**Achievability.** Choose a minimizing split. Draw independent uniform subsets without replacement in the two strata. A clean sample has every probed I ahead of every probed O. On a clean sample assure with probability equal to the boxed value. Otherwise abstain. On any bad panel, mark $r$ winning O and $r$ missed I. Every marked O beats every marked I. Both groups being hit precludes a clean sample. The probability of missing at least one of them is $q(s,t)$. On a perfect panel all samples are clean.

**Upper bound for adaptive comparisons.** Randomly and independently permute IDs within the two strata. The perfect full word is $I^kO^n$. Couple it to the bad word $I^{k-r}O^rI^rO^{n-r}$ by preserving the two internal orders. The only changed comparisons involve a bottom-$r$ I and a top-$r$ O.

Fix the random seed of the rule on the perfect word and a resulting terminal comparison history. This specifies the queried IDs and their internal relative ranks. The event of that history imposes no condition on the two sets of *within-stratum positions* occupied by those IDs. For every choice of rank subsets there are exactly $(k-s)!(n-t)!$ completions consistent with the history. Thus conditional on the history the two rank subsets are independent and uniform. With probability $q(s,t)$ the entire history remains identical on the coupled bad word, including all adaptive choices and the decision.

Let $m_{st}$ be the probability of an assurance at counts $(s,t)$ under this perfect-word average including the private seed. Since every permutation of the bad word must meet the risk limit,

\[
\sum_{s,t}q(s,t)m_{st}\le\alpha,\qquad \sum_{s,t}m_{st}\le1.
\]

The worst perfect coverage is at most the second sum. Each admissible split costs at most $b$ and $q$ decreases weakly in either count, so every coefficient is at least $q_b$. This proves the bound, even if the rule allocates counts after seeing the replies.

For exact set recovery $r=1$, $q(s,t)=1-st/(kn)$. With zero risk, positive perfect-set coverage first becomes possible at $b=N-2r+2$, and then unit coverage is attainable. If $r>\min(k,n)$ the target is automatic without probes.

### Practical thresholds

For $k=16,n=48,\alpha=1/20$, requiring unit coverage on perfect panels gives the following values. Coverage in the last column allows random abstention.

| First bad $r$ | Minimum cap | Split there | Best guaranteed coverage at 32 |
|---:|---:|---:|---:|
| 1 | 62 | 16,46 | 3/40 |
| 2 | 52 | 14,38 | 188/1385 |
| 3 | 43 | 12,31 | 15134/54685 |
| 4 | 36 | 10,26 | 3666/6085 |
| 5 | 31 | 9,22 | 1 |
| 6 | 26 | 7,19 | 1 |

At $r=5$, the optima at caps 30, 31 and 32 are respectively $(8,22)$ with $q=6697/131976$, $(9,22)$ with $q=1683/39104$ and $(9,23)$ with $q=2791/78208$. The frozen split $(10,22)$ has clean risk $48947/1231776$. Its predeclared rule also accepts one inversion, giving the previously derived worst risk $1189/25662$. It already attains unit perfect-set coverage. The 31-probe statement concerns the clean rule and that particular coverage goal.

### Variable budgets

The two linear inequalities on $m_{st}\ge0$ describe the entire attainable region of **average perfect-word assurance masses** in the comparison game. Any such vector is realized uniformly on perfect sets by drawing the split with these subprobabilities, abstaining immediately on the leftover mass, and assuring exactly on a clean sample. In particular optimize any minimum expected reward over perfect panels that pays a fixed amount per assured split and zero on fallback by maximizing the corresponding linear form. A bound $B$ on expected pre-fallback probes for every panel can be imposed by $\sum(s+t)m_{st}\le B$. This is necessary by considering just the assuring paths on perfect panels and sufficient by the split construction. These bounds on uniform guarantees extend to the numerical game by the reduction below.

With full fallback and reuse, the expected saving on perfect panels has coefficients $N-s-t$. For the 12/16 example its exact maximum over all caps through 64 is $1379022/40675$ scores, about 33.90343. Choose $(8,22)$ with probability $36747/40675$ and $(9,22)$ otherwise. This assures every perfect set. A dual certificate is the line through $(q_{30},34)$ and $(q_{31},33)$. Its intercept is nonnegative, its slope is positive, and the replay checks it lies above $(q_b,64-b)$ for every cap. Evaluating the line at $\alpha$ gives the stated value.

## Numerical values cannot improve these uniform guarantees on a free infinite score domain

Assume every assignment of $N$ distinct values from a common infinite ordered set to the IDs is admissible with the same head information. An infinite subset of a bounded interval suffices. Restricting the adversary to distinct keys suffices for upper bounds. All comparison constructions still work on tied scores with the fixed tie rule.

Here is a reduction that applies to any $g$. For a numerical rule, any ordered list of distinct queried IDs, and any list of replies on them, record the probabilities over all seeds of following exactly that query list up to this time **and** taking each possible next action (another ID, assure, abstain). These are unconditional path masses, so histories of zero probability pose no problem. They depend only on the listed replies. Include the empty history. For each length $d$ and positive integer $M$, color every $d$-element subset of a countable score grid by the finite vector of all such masses rounded down in units $1/M$, for every ordered ID list and permutation assigning the values to the list.

For each fixed $M$, the infinite Ramsey theorem supplies an infinite grid homogeneous for every length up to the cap. For completeness, the single-length fact follows by induction. Length one uses infinite pigeonhole. For length $d+1$, select a point, thin the remaining infinite set so every $d$-subset with this selected point adjoined has the same color by induction, and repeat inside the nested sets. Infinitely many selected points have the same assigned color. Each $(d+1)$-subset of these has that color by considering its earliest selected point. Apply this fact successively to the finitely many lengths.

On the resulting grid each path mass varies by at most $1/M$ for a fixed ID history and relative order. Take representatives for each such history and a common convergent subsequence as $M\to\infty$ in this finite collection of bounded coordinates. The limits obey exact flow conservation. Indeed, the sum of child actions equals the parent action choosing that ID when evaluated on consistent replies, with vanishing disagreement from representatives. The root mass is one. The limiting actions divided by incoming mass give a comparison rule, with arbitrary behavior at unreachable histories. For each full order, realize that order on each grid. Its finitely many terminal masses converge to those of the comparison rule. All closed linear risk, coverage and count guarantees valid on every numerical panel therefore carry over. A fixed nonadaptive probe design also stays nonadaptive, by retaining its ex ante probe-list probabilities and padding to the cap when necessary.

The adversary never depends on the seed. The grids may depend on the rule. No regularity of its score dependence is required beyond well-defined action probabilities. This argument does require free values. For two candidates, one insider, and a known distinct-score alphabet $\{0,1\}$, one probe identifies the winner exactly. In the unrestricted game one probe permits only $\alpha$ guaranteed coverage for an exact-set assurance. A fixed finite floating-point alphabet, known margins or thresholds, a specified relation between the head and full gradients, aggregate probes or scores revealing absolute ranks need separate analysis.

## Good panels with misses

### Exact finite characterization

Write $W$ for a full binary word, best first, and $w$ for a sampled binary word with $s$ I and $t$ O. Define

\[
p_W(w)=\frac{\#\{\text{subsequences of }W\text{ spelling }w\}}
{\binom{k}s\binom nt}.
\]

Symmetrize a comparison rule by independent uniform permutations of ID assignments within I and O, leaving the known head as its input. This averages its performance over full orders with word $W$, preserving the worst-case guarantees. It can be run by drawing each requested stratum from an independent uniform queue and simulating any dependence on virtual IDs. The two queues preserve arrival labels and therefore all internal comparison results.

For all feasible words of length at most $b$, introduce nonnegative masses $a_w,f_w,u_{w,I},u_{w,O}$ for assure, fallback and each next stratum. Set impossible actions to zero, including both continuations at the cap. Their sum is one at the empty word. At every nonempty word impose

\[
a_w+f_w+u_{w,I}+u_{w,O}
=\sum_{c:\,m_c(w)>0}\frac1{m_c(w)}
\sum_{j:w_j=c}u_{w\setminus j,c},
\]

where $m_c$ is the count of $c$ and deletion positions count with multiplicity. Maximize $z\in[0,1]$ subject to

\[
\sum_w p_W(w)a_w\ge z\quad(h(W)\le g),\qquad
\sum_w p_W(w)a_w\le\alpha\quad(h(W)\ge r).
\]

This linear program gives the **exact unrestricted adaptive value**. To see why, pre-draw both queues. Condition on the word of their first $s,t$ entries whether or not the rule reaches these counts. The orders of arrival labels inside each letter are independent uniform permutations conditional on this word. Thus the probabilities of reaching these counts and choosing each action, averaged over these labels and seeds, are independent of the latent full word. They define the four masses. If the last draw was from stratum $c$, its position before considering the policy is uniform over the $m_c$ occurrences, and removing it leaves uniform arrival labels. The event of choosing that last ID's stratum depends only on earlier observations. This gives the displayed recurrence. Conversely divide each action by its incoming sum at reachable words. Induction with the same deletion argument realizes these masses. Multiplying by $p_W(w)$ gives actual path probabilities. This avoids conditioning as though adaptive samples at a stopping time were fresh uniform subsets.

There are exponentially many words. The characterization does not assert a practical solve at 64 candidates.

### The exact nonadaptive monotone frontier

Let $X_h,Y_h$ be independent hypergeometric counts of marked items when sampling $s,t$ from $k,n$, each population with $h$ marks. For $0\le i<s$, $0\le j<t$, compare the $(i+1)$st worst sampled I with the $(j+1)$st best sampled O. Assure if the I wins. Its worst risk and guaranteed good coverage are

\[
Q=\Pr(X_r\le i\ \text{or}\ Y_r\le j),\qquad
C=\Pr(X_g\le i\ \text{and}\ Y_g\le j).
\]

Together with $(0,0),(1,1)$, take the convex hull over splits and pivots. The maximum second coordinate with first coordinate at most $\alpha$ is exact for nonadaptive comparison designs whose acceptance probability at fixed split is nondecreasing when an insider is moved forward. One may pad shorter designs to the cap and ignore extra probes, averaging over the choice of ignored positions. Deletion of fixed within-stratum ranks preserves this monotonicity.

**Proof.** Represent inversions by a diagram, with a cell $(x,y)$ when the $y$th best O beats the $x$th worst I. It is closed toward smaller coordinates. At $h$ misses it contains the $h$-square and is contained in the union of the first $h$ rows and first $h$ columns. The smallest bad diagram is the $r$-square, realized by the coupled bad word above. The largest good diagram is realized by $O^g I^{k-g} O^{n-g} I^g$. Using the same rank samples preserves inclusion. The extremal sampled diagrams are a rectangle of dimensions $X_r,Y_r$ and the union of the strips of widths $X_g,Y_g$ respectively. Absence of cell $(i+1,j+1)$ gives the displayed probabilities.

After symmetrizing, split any monotone randomized rule into deterministic lower sets of diagrams by uniform thresholding. For a nonempty proper lower set let $i$ be the largest width of an accepted $i$-by-$t$ rectangle and $j$ the largest height of an accepted $s$-by-$j$ rectangle. Width or height zero denotes the empty diagram. An accepted union of strips must have widths at most $i,j$ respectively. A rectangle with either dimension at most its threshold must pass. The single pivot thus has at least the good coverage and at most the bad risk. Both extreme full orders work for every split, so mixing is exact. Zero-size strata yield only constant tests.

### Bounds at 32 probes

For the 16/64 case with $r=5,\alpha=1/20$, the left endpoint is the exact monotone optimum. Each listed pivot is independently used with probability $\alpha/Q$, otherwise abstain. The replay checks the maximal slope $C/Q$ over all pivots and verifies the optimizing pivot has $Q\ge\alpha$. The upper column bounds every adaptive rule. Decimals are rounded outwards.

| $g$ | Lower | $(s,t,i,j)$ | Upper | Weights $(u,v,\beta)$ |
|---:|---:|---:|---:|---:|
| 1 | 0.48622 | 12,20,1,0 | 0.72056 | 13,987,11484 |
| 2 | 0.23168 | 14,18,2,0 | 0.42389 | 19,981,7127 |
| 3 | 0.13095 | 15,17,3,0 | 0.23006 | 16,984,3602 |
| 4 | 0.07857 | 16,16,4,0 | 0.11210 | 0,1000,1879 |

Here is a short dual check requiring no large linear program. Restrict the adversary to rectangular words $I^{k-a}O^dI^aO^{n-d}$ with $(a,d)=(g,r),(r,g),(r,r)$. They have $\min(a,d)$ misses. For their assurance probabilities in this order, bound the weighted payoff $u P_1+v P_2-\beta P_3$ from above by $V$. Then the desired value is at most $(V+\beta\alpha)/(u+v)$.

Pad all decisions to the cap. At counts $(s,t)$ a sampled rectangle with both marked counts positive identifies its dimensions $(x,y)$. Collapse all clean samples to state $(0,0)$. At the cap the value of each state is the positive part of the weighted sum of the three **unconditional fixed-count** state probabilities. Under $(a,d)$ these are products of hypergeometric masses, with clean probability one minus the probability of two positive counts. At an earlier state take the maximum over feasible next strata of the sum of successor values times their deletion probabilities back to the current state. This is backward substitution in the flow equations, collecting coefficients of each continuation action. For an I probe the same-dimensions successor contributes factor $(s+1-x)/(s+1)$, and the $(x+1,y)$ successor contributes $(x+1)/(s+1)$ for a nonclean predecessor. For a clean predecessor take the clean successor with factor one and every $(1,y')$, $y'>0$, with factor $1/(s+1)$. Exchange sides for O. Use the root value as $V$. The listed weights are explicit certificates, with no optimality claim for the weights.

### Full coverage and sharp boundaries

Write $h'(w)$ for the largest square in the sampled diagram, equivalently the number of O among its first $s$ ranks. A sample can come from a good panel exactly when $h'\le g$. For the extension put all unqueried I first and all unqueried O last. Consequently **unit coverage forbids abstention at every reachable such history** up to null sets. A rule can continue probing there. There are only finitely many labeled comparison histories and the same policy can be used after the numerical reduction. Conversely, declining only after observing a larger square suffices.

* For nonadaptive tests, unit coverage requires and suffices that some split have $\Pr(X_r\le g\ \text{or}\ Y_r\le g)\le\alpha$. Use the minimal bad rectangle for necessity and the witnessed square for sufficiency.
* For adaptive tests, on the minimal bad rectangle let $T_I,T_O$ be the positions of the $(g+1)$st marks in the two pre-drawn queues. Unit coverage requires $\Pr(T_I+T_O>b)\le\alpha$. Even knowing the mark positions cannot reveal a $(g+1)$-square sooner. In a population of size $m$, the mass at $j$ is $\binom{j-1}g\binom{m-j}{r-g-1}/\binom mr$. For $g=1,2,3,4$ the resulting necessary caps are $37,48,57,63$ and the sufficient nonadaptive caps are $43,53,59,64$ respectively. The last necessary cap sharpens to 64 below.
* At zero risk the exact cap for unit coverage is $N-2(r-g-1)$. Leaving at most $r-g-1$ unprobed per stratum suffices. For necessity use the maximal good word and queues starting with all $g$ marked extremes on each side, an event of positive probability. If $u\ge r-g$ insiders remain unknown, completing all unknown I last and all unknown O first makes at least $u+\min(g,s)\ge r$ I lose to every O. An oversized unqueried O group works symmetrically. Either completion is bad and agrees with the history.

**One unprobed key.** For $g=r-1$ and $b=N-1$, the minimum possible risk with unit coverage is exactly $r/\max(k,n)$. Omit a uniform ID in the larger stratum and pass when $h'<r$. At worst the omission loses a member of a fixed marked $r$-square.

For the matching lower bound write the bad word as $HT$, where $H$ has $k-r$ I and $r$ O and ends in O, and $T$ has $r$ I and $n-r$ O and starts with I. Each of the $r$ O in $H$ and $r$ I in $T$ is essential. Omitting any one leaves $h'=r-1$. Without loss inspect the first $k-1,n-1$ queue entries before choosing the final stratum. These prefixes can simulate any rule until its first request exhausting either queue, after which the remaining stratum is forced, or until it stops. Padding only increases the opportunity to find a witness.

The two held-out letters are independently uniform within each stratum. With probability $r^2/(kn)$ both are essential and failure to witness is forced. If $k=r$ or $n=r$ this already suffices. Otherwise choose $H,T$ independently as follows. Let $D$ delete a uniformly random I and a uniformly random O independently. Take a stationary distribution of the chain $H\mapsto D(H)\,IO$ and independently one for $T\mapsto IO\,D(T)$. Both exist since finite-state Cesàro averages have stationary subsequential limits. In stationarity the required end letters hold.

If both held-out letters came from $H$, the observed word is $D(H)T$. If both came from $T$, it is $HD(T)$. These have exactly the same law, that of $D(H)\,IO\,D(T)$ with independent factors. Conditional arrival-label permutations are also identical. Yet the correct last probe is O in the first case and I in the second. Their probabilities are $r(k-r)/(kn)$ and $r(n-r)/(kn)$. At least the smaller probability contributes additional failure. Adding the both-essential case gives $r/\max(k,n)$. The mixture lower bound forces that much risk on some fixed panel. In particular $5/48>1/20$ rules out cap 63 for $g=4$.

## Two small separations

**At 5% risk.** For $k=3,n=4,r=3,g=2,b=3,\alpha=1/20$, the exact guarantees are

\[
\underbrace{1/9}_{\text{monotone nonadaptive}}\quad<\quad
\underbrace{17/144}_{\text{all nonadaptive}}\quad<\quad
\underbrace{11/90}_{\text{adaptive}}.
\]

Start with one uniform I and O. Below, order words refer to the sorted sample, with the third query uniform among unqueried IDs in its stratum.

| Rule | Third query and acceptance |
|---|---|
| A | O. Pass on IOO. |
| B | I. Pass on IIO or IOI. |
| C | I. Pass on IOI. |
| D | If the I won initially, use A. Otherwise use C. |
| E | If the I won initially, draw O and always pass. Otherwise use C. |

The attaining mixtures in order are $(4A+B)/5$, $(31A+6B+3C)/40$ and $(14A+3D+3E)/20$. The replay sums over all ordered draws on all 35 words. For the monotone upper bound, the four pivots obey $C\le1/18+(10/9)Q$ using the earlier coverage and risk notation.

For each other upper bound use the two good words `OOIOIIO` and `OOIOOII` and the bad word `OOOIIOI`. The weighted payoff $uP_1+vP_2-\beta P_3$ is at most $(u+v)/18$ for $(u,v,\beta)=(5,7,15)$ nonadaptively and $(2,1,4)$ adaptively. To check this, one initial draw of each letter can be given first. If the rule would draw two of the same letter first, its second letter choice was already fixed before any comparison, so the second draw of that stratum can be supplied as the third draw. If it would then choose three of one kind, simulate that third insertion uniformly among the three within-stratum positions using private randomness and ignore the other stratum. For each initial comparison and each third stratum, sum the positive weighted masses of the possible orders of the three arrival labels. Take the maximum across strata after summing the two initial outcomes for nonadaptive rules, or separately for each outcome for adaptive rules. The exact sums in the replay give the two stated bounds. Inserting $P_3\le1/20$ proves optimality.

**When every good panel must pass.** Take $k=n=4,r=3,g=1,b=5$. The best nonadaptive risk is $1/2$ by the split criterion. The exact adaptive risk is $5/12$. Query two of each. On `IOOI` query another I, on `OIIO` another O, otherwise choose fairly. Pass when $h'\le1$ after five.

For three misses let $X,Y$ count the marks in the first two draws per side. Each is independently 1 or 2 with equal probabilities. At $(2,2)$ a 2-square is visible. At $(1,1)$ charge the entire $1/4$ as risk. At $(2,1)$ the one winning O beats both missed I. If the other O beats neither, the sample is `OIIO` and the rule correctly queries O, obtaining a second winning O. If it beats both, a 2-square already exists. If it beats one, the sample is `OIOI`. This happens with conditional probability at most $2/3$ since the two I are a random pair of three. A fair last choice then fails with probability at most $1/2$. The $(1,2)$ case is symmetric. The risk is at most $1/4+(1/2)(2/3)(1/2)=5/12$. Four misses always reveal a 2-square.

For the matching lower bound use `OIOOIIOI`. The retained I loses to only one O and the losing O beats only one I. Thus a 2-square requires two marks from each side. Give the two draws per side first. This can simulate any rule up to its first third draw from a stratum. A final allocation below two on either side cannot witness a 2-square. At $(1,1)$ failure is forced. At each mixed count the `OIOI` ambiguity occurs with probability $2/3$, with the same distribution of arrival labels but opposite required last choices. This yields the matching lower bound. The replay also checks every bad word directly.

## Reproduction and limitations

From the directory containing these files, with assertions enabled, run

```sh
python3.11 -B minimax.py | cmp - minimax.txt
```

The replay uses only exact standard-library fractions and integer counts before decimal display. It checks the split calculations, the variable-cost dual, the practical lower and upper bounds, the queue-position and fixed-split budget thresholds, and the two small separations by enumeration. The one-unprobed-key result and the general reductions are proofs above. The checker does not solve the entire large game.

Source inputs for scope, paths under `artifacts/tc-overnight`, identified by SHA-256.

```text
0503d5c0f5f508abc31cca180799b6865f0e8df908fc6e178e73db3e362ce419  t/theory/pilot-rank-revised.md
c61405ee731cdbf207dd50f0785e1f26eb462af5c27f6780ec681c1d5709ca74  reviews/rank/review.md
66760f7dbe583ff5d617dafe7b4fbc84babead10a38f1576502e76cb9a973d6c  plans/training.md
```

These are post-design theoretical policies. No model, sampled outcomes or withheld panels entered the calculation. No claim follows about a fixed floating-point checkpoint's measured coverage, update alignment, training quality or elapsed savings. The remaining question for this oracle is how tightly the adaptive value for $g>0$ at realistic caps can be bounded without enumerating all sampled words.

# The sharp probe caps already hold on small finite alphabets

**Question.** The [general minimax theorem](../../tc-overnight/t/theory/minimax.md) and [direction construction](../../tc-overnight/t/theory/direction-cap.md) use a limiting argument on an infinite ordered domain for arbitrary numerical probes. Could a numerical rule beat the headline probe counts just because the keys live in a finite format?

**Result.** No, even with strict rankings. With 64 candidates, 16 selected, assurance probability at most $1/20$ on each failing panel and unit assurance probability on every perfect panel, the following minimum caps apply already to finite numerical families.

| Target for the head set | Minimum full probes | Number of available full score levels sufficient for the lower bound |
|---|---:|---:|
| At least 12 of the full top 16 | 31 | 1,064 |
| Exactly the full top 16 | 62 | 76 |
| Centered update cosine at least $4/5$ | 62 | 76 |
| Uncentered update cosine at least $4/5$ | 62 | 76 |

All four families admit the **same** projected head, query and known unit candidate norms. Every gradient coordinate and every full cosine can be represented exactly in binary32. A probe may return an entire gradient. This is a statement about finite inputs and exact oracle replies. It assumes neither a particular reduction order for a floating-point dot product nor unrestricted access to the classifier's hidden input features.

The proof below avoids Ramsey theory for these caps. It does not give the full real-oracle coverage curve at every smaller budget. In particular the quantitative bounds at cap 32 in the draft require their own hypotheses. Neither this result nor the original counts address the cost of the deterministic score-cutoff query in [T](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

## Rules and upper bounds on cost

Fix $k$ insiders selected by head cosine and $n$ outsiders. Set $N=k+n$. A perfect panel selects the same set by full cosine. Use the same public priority for ties. Full probes of candidate IDs may be adaptive and randomized, with no other hidden information. The risk bound concerns the chance of releasing the head set on each particular failing panel, over the private randomness, with the panel fixed beforehand. The cap counts distinct full candidates before release. On refusal the full ranking can be completed with probe reuse. Head and query acquisition, assurance, verification and any completion cost extra.

For an order target failing at $r$ or more exchanges, sample $s$ insiders and $t$ outsiders uniformly and independently without replacement. Assure on a clean sample, meaning no probed outsider beats a probed insider. With
$$
 x_s=\binom{k-s}{r}/\binom{k}{r},\qquad
 y_s=\binom{n-t}{r}/\binom{n}{r}, \qquad t=b-s,
$$
the false assurance probability is at most $x_s+y_s-x_sy_s$. Indeed one hit in each of $r$ fixed displaced insiders and $r$ fixed winning outsiders exposes a crossing. Binomial coefficients with too few objects are zero. The splits $9+22$ at $r=5$ and $16+46$ at $r=1$ meet risk $1/20$. The second also works for either direction target whenever the direction exists on perfect panels, because then every failure requires an exchange. The [zero-update case](../reviews/undefined/review.md) needs separate treatment.

## A moving cutoff with two perfect neighbors

Fix a positive integer $L$. Order a list of $N+2rL$ distinct levels from low to high in these blocks.

* Reserve the $n$ lowest levels for outsiders before their first use.
* For each step $j=1,\ldots,L$, reserve $r$ levels $I_j$ followed immediately by $r$ higher levels $O_j$.
* Reserve the $k$ highest levels for insiders after their last use.

At each step independently choose a uniform ordered list of $r$ distinct insider IDs and independently one of $r$ distinct outsider IDs. These are the marks for that step. The list order assigns the step's levels to its marks. Independently permute each reserve block over its stratum, once. An unused level need never appear.

For $1\le j\le L+1$, define a perfect panel $P_j$. Each insider reads its level from its **next** mark at or after $j$, defaulting to its high reserve. Each outsider reads its level from its **last** mark strictly before $j$, defaulting to its low reserve. Every insider beats every outsider. Define $B_j$ for $j\le L$ by taking insiders from $P_j$ and outsiders from $P_{j+1}$. Its full word is exactly
$$
 I^{k-r} O^r I^r O^{n-r}.
$$
The two central groups are precisely the marks at step $j$.

The crucial independence goes in opposite directions. The step's marked outsiders are independent of $P_j$. Changing just those outsiders produces $B_j$. The step's marked insiders are independent of $P_{j+1}$. Changing just those insiders also produces $B_j$. Each pair shares all replies except those at the changed IDs, even if the querying rule knows the construction. For gradient probes use the row-local decoder below.

## Counting adaptive paths

Pad every stopped decision to exactly $b$ different probes, with unused IDs chosen by any fixed convention. This retains the original decision. Use the same private random seed on coupled panels. Write $\mu_{j,s}$ for the probability of assurance at split $(s,b-s)$ on $P_j$, averaging over the construction and private seed. Suppose every perfect panel has assurance probability at least $p$. Set
$$
 \mu_s=L^{-1}\sum_{j=2}^{L}\mu_{j,s}, \qquad
 \sum_s\mu_s\ge(1-1/L)p .
$$
Choose a uniform step and run on $B_j$. Let $U_s$ be the probability of assurance at split $s$. The subevent also missing all marked outsiders has probability
$y_s L^{-1}\sum_{j=1}^L\mu_{j,s}\ge y_s\mu_s$.
Indeed running on $P_j$ until the first changed ID gives identical transcripts, and conditional on that perfect run the outsider marks are uniform. The corresponding probability for missing all marked insiders is $x_s L^{-1}\sum_{j=1}^L\mu_{j+1,s}\ge x_s\mu_s$.

The intersection of these subevents has probability **at most $z_s x_s y_s$**, where $z_s\ge0$ and $\sum_s z_s\le1$. To see this, condition on the step and the two sorted lists of values in the bad panel. By invariance under independent relabelings, the two assignments to IDs are independent uniform permutations. The marks are exactly the bottom $r$ insider values and top $r$ outsider values. Simulate replies in each stratum from a shuffled stack of ordinary values only, terminating without weight if a stack is exhausted before the cap. Let $z_s$ count probability of completing with assurance at split $s$ in this simulation, averaged over the conditioning. In the genuine run independently insert the marked values in uniform positions of each stack. Until the first mark the paths coincide, including all uses of the numerical replies. A completed ordinary path avoids every insertion with probability $x_s y_s$. Exhaustion contributes nothing. This argument does not condition on the data-dependent split of a genuine run and then treat its sampled ranks as uniform.

In particular, with $M_s=\max(x_s,y_s)$, inclusion-exclusion gives
$$
 U_s\ge\max\{M_s\mu_s,\ (x_s+y_s)\mu_s-z_s x_s y_s\}. \tag{1}
$$
Set $A=\min_s(x_s+y_s)$ over feasible splits. If $M_s\ge A$, take the first bound. Otherwise take weight $(A-M_s)/\min(x_s,y_s)$ on the second and the remaining weight on the first. This is a convex combination and the denominator is positive in this case. Summing yields the general finite lower bound
$$
 \boxed{\quad
 \sup_{\text{bad panel}}\Pr(\text{assure})
 \ge (1-1/L)p A-\max_s M_s(A-M_s)_+
 \ge (1-1/L)p A-A^2/4 .
 \quad} \tag{2}
$$
It suffices that the constructed bad panels fail the chosen target. A stronger special case whenever $\min_s M_s=A$ is the first term alone.

* For $b=30,r=5$, $A=1127/21996$ at $s=8$. With $p=1,L=100$ the last expression in (2) is $2422406483/48382401600>1/20$.
* For $b=61,r=1$, the possible $s$ are 13 through 16. The minimum of $M_s$ is $1/16$, also the minimum sum. At $p=1,L=6$ this gives $5/96>1/20$.

Smaller caps cannot improve unit coverage. The use of a prior proves the existence of a bad **fixed** panel for each rule violating the claimed cap. No average-case sampling assumption is required in deployment.

## A finite gradient decoder with no unbounded row

Use levels $\tau=j\,2^{-22}$, $1\le j\le1064$, taking the first 76 when sufficient. The first 16 IDs are insiders. Put $\delta=2^{-7}$, $a_i=\delta\mathbf1_{\{i\le16\}}+i\,2^{-22}$ for $1\le i\le64$, and $b_i=(5\tau_i-3a_i)/4$. In the first three, next one and remaining coordinates respectively, take
$$
 g_i=(0,a_i,\delta\ ;\ b_i\ ;\ w_i),\qquad
 m=(0,3/4,0\ ;\ 1\ ;\ 0).
$$
Choose $w_i$ below to give $\|g_i\|_2=1$. Head cosine is $a_i/\sqrt{a_i^2+\delta^2}$, strictly increasing in $a_i$. Full cosine is exactly $\tau_i$. All logits can be zero. The head is a coordinate projection and the full reply is a function only of the public ID and its individual key.

In the residual block give each stratum its own coordinate line, and let $v_i$ be signed unit vectors with equal numbers of each sign within each stratum. Put $D=2^{24}$ and
$$
 R_i=D^2-(Da_i)^2-(D\delta)^2-(Db_i)^2,\qquad
 h_i=\lfloor\sqrt{R_i}\rfloor .
$$
These are integers. Start with $w_i=(h_i/D)v_i$. The unused squared numerator $R_i-h_i^2<2D$ has bits indexed from 0 through 24. In separate extra coordinates for each set bit $j$, append $2^{j/2}/D$ if $j$ is even, or two copies of $2^{(j-1)/2}/D$ if $j$ is odd. Use zeros at unset bits. The same 37 extra coordinates work for all rows. All resulting coordinates are binary32-representable dyadics. The squared norm is one exactly. As $|a_i|,|b_i|,\delta<1/100$,
$$
 \|w_i-v_i\|_2^2
 \le(3/10000+1/D)^2+2/D < (1/2000)^2 .
$$

Consider the unscaled top sum or subtract $1/4$ of the pool sum. In either case the sum of the absolute coefficients is at most 24. For the unchanged insider set the residual block has norm below $24/2000$ by cancellation. Its second visible coordinate is at least $12(\delta-64\,2^{-22})>9/100$ in either convention. After any single exchange the residual block has norm at least $\sqrt2-24/2000>7/5$ because the removed and added signed coordinates are orthogonal. The other block has norm at most $24\sqrt3/100$. Consequently the absolute cosine between the original and exchanged sums is bounded by
$$
 \frac{24/2000}{9/100}+\frac{24\sqrt3/100}{7/5}<4/5.
$$
Both sums are defined. This proves failure for every bad word needed at $r=1$. No direction claim about the $r=5$ bad words is required.

For an explicit classifier use binary logit $u^\top(2h+2M\theta)$ at $u=e_1,\theta=0$ with label zero and logistic loss. On each input let $h$ be the displayed head and $M=e_1 v^\top$ with $v$ its whole hidden block, including the fourth coordinate. Use the corresponding query values as well. The logit vanishes and the parameter gradient is $(h,v)$. Access to $M$ itself counts as a probe in this model. A white-box procedure supplied with all these tables is outside the oracle. This example addresses a limitation of prospective diagnostics in [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). It does not assert that pretrained gradient populations resemble the adversarial family.

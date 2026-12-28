# Four spare scores suffice to force 62 probes

Take 64 candidates with distinct full scores assigned from a **known ordered alphabet** of $M$ levels. The tester knows the 16 readout winners I and 48 outsiders O. A perfect panel has exactly the same top set under full scoring. Require assurance with probability one on every perfect panel and at most $1/20$ on **each** panel failing the target. A tester can adaptively request whole gradients using independent private randomness. Count distinct candidates before it assures or abstains. Head, query, norms, tie policy and oracle conventions are as in the [finite game](finite-keys.md). A perfect set must give a defined update for a direction claim.

| Possible numerical levels $M$ | 64 | 65 | 66 | 67 | At least 68 |
|---|---:|---:|---:|---:|---:|
| Least maximum probes | **16** | **53** | **61** | **61** | **62** |

The table applies separately to exact set membership, centered cosine at least .8 and raw cosine at least .8. For membership, the domain contains all injective assignments. For direction we need rich enough replies to realize the displayed one-exchange failures. The [one-function classifier](same-function.md) realizes all of them using just the first 68 levels. All its visible activations in the specified graph, the full query gradient, all readout gradients and the known unit lengths stay fixed. A row's full reply depends only on its own ID and level. Every single exchange fails both directions. Thus any domain allowing those assignments with that common information suffices. The upper rules use only the known alphabet and the probed scores. Here the levels are exact keys, even if an implementation computes slightly perturbed values preserving the same order.

A previous [edge argument](../reviews/finite-keys/review.md) used 70 levels for sufficiency. The new four-level boundary also gives a limit to interpreting the comparison-only proof. Public numerical information can matter substantially when almost every level has to be used.

## The two smallest alphabets

Write $k=16$, $n=48$ and count levels from the bottom. A cap-$b$ decision can be padded with distinct unused queries up to $b$ without changing it. In all lower bounds use the same private randomness on paired inputs. The finitely many perfect inputs in each argument assure simultaneously outside a null set.

At $M=64$ probe all 16 I. Accept exactly if they occupy 49 through 64. Conversely, fix a perfect assignment and exchange the levels of one uniform I and one independent uniform O. Missing both retains the entire transcript. At any split $s+t=15$ the probability is $(k-s)(n-t)/(kn)\ge1/16$. Average over seeds. Some fixed exchange violates the risk.

At $M=65$ there is just one ambiguous level, 49. An observed I below it or an O above it certifies failure of membership. For $48\le b\le64$ put $d=64-b$. The exact smallest possible maximum risk with perfect completeness is
$$
                        \frac{d(d+1)}{4kn}.                  \tag{A}
$$

**Upper bound.** Flip a fair coin for which stratum to scan first, shuffling within both independently. On observing 49 in the first stratum continue immediately with the other stratum, returning if necessary. Refuse on an improper side of 49 as above. If both strata have improper rows, either the first group is finished, or a 49 causes a switch. In the latter case charge a miss as follows. A panel with 49 in one stratum and an improper row in the other can miss the witness only if the stratum with 49 goes first. Otherwise the improper row is found in the complete first scan. For a fixed improper row opposite 49, failing to find it also requires the sum of their two shuffled positions to exceed $b$. There are $d(d+1)/2$ such pairs out of $kn$. If 49 is absent and the panel is bad, both sides have improper rows. If just one side has improper rows, the opposite stratum must contain 49 by counting. This proves (A) as an upper bound.

**Lower bound.** Start at a perfect assignment using 50 through 65 for I and 1 through 48 for O. A perfect neighbor $P_i$ moves insider $i$ alone to 49. Moving outsider $j$ into the vacated high slot gives a bad neighbor differing there alone. There is a second family interchanging I and O, through perfect neighbors $Q_j$ with $j$ at 49. All these failures have one exchange.

Fix the seed. Suppose the base path omits $u$ I and $v$ O, $u+v=d$. For each of the $u$ omitted insiders the run on $P_i$ omits the same $v$ outsiders. For the $a$-th insider probed on the base path the run on $P_i$ must include at least $a$ insiders before it can change course, so misses at least $(n-b+a)_+$ outsiders. Summing over $i$ charges at least
$$
             uv+\sum_{a=1}^{k-u}(n-b+a)_+=uv+v(v+1)/2
$$
bad assurances, since each omitted outsider supplies one indistinguishable bad neighbor. Reversing the argument adds $uv+u(u+1)/2$. The total is $d(d+1)/2+uv$ among $2kn$ bad tests. Averaging proves (A) against adaptive numerical probes. The value falls from $13/256$ at cap 52 to $11/256$ at 53.

## Two or three spare levels

At $M=66$, reserve 1 and 66 and use all levels 2 through 65 in a perfect panel. Moving **any** one I to 1 or any one O to 66 makes a one-exchange failure. Each omission probability on the perfect panel must therefore be at most $1/20$. Four omissions are impossible since $64/20<4$. This lower bound persists for any larger alphabet.

The following 61-probe rule works at $M=67$ and hence at 66 by embedding. The ambiguous levels are $49,50,51$. Draw 13 I and 45 O uniformly without replacement in independent samples. Throughout the test refuse if a probed I is below 49, a probed O above 51, or any probed O beats any probed I. Otherwise proceed as follows.

1. If an I at 49 was seen, finish all O. If an O at 51 was seen, finish all I. These cases cannot coexist after the refusal checks. Passing now guarantees a perfect panel. For example all 48 O below 49 occupy all low slots.
2. Otherwise draw three more rows. Leave **one** I unprobed with probability $48/61$ if an I at 50 was seen and $39/61$ otherwise. With remaining probability leave zero I unprobed. Leave the rest of the three omissions among O. Use uniform subsets of the indicated sizes.

Assure unless a refusal occurred. Every perfect panel passes. If a particular I has a level below 49, passing requires stage 2 and omitting it, with probability at most $(3/16)(48/61)/3=3/61$. For an O above 51 use $(3/48)(3-39/61)/3=3/61$. Otherwise a failing panel has a crossing in the three-level overlap. Fix one. For each pair below the bound first requires missing an extreme value in the initial sample. If both crossing rows are hidden charge the entire event. When the middle row was seen use its corresponding omission probability for the remaining extreme.

| I and O levels | Upper bound on bad assurance |
|---|---|
| 49 and 50 | $(3/16)[3/48+(45/48)(13/61)]=3/61$ |
| 50 and 51 | $(3/48)[3/16+(13/16)(45/61)]=3/61$ |
| 49 and 51 | $(3/16)(3/48)=3/256$ |

Here $3/61<1/20$. At 66 levels with ambiguous values 49 and 50, the analogous extreme scans and a constant probability $3/4$ of leaving one I give risk at most $3/64$. The only central crossing hides both extremes initially or fails. The single-row lower bound gives equality for that cap at 66.

## Four spare levels

Consider $M=68$ and $b=61$. Suppose a rule has worst bad risk $\alpha$. Fix a base assignment with I at levels 52 through 67 and O at 2 through 49. Choose $i$ uniform in I and $j$ uniform in O independently. Moving $i$ alone to 50 gives a perfect $L_i$. Moving $j$ alone to 51 from the base gives a perfect $R_j$. Doing both gives a failing $B_{ij}$ with just one exchange.

* On $L_i$ any one I moved to 1 causes a failure. Thus the expected number of I omitted is at most $k\alpha$. The probability of missing $j$ is at least $(3-k\alpha)/n$. The same path on $B_{ij}$ assures without seeing $j$.
* On $R_j$ any one O moved to 68 causes a failure. The probability of missing $i$ is at least $(3-n\alpha)/k$. The same path on $B_{ij}$ assures without seeing $i$.
* Missing **both** is exactly the event of missing both on the base. There the path is independent of $i,j$. Among three omissions there are at most two cross-stratum pairs, so the overlap is at most $2/(kn)$.

Consequently
$$
  \alpha\ge \frac{3-k\alpha}{n}+\frac{3-n\alpha}{k}-\frac2{kn},
  \qquad
  \alpha\ge \frac{95}{1664}>\frac1{20}.
$$
At 62 the standard clean rule probes all 16 I and 46 random O, giving risk at most $2/48$. All larger domains containing the four spare levels inherit the lower bound.

## Scope and replay

With ties, a known alphabet of (score, priority) pairs can be much larger than the number of numerical values. Its allowed assignments may also be restricted by IDs. The table assumes distinct levels and unrestricted injections as specified above. For a single perfect panel with a known zero centered update the direction convention changes the problem. See [the separate audit](../reviews/undefined/review.md). An abstention completes the reference using up to 64 rows in total. This table concerns the cap before assurance and makes no statement about actual runtime, the frequency of perfect panels or guarantees conditional on a release.

Run `python3.11 -B alphabet.py | cmp - alphabet.txt` from this directory. The [exact check](alphabet.py) counts both probe schedules around (A), tests all 252 feasible 67-level type profiles with at most three improper rows on either side, and verifies 768 crossings and 2,560 one-row neighbors at 68 levels. [Transcript](alphabet.txt). General adaptive lower bounds use the coupling proofs above.

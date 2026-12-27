# When can a readout stand in for the full gradient?

*Draft research note for [PR 22](https://github.com/robbiemu/sufficient-work/pull/22) · [proofs and replays](../probes/) · [prospective tests](../reports/measurements.md)*

**One inversion can reverse the update.** Even if every perfect top set must be accepted, there is room for cheap approximate membership checks. There is much less room for a uniform guarantee on direction. For a pool of 64 and a selection of 16, with a 5% cap on a false assurance for each fixed failing pool, the sharp costs are 31 full candidate gradients for 12 hits and 62 for either exact membership or centered update cosine at least .8. These are adaptive lower bounds. They hold with all readout gradients, the full validation gradient, known unit candidate lengths and even one fixed input-to-logit function across the hard cases.

Which case occurs on a trained checkpoint is an empirical question. A readout pilot approved 19 of 26 held-out Qwen rankings and rejected all 64 primary Pythia rankings. On the two Pythia models, key gradients in the last two blocks concentrated along a line per head. Adding the lines in every layer to the readout recovered the ranking target on 32 of 32 paired comparisons. This still requires a full backward sweep and missed the centered target on three. We separate the cost of finding a ranking, the cost of certifying it and the metric used to define the reference.

## 1. The decision

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks for a diagnostic before selection, a mechanism for agreement and a theory for realistic gradient laws. We study approval of one inexpensive selection on a frozen checkpoint. There is no training, optimizer step or test-accuracy endpoint here.

Let $g_i$ be the gradient of candidate loss $i$, $q$ a nonzero validation gradient and $P$ projection onto the readout parameters. Order by cosine with $q$ in the full coordinates and by cosine with $Pq$ using $Pg_i$ in the readout. Assume positive score denominators and fixed priority for ties. Let $S$ and $F$ be the first 16 IDs under the readout and full orders. For a set $A$ of 16 define
$$
 d_A=\sum_{i=1}^{64}(\mathbf1_{i\in A}-1/4)g_i .
$$
This is 16 times the difference between its mean and the pool mean. Direction always compares $d_S$ and $d_F$ in the **same full space**. The raw version drops the subtraction. A perfect panel has $S=F$.

The ranking target in the experiments is Kendall $\tau\ge1/2$ over all 64 IDs. The Qwen readout uses just the output contribution of a tied weight. This acts as a proxy scorer, without the literal projection property used in the classifier proofs.

Give a diagnostic all readout gradients and the full query $q$ first. The lower bounds allow known candidate lengths as well. A probe reveals one additional full gradient, and successive distinct IDs can depend on any earlier answers and private randomness. No other access to hidden parameters, vectors or their sums is granted. The diagnostic either authorizes $S$ or abstains. The panel is fixed independently of the coins. For failure class $\mathcal B$, assurance event $A$ and required class $\mathcal G$ impose
$$
 \sup_{\mathcal B}\Pr(A)\le\alpha,\qquad \inf_{\mathcal G}\Pr(A)\ge p.
$$
The first probability does not control mistakes conditional on approval. All approvals on a population consisting entirely of failures would be wrong. The probe cap concerns the decision. A refusal can reuse its probes and complete all 64 full scores. At cap $b$ with a fixed split, release saves $64-b$ full candidate evaluations, refusal saves zero. Both must pay for the query, any readout scoring, decisions and the requested output.

### One inversion with five trainable parameters

Use features $h=(u+a(v+bz)+cz,y)$, logit $w^\top h$ and binary logistic loss with label zero. Set $w=(1,0)$, $a=1$, $b=\pm1$, $c=-b$. The features are $(u+v,y)$ everywhere. Take $u=1-v$ on the data and query. Dropping a common positive factor gives the gradient $(1,y,v+bz,z,z)$. The query uses $(v,z,y)=(1/2,0,0)$.

Using zero-based IDs in this example, set $z=0,v=1/16$ except at ID 15, which has $v=0,z=1/8$. For the first 15 examples set $y$ to $1,\ldots,14,-105$ divided by 1024. Next use $1/4,1/2$. For the final 47 use the 23 pairs $-(3/4+(j+23)/1024), 3/4+j/1024$ for $j=1,\ldots,23$ and then $1+529/1024$. The readout sorts by increasing $|y|$. Only the third gradient coordinate of ID 15 changes, with its magnitude preserved. The two full orders differ only by exchanging 15 and 16 at the cutoff. In one setting both rankings agree. In the other, 15 winners remain, Kendall $\tau=1007/1008$ and
$$
  d_S+3d_F=3\sum_{i<15}g_i+2g_{16}-\sum_{i>16}g_i=0 .
$$
The fourth coordinate is nonzero in each centered sum. Their cosine is $-1$. The [full construction](../probes/one-exchange.md) permits arbitrarily small within-panel length variation. An [independent calculation](../reviews/exchange/review.md) checks all pair comparisons. A tester who knows which row can change would probe it first. A different argument is needed for an adaptive lower bound.

## 2. Three sharp probe limits

**Theorem.** Require $\alpha=1/20$ and $p=1$ on all perfect panels. For direction assume perfect panels have defined updates. The least caps, with the indicated optimal rules, are

| Target | First failing exchange count used | Probe I + O | Cap | Worst risk bound |
|---|---:|---:|---:|---:|
| $\lvert S\cap F\rvert\ge12$ | 5 | 9 + 22 | 31 | $1683/39104$ |
| $S=F$ | 1 | 16 + 46 | 62 | $1/24$ |
| Centered or raw cosine $\ge4/5$, separately | 1 in the hard family | 16 + 46 | 62 | $1/24$ |

Here I means an insider in $S$, O an outsider. The general coverage promise is important. It does not demand that every good but imperfect panel pass.

**Upper bound.** Sample independent uniform subsets of $s$ insiders and $t$ outsiders without replacement. Assure if every sampled insider beats every sampled outsider in full scoring. When there are at least $r$ exchanges, fix $r$ missed insiders and $r$ winning outsiders. Hitting both groups exposes a crossing. Put
$$
 x_s=\binom{16-s}r/\binom{16}r,\qquad
 y_s=\binom{48-t}r/\binom{48}r,\qquad t=b-s.
$$
The miss probability is at most $x_s+y_s-x_sy_s$. A direction failure requires a membership change under the stated promise. The table follows by substitution.

**Lower bound with numerical replies.** Here is a short version of the [finite proof](../probes/finite-keys.md). Reserve 48 low levels for O, then $L$ consecutive blocks with $r$ I levels followed by $r$ higher O levels, then 16 high reserves for I. Independently at every step and on each side mark a uniformly random ordered list of $r$ IDs and assign them the step's levels. Randomly permute the reserves within each side. At position $j=1,\ldots,L+1$ give each I its **next** mark starting at $j$ and each O its **last** mark strictly before $j$. Use the appropriate reserves when needed. These panels $P_j$ are perfect. Taking I from $P_j$ and O from $P_{j+1}$ gives $B_j$ with precisely the step's $r$ exchanges.

Pad a decision to $b$ probes without changing it. Couple runs by the same private seed. Write $\mu_s=L^{-1}\sum_{j=2}^L\Pr_{P_j}(\text{split }s)$, suppressing the determined outsider count. The mass sums to $1-1/L$. In a uniformly chosen bad step the probability of assurance with split $s$ while missing the O marks is at least $y_s\mu_s$. The marks are independent of the entire left perfect neighbor, and the transcript agrees until the first affected ID. Likewise the right neighbor gives $x_s\mu_s$.

The overlap is at most $x_sy_s z_s$ with $\sum_s z_s\le1$. Conditional on the sorted bad lists, their assignments are uniform independent permutations within strata. Run the adaptive algorithm on two shuffled stacks of ordinary levels, discarding only paths that request a draw past the end of a stack. Let $z_s$ be the mass of completed assuring paths with that split. Independently insert the marks in uniform positions. A completed path avoids the insertions with probability $x_s y_s$. This accounts for arbitrary numerical decisions without assuming the final split was fixed in advance. Each full reply in the construction below depends only on its own level and ID.

With $M_s=\max(x_s,y_s)$, the assurance mass at split $s$ is at least the larger of $M_s\mu_s$ and $(x_s+y_s)\mu_s-x_sy_sz_s$. Put $A=\min_s(x_s+y_s)$. If $M_s<A$, take weight $(A-M_s)/\min(x_s,y_s)$ on the second bound. Otherwise take the first alone. Summation gives worst risk at least
$$
 (1-1/L)A-\max_s M_s(A-M_s)_+ .
$$
At $b=30,r=5,L=100$, $A=1127/21996$ and even subtracting $A^2/4$ gives more than $1/20$. At $b=61,r=1,L=6$ the bound is $5/96$. The [independent proof checks](../reviews/finite-keys/review.md) also reduce the number of levels needed.

**One classifier realizing the hard assignments.** The response to one probe must reveal nothing about the level assigned to another row beyond the given assignment constraints. The following is a real-arithmetic variant of the [dyadic construction](../probes/same-function.md). Take one-based IDs $i$, $\delta=2^{-7}$, $\ell=2^{-6}$, $R=2^{-22}$ and $a_i=\delta\mathbf1_{i\le16}+i\,2^{-21}$. Give the candidate readout $h_i=(0,a_i,\delta)$ and the query $h_q=(0,1/2,0)$. For a desired full cosine $\tau_i$ use the block $v_i=(3\tau_i/2,\sqrt{R^2-9\tau_i^2/4})$. Choose all levels positive and below $2R/3$. In a disjoint pair of coordinates use signed unit vectors $s_i$ on one axis per stratum, balanced in sign within each. Set
$$
 A_i=(-a_i/2,\ v_i,\ t_i s_i,\ \ell e_i^\top,\ \delta),\quad
 t_i^2=1-5a_i^2/4-2\delta^2-2\ell^2-R^2.
$$
Use the positive root. For input $(x,y)$ with $x$ on 64 coordinates let the readout receive
$$
 h(x,y)=\sum_i h_i x_i +h_q y+
 e_1\{x^\top(A\theta-\ell\delta\mathbf1)+y b^\top\theta\},
$$
where $b$ has ones on the first coordinate and at the start of the variable block. Train $u,\theta,A$ in logit $2u^\top h$ at $u=e_1,\theta=\ell e_{\rm last}$, with binary loss and label zero. The 65 inputs are coordinate vectors. The logit vanishes on **all** inputs. In the graph evaluating $A\theta$ first, even that intermediate is fixed. The gradients are $(h_i,A_i^\top,e_i\theta^\top)$ and $(h_q,b,0)$. Candidate norms equal one. The query norm is $3/2$. The first two dot contributions cancel, leaving $3\tau_i/2$. The head order is strict.

For the unaltered top set, the balanced hidden axes contribute norm below $24/2000$ since $t_i>1-1/2000$. The second readout coordinate exceeds $9/100$. After any exchange of one I with one O the two axes contribute at least $\sqrt2-24/2000>7/5$, while the rest contributes at most $24/\sqrt{1000}$. These estimates use a coefficient absolute sum at most 24, valid both raw and centered. Cauchy on the two blocks bounds the absolute cosine by
$$
 \frac{24/2000}{9/100}+\frac{24/\sqrt{1000}}{7/5}<4/5 .
$$
The private matrix derivatives exclude zero updates. This proves the result even with whole-gradient answers. Reading hidden entries of $A$ for free would immediately disclose the levels. [Same-function review](../reviews/same-function/review.md) · [Binary32 version and scoring contract](../probes/rounded.md).

## 3. What changes the answer?

**More numerical information.** The [unrestricted game](../../tc-overnight/t/theory/minimax.md) gives the optimum approval probability on the worst perfect panel when the cap stops short. With 30 probes for 12 hits it is $32994/33485$. With 32 for exact or either direction it is just **$3/40$**. For the latter, reading every insider and 16 random outsiders misses one winning outsider with probability $2/3$. Approve a clean result with probability $(1/20)/(2/3)$. A finite *known* score alphabet allows adaptive improvements even on a strict 65,536-level binary32 family. Their maximum size is below $2\cdot10^{-110}$ and $8\cdot10^{-303}$ respectively on those families. [Recall proof](../probes/finite-recall.md) · [Exact and direction proof](../probes/finite-coverage.md) · [Independent checks](../reviews/renewal/review.md) and [precision audit](../reviews/finite-precision/review.md)

A tiny alphabet can change the cap dramatically. Allow arbitrary assignments of distinct full keys from a publicly ordered alphabet of size $M$, including all assignments in the common-information family of §2. Its replies are row-local and every single exchange fails both directions. The latter property is essential to this converse. For exact or either direction separately the least caps for full coverage are

| $M$ | 64 | 65 | 66 | 67 | $\ge68$ |
|---|---:|---:|---:|---:|---:|
| Cap | 16 | 53 | 61 | 61 | 62 |

At 64, every high slot must be occupied. Inspect the 16 insiders. For 68, start with I occupying levels 52–67 and O occupying 2–49. Move a uniform insider $i$ to 50 or a uniform outsider $j$ to 51. Either move alone preserves the set. Together they produce a one-exchange failure.

With 61 probes there are three omissions. On the left neighbor every I could fall to 1 alone. Thus for worst risk $\alpha$ the expected number of I omissions is at most $16\alpha$. The probability of omitting the independent $j$ is at least $(3-16\alpha)/48$. That transcript passes on the two-move failure. Similarly on the right, where every O could rise to 68, missing $i$ contributes at least $(3-48\alpha)/16$. Missing both agrees with the original panel, where at most two cross pairs are omitted. Therefore
$$
 \alpha\ \ge\ (3-16\alpha)/48+(3-48\alpha)/16-2/768
 \quad\Longrightarrow\quad \alpha\ge95/1664>1/20 .
$$
Just four spare levels restore the full cap. With one spare and $48\le b\le64$ the exact minimax risk is $(64-b)(65-b)/(4\cdot16\cdot48)$. An optimal rule switches strata upon seeing the ambiguous level in the first scan. ID-dependent ties can restrict assignments and require a different analysis. [All five proofs](../probes/alphabet.md) · [Check](../reviews/alphabet/review.md) · [Sharp risk $2305/48384$ at $M=67$, cap 61](../reviews/risk67/review.md)

**Zero updates.** So far every perfect panel has a defined direction. Suppose we instead require coverage on *defined* perfect panels and count every undefined comparison as bad. With positive known norms in the unrestricted real oracle, the best coverage for centered direction is
$$
 p_b(\alpha)=
 \begin{cases}
 \alpha & b\le62,\\
 \alpha+\min\{47\alpha/96,(1-\alpha)/64\}& b=63,\\
 1& b=64.
 \end{cases}
$$
At 5% the penultimate value is $83/1280$. For intuition put $y_j=(\mathbf1_{j\in S}-1/4)g_j$. After omitting $j$, a nonzero value of $\|\sum_{i\ne j} y_i\|^2-\|y_j\|^2$ proves nonvanishing. Summing these certificates gives $62\|d_S\|^2$. A defined update forces at least one witness. The converse hides a single exceptional omission among almost indistinguishable partial Grams. [Full proof](../reviews/undefined/review.md) · [Small-risk extension](../reviews/boundary-game/review.md) · [Separate audit](../reviews/risk/review.md)

One can instead require approval on perfect panels with $P d_S\ne0$. Check the visible witness before the clean test. A failure after this check must involve an exchange, even if $d_F$ vanishes. This gives the 62-probe guarantee on the restricted class. A defined perfect panel whose centered sum lies wholly in the hidden space can be refused.

**Changing the desired coverage.** Require useful power on *every* good panel even when the sets differ. In an exact real individual-row oracle, [a family with one exchange](../information/wide-gap.md) supplies every head and full score, both selections and all lengths. Good cosines exceed .998 and bad ones are below .15. For every $b<64$ the best uniform good-panel approval over the family is only $\alpha$. The regret in this example comes from near cancellation. There is no positive uniform lower bound on centered lengths. Access to a single aggregate could also distinguish the cases. [Independent audit](../reviews/wide-gap/review.md)

## 4. A model that predicts direction and can be tested

For a fixed observation, including everything used to choose both lists, suppose $g_i=v_i+r_i u_i$. Visible $v_i$ belong to a common subspace, $r_i\ge0$ are known, and the hidden unit vectors for positive lengths are conditionally independent and centered in its orthogonal complement. Require $\operatorname{tr}(K_iK_j)\le1/d$ for $i\ne j$, where $K_i$ is the conditional second moment of $u_i$. For a common $K$ take $d=1/\operatorname{tr}(K^2)$. Parameter count alone gives no such lower bound on effective dimension.

Write $c,b$ for the two centered coefficient vectors, $H$ for the candidate Gram and $H_0$ for the visible Gram plus $\operatorname{diag}(r_i^2)$. For $\rho=4/5$ choose any positive $\lambda$ using only the observations. Set
$$
 J=cb^\top+bc^\top-\rho(\lambda cc^\top+bb^\top/\lambda),
 \quad\mu=\langle J,H_0\rangle,\qquad V=4\sum_{i<j}J_{ij}^2r_i^2r_j^2.
$$
When $\mu>0$ the conditional failure probability, counting undefined angles, is at most
$$
                         V/(V+d\mu^2).
$$
Indeed a positive $\langle J,H\rangle$ suffices by arithmetic and geometric means. Distinct pair dots are uncorrelated even when sharing one endpoint, by integrating out the other endpoints. Each has variance at most $1/d$. Apply the one-sided second-moment inequality. When both quadratic forms are positive, taking $\lambda=\sqrt{b^\top H_0 b/(c^\top H_0 c)}$ makes positivity agree with testing the angle computed on $H_0$. This is a **conditional** result. Obtaining the selection information can already require full scoring.

The $1/d$ order can be necessary. Use readout coordinates 1 and 2, query $(1,1,2)$, 15 common winners $(t,t,t)$, 47 common losers $(-t,0,0)$ and two contenders $(p,t,0)+u,(p,0,t)+v$, with $t=.001,\ p=6-48t$. Independently draw $u$ uniformly from a unit regular $d$-simplex and $v$ from its negative. Both have second moment $I/d$. The head picks the first contender, full the second. The two sums have equal squared lengths. Their angle fails exactly for
$$
 u^\top v<-4619261/4625000 .
$$
The dot is $-1$ with probability $1/(d+1)$ and $1/d$ otherwise. At $d=64$ the predicted cosine is .896042 and the adverse one .799885. Actual risk $1/65$ nearly attains the bound .0154223. A perturbed family approaches equality with strict orders and nonvanishing cutoff gaps. Identical conditional laws impose additional restrictions. Even for different laws, with the additional conditional fourth moment of each active pair dot bounded by $\kappa/d^2$, expansion and counting instead give $15\kappa V^2/(d^2\mu^4)$. [Model](../probes/orientation.md) · [Panel](../probes/sharp.md) · [Corrected count](../probes/tail-correction.md) · [Independent challenge](../reviews/tail-objections/review.md)

**Testing the assumptions.** For repeated queries on Qwen, hold fixed the 2,040 distinct ordered selection pairs from the original four mixture rays per subject. Using new numerical Grams for their updates, 310 miss .8 centered. The conditional predictor at 5% releases 1,380 at $d=64$ with zero misses and 1,513 at $d=1024$ with one. One miss alone is compatible with the bound. The issue is the model. Repeated active inputs can have dot one by construction. After excluding the two panels with repetitions, the mean squared residual alignment on the remaining 24 is .048411. An exploratory [matching test](../probes/orientation-test.md) gives an upper tail bound .010402 under the conditional model at 1,024. This cautions against deriving a deployment guarantee from dimension. [Numerical and model audit](../reviews/qwen-angles/review.md)

**A deterministic alternative with paid evidence.** Suppose we already have lengths, four full query dots per candidate and the ten distinct entries of the query Gram. For fixed selection pairs, let $x,y$ denote their centered sums. Bounding $\|x+y\|$ below by projection and $\|x-y\|$ above by a fit and the switched residual lengths can prove $\|x+y\|>3\|x-y\|$, hence cosine above .8. The [reviewer's test](../span/README.md) authorizes 789 pairs. The [robust classification](../reviews/robust-all/review.md) allows every positive semidefinite joint Gram satisfying the 330 bounds per panel on 64 squared lengths, 256 dots and ten query entries with the specified $1/1024$ allowances. It finds 793 universally good pairs and constructs a strict adverse completion separately for each of the other 1,247. No input equality or model realization constraint is imposed. These are statements for **supplied** sets. The sets need not be reselected by every feasible completion. In fact refreshing the normalized keys changed a winner at 1,058 of 2,075 distinct interior membership knots. Using both solvers as interchangeable predictions at a query would change the problem.

## 5. A mechanism and a limit on its interpretation

[The prospective trials](../reports/measurements.md) supply a failure as well as a success for the original diagnostic. On Pythia-70M the readout pilot rejected 63 failures and one success. The readout plus the final two attention groups reached the ranking and centered targets on all 48 requests held back from choosing that proxy. On new response tasks this proxy reached Kendall on 15 of 16 at 70M and only 5 of 16 at 160M. The full validation gradient can choose a backward depth *before* the pilot. Retain the shallowest complete suffix with at least 90% of its squared length. The registered pilot then released seven of eight new paired requests. Each release was Kendall-correct. One refused ranking was also good, with centered cosine .765907. Resident time fell by 9.96% and 12.47% on the two models including refusals. These small paired samples have no bad query-chosen rankings.

Why might a readout miss the order? For affine key input $z_t$ the gradient of one head's key map is $\sum_t a_t[z_t^\top,1]$ with $a_t$ its output cotangent. In attention, the derivative of a query-key dot with respect to a key is the query. Thus query outputs concentrated along a line can concentrate the key derivatives. Over the 48 coordinates untouched by rotary position encoding, take the leading left singular line of
$$
 [W\operatorname{diag}(\gamma)(I-\mathbf1\mathbf1^\top/D),\ W\beta+b],
$$
using the query map and its input normalization. The line depends on weights alone. Retain the key derivative projected on that line, including bias and cross-position contributions. Across four response panels, the last two blocks' lines captured median fractions 99.63% and 99.73% of local key energy at 70M and 160M. The corresponding fractions of **whole-gradient** energy were 76.20% and 18.14%. The same local concentration can have very different effects. [Checkpoint study](../reviews/state-lines/review.md) · [Key controls](../reviews/keys/review.md)

Applying this rule throughout the model on another 16 paired panels adds 24,624 or 110,736 coordinates to the respective readout gradients. In 32 first-query comparisons, Kendall successes went from 3 with readout alone to 17 with fixed control coordinates and 32 with the learned weight lines. The latter reached 12 hits on all 32, exact membership on 13 and centered agreement on 29. The ranking pilot released 30. On one release, `160-common1`, raw .866082 fell to .731056 after centering. A reduced scoring dimension still needs backpropagation through every block. The panels and priorities were previously used with other proxies. [All-layer audit](../reviews/depth-lines/review.md)

**The reference geometry matters.** Keep these lines fixed and multiply the key and query components on them by $r$ and $1/r$ respectively, including biases. In real arithmetic all attention dots, residual outputs, logits and readout gradients stay unchanged. If $K,Q$ are the corresponding key and query derivative Grams at the original point,
$$
                   G(r)=G(1)+(r^{-2}-1)K+(r^2-1)Q .
$$
Return to the **readout alone**. Reselect the full winners at each $r>0$, measuring both updates in the changed metric. On the recorded numbers, exactly 17 of 32 can reach Kendall agreement somewhere on this entire path. The common choice $r=16$ reaches all 17. The other 15 fail everywhere. Centered agreement can hold on 14, including just one throughout. A layerwise rule minimizing full query squared length along each line-group scale gives 18 Kendall and 14 centered successes. The model output alone cannot explain these differences. [Exact path and accounting](../scales/README.md) · [Independent root and tie audit](../reviews/scale-sweep/review.md)

## 6. Scope

This answers a sharp prospective question in a candidate-probe oracle, gives a mechanism with matched counterfactuals, and states a falsifiable conditional theory. The experiments show why realistic dependence and the choice of gradient metric still matter. A practical next test would choose the proxy from the paid query and checkpoint alone, then target hard direction cases on new tasks while charging for a certificate of adequate signal and residual control. A uniform low-cost diagnostic for selection across trained models and a distributional explanation of when training creates agreement remain open.

[Repository T](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) concerns a deterministic individual score threshold. Its [affine evidence](../affine/) and the [review comment](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428) require the rounded key and raw-dot conventions to be distinguished. The probabilistic and post-scoring results here do not decide that criterion. All linked follow-up reviews are internal checks.

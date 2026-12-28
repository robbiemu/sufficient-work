# Independent checks on the exchange witness, the last open box and the finite probe bounds

The one-exchange construction has strict rankings at every stated positive real scale. The last open held singleton box admits a completion with centered cosine below $4/5$ even when the entire measured full ranking is imposed. The moving-cutoff construction needs at most 234 exact score levels for the 31-probe recall bound and 70 for the 62-probe exact-set and direction bounds. These statements concern three different observation models. The T question calls for deterministic per-candidate cutoff decisions and a count of exact evaluations saved. That question remains open under these results. [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) · [Inputs and revisions](inputs.sha256) · [Independent checker](check.py) · [Output](checks.txt)

## One changed gradient at every stated scale

Substitution of $a=1,c=-b,w=(1,0)$ gives the same hidden function $(u+v,y)$ for both signs on every input. On the specified data $u=1-v$, so the logit and logistic derivative are common to every row and the query. After dividing by that positive derivative, differentiation in the five trainable coordinates gives $(1,y,v+bz,z,z)$. The query gradient agrees in all coordinates. Only coordinate three of candidate 15 changes. On that row the two values have opposite sign and the same magnitude. Thus each candidate's full norm agrees *across the two settings*. The squared norms after division by the common squared loss factor lie in $[1,1+2415905s^2/1048576]$. Norms within a single panel vary. [Construction](../../probes/one-exchange.md)

Write $t_i$ for a candidate's last four gradient coordinates at unit scale, and $q=(0,1/2,0,0)$ for the corresponding query coordinates. Put $A_i=t_i^\top q$, $B_i=t_i^\top t_i$, and $d=s^2$. All numerators $1+A_i d$ are positive for $0<d\le1$. For each desired ordering $i,j$, divide the difference of the two squared-score cross products by $d$. This gives $a+bd+cd^2$, where

$$
a=2(A_i-A_j)+B_j-B_i,\quad
b=A_i^2-A_j^2+2(A_iB_j-A_jB_i),\quad
c=A_i^2B_j-A_j^2B_i.
$$

I checked its two endpoints and any interior minimum at $-b/(2c)$ for **every** pair in each proposed full order. Across all 2,016 pairs for either sign the minimum is $3/1048576$. All absolute head coordinates $|y_i|$ are distinct before scaling. The plus case has zero inversions and the minus case exchanges only 15 and 16. Its Kendall correlation is $1007/1008$ and the overlap is 15 of 16. The calculation includes the endpoint $d=0$ only for the divided polynomial. At $s=0$ the original scores tie and both centered updates vanish. [Exact pair checks](check.py)

Let $X$ be the centered full-space mean of rows 0 through 15 and $Y$ the mean after replacing 15 by 16, centered on the same pool. The constant coordinate cancels. The first 15 second coordinates sum to zero, the last 47 sum to $s$, and row 16 contributes $s/2$. In $16(X+3Y)$ the special row has coefficient zero. The other rows have equal coordinates outside the second coordinate, with coefficients summing to zero. This gives $X=-3Y$ at either sign and $Y_4=-s/512\ne0$ in the normalized five-dimensional coordinates. The minus setting compares $X,Y$ and has cosine $-1$. The plus setting compares $X$ with itself and has cosine $+1$. A diagnostic given only the shared observations, including all 63 coincident candidate replies, must have the same approval probability in both states. An additional probe of ID 15 distinguishes them. [Rational source replay](../../probes/cancellation.txt)

Two checks locate boundaries of that conclusion. At $s=2^{-20}$ all 64 true head cosines and all 64 true full cosines at each sign exceed $1-2^{-25}$, the binary32 midpoint immediately below one. Correct rounding of the final cosine ties every row. At $s=4$ the minus setting gives row 15 zero query dot and gives all other rows positive query dots. In the separate two-factor scaling example, the special squared length is $1+(1+t^2+t^{-2})/16$. Equality with ID 16 factors as $(t^2-t-1)(t^2+t-1)=0$. On the increasing branch it occurs at the golden ratio and ID priority keeps 15 on equality. The squared lengths at $t=1,2$ are $19/16,85/64$ and the inversion counts are zero and one. This second example supplies a cutoff-gap boundary while its special-row norm changes across the two settings. [Scaling source](../../probes/one_exchange.py) · [Scaling replay](../../probes/one_exchange.txt)

## An attaining completion for the held singleton

The archived 48 held attention singleton receipts have 42 guarantees, five adverse centers and one undecided full-observation box for $e=1/1024$. I checked that accounting against the saved rows. I independently reconstructed the undecided `openbook3-text-attention-single` case from its 15 archived upper triangles. The other 47 classifications use the existing completion audit. The checker decodes the decimals and performs nearest-even binary64 rounding with rationals at each archived summation step. The squared-norm and bank entries stay fixed. The measured update cosine is between $0.984987$ and $0.984988$. [Archived kernel](../../selection/grams/openbook3-text.json.gz) · [Archived decisions](../../selection/results/paid.json) · [Previous completion audit](../completion/review.md)

Signed-square ranking reproduces both saved top-16 lists. Candidate 62 belongs only to the proxy set, and candidate 2 only to the full set. I applied the specified integer displacement to full-bank dot columns 0 and 2, leaving the other two columns fixed. The exact squared displacements are at most $9/16$ times their allowed squared radii. All 64 singleton ranks agree with the original full ranks and every comparison is strict. An exact $LDL^\top$ factorization gives four positive pivots. Solving the triangular system for each candidate's modified bank dots gives residual squared lengths above 92,647 on all rows. A four-dimensional visible span and a residual plane suffice. [Box contract](../../span/README.md) · [Reviewed witness](../completion/box_witness.py)

Use the centered coefficients $3/4$ on winners and $-1/4$ on other rows. In the residual plane take row 62 along the positive axis and row 2 along the negative axis. The 62 common weighted lengths have total greater than 26,874 and each length is smaller than the sum of the others. Their planar sum can realize any length from zero through 26,874. For an explicit realization of the prescribed common sum, the checker gives signs for 60 common weighted segments on the axis. Rows **1 and 20** close the remaining triangle. Its required length lies between 1 and 2, strictly inside the checked triangle interval. If the required vector has magnitude $T$ and the two weighted lengths are $l_1,l_2$, the first segment's component along that vector is $(T^2+l_1^2-l_2^2)/(2T)$. Choose the two perpendicular components with opposite signs. Dividing each weighted segment by its signed common coefficient recovers the row. [Row-level check](check.py)

With $v,w$ the positive residual lengths on 62 and 2, the two residual updates along the axis are $116+(3v+w)/4$ and $116-(v+3w)/4$. They have opposite signs. Adding the projected squared norms and cross term, outward rational bounds give

$$
0.799455638\ \le\ \cos(X,Y)\ \le\ 0.799455639\ <\ 4/5.
$$

This settles the stored full-box abstention and gives **42 guaranteed and 6 admitting an adverse completion** among the 48 held singleton requests. Both selected sets are supplied. Constraints fixing the proxy block or its update moments define a smaller class, and the saved separate-block certificate passes this same request. Realizability by the original trained model is outside the full-only completion claim. [Saved positive and adverse classifications](../completion/check.txt)

The four-row example in `completion.md` requires one wording correction. With unit switched residuals $u,v$ and visible coordinates $3,3,-3,-3$, the two full centered updates are $(3,(3u-v)/4)$ and $(3,(3v-u)/4)$. For $v=-u$ their **residual midpoint** is zero and their **full midpoint** is $(3,0)$. Writing $t=u^\top v$, the cosine is $(69+5t)/(77-3t)$, increasing for $-1\le t\le1$. Its minimum is $8/10$. Replacing each visible magnitude by $299/100$ makes the opposite-residual cosine strictly smaller than $4/5$. [Example under review](../../probes/completion.md)

## Finite exact levels and adaptive probes

The shorter families retain the original game's 16 insiders, 48 outsiders, distinct latent numerical scores, fixed public head and query, and known unit candidate norms. Each full probe reveals a gradient determined by the queried ID and its own level. The tester may use arbitrary numerical values, choose the next ID adaptively, and pad an early decision to its cap with distinct IDs. The new bounds assume unit release probability on **every** perfect panel and false assurance at most $1/20$ on **each fixed** failing panel. Defined directions on perfect panels are needed for the matching direction upper rule. The conclusions address these endpoints of the coverage curve. [Original 1,064- and 76-level bounds](../../probes/finite-keys.md) · [234- and 70-level strengthening](../finite-keys/review.md)

On edge $j$ of the moving cutoff, let $\mu_{j,s}$ be the perfect panel's release mass at a split with $s$ insider probes. On the bad panel, released paths missing all marked outsiders have mass $y_s\mu_{j,s}$. Released paths missing all marked insiders have mass $x_s\mu_{j+1,s}$. Here $x_s,y_s$ are the two hypergeometric miss probabilities. Current outsider marks are independent of the entire left perfect panel, and current insider marks are independent of the entire right one. The coupled paths have identical numerical replies until their first changed ID.

Conditional on the two sorted latent lists, independent relabelings of the two strata act transitively on their assignments. The ordinary values can therefore be drawn from uniformly shuffled stacks for the requested strata. On a completed ordinary path at split $s$, independent uniformly chosen mark positions miss the two prefixes with probability $x_s y_s$. This gives intersection mass $x_sy_s z_{j,s}$ with $\sum_s z_{j,s}\le1$. Row-local gradient decoding may depend on ID throughout. The ordinary simulation takes place before mark insertion, so data-dependent splits retain their proper probabilities.

Count the insider-missing event with weight one and count the part of the outsider-missing event outside it with weight $\min(1,\eta/(x_sy_s))$, using one when the product vanishes. Writing $X_j=\sum_s x_s\mu_{j,s}$ gives

$$
R_j\ge X_{j+1}+\sum_s v_s\mu_{j,s}-\eta,
\qquad v_s=\min(y_s,\eta/x_s)
$$

with $v_s=y_s$ at $x_s=0$. The intersection charge is bounded by $\eta\sum_s z_{j,s}$. The bad-panel risk $R_j$ is averaged over generated assignments, so an average above the target implies a bad fixed panel for that policy.

* **70 levels.** At 61 probes and one mark per stratum, $y_s=1/16-x_s/3$, $\max x_s=3/16$, and $\max x_sy_s=1/384$. With $\eta=1/384$ the three inequalities weighted $1,3,9$ cancel the two interior $X_j$. Their weighted mean is at least $275/4992>1/20$. The construction uses $64+2\cdot3=70$ levels.
* **234 levels.** At 30 probes and five marks, I checked each proposed $\eta$ using nonincreasing affine *lower bounds* on $v_s$ as a function of $x_s$. For every candidate slope $m\le0$ use intercept $c=\min_s(v_s-mx_s)$. If $X_j\le U$, then $\sum_s v_s\mu_{j,s}\ge mU+c$. Taking $m=0$ and all negative slopes through pairs of split points supplies a dual certificate for each step. Assuming $R_j\le1/20$ on all 17 edges and rounding **up** at each step yields $10^6X_{18}\le-579$. This contradicts nonnegativity. The family uses $64+2\cdot5\cdot17=234$ levels. [All 18 dual bounds](checks.txt)

The next-cap clean-sample rules give risks $1683/39104$ at $9+22$ probes for recall and $1/24$ at $16+46$ for exact-set or defined-direction assurance. The alphabet sizes are sufficient. If all $64+d$ possible levels are known, an insider in the bottom 48 or an outsider above level $48+d$ individually witnesses a mismatch. With $d\le9$ at least one of ten candidates from a five-exchange failure is recognizable. At $8+22$ probes, avoiding that witness and any sampled inversion costs at most $911/20304<1/20$ in bad release probability. With $d\le1$ every exchange has a recognizable witness, which a uniform 61-of-64 sample misses with probability $3/64$. Thus the least forcing alphabet sizes under the known, distinct-score assumption lie in $[74,234]$ and $[66,70]$. Their exact values remain open. [Finite proof and boundary rules](../finite-keys/review.md)

## Binary32 realization

On the whole 234-level prefix the checker reconstructs all 14,976 ID–level gradients as 43 integer coordinates scaled by $2^{-24}$. All squared norms equal one, the head order is strict, and the true full query dot is $5\tau/4$ with query norm $5/4$. Every coordinate, doubled classifier feature and exact full cosine is binary32-representable. The two signed residual axes each balance on a whole stratum, and each row lies within $1/2000$ of its assigned axis vector in the residual block. The insider sum has visible $a$-coordinate greater than $9/100$ in both the raw and centered conventions. A single exchanged sum has residual norm at least $\sqrt2-24/2000>7/5$. Its visible norm is below $48/100$. Cauchy–Schwarz in the two blocks gives absolute cosine below $(24/2000)/(9/100)+(48/100)/(7/5)=10/21<4/5$. This covers every single exchange used for the direction lower bounds. [Decoder](../../probes/finite-keys.md) · [Exact row checks](check.py)

Using the supplied unit norms, even the binary32 dot and division can return $\tau$ exactly. The product $3a_i/4$, its sum with $b_i$, and the quotient by $5/4$ are all representable. Recomputing candidate norms changes the question. With individually rounded binary32 products and additions in displayed coordinate order and the normalization used in the prior checker, finite-family **ID 1** at level 1 returns $2^{-22}+2^{-45}$ while **ID 6** at that same level returns $2^{-22}$. Reversing only the square-add order also gives ID 1 the exact key. I checked these operations by rational nearest-even rounding, including the square-root midpoint. A named floating-point scorer therefore needs its own check of its returned levels and ranking. This example alone establishes a word difference. [Specified scorer](../finite-keys/check.py) · [Independent numeric check](checks.txt)

The single-network twin keeps its dataset fixed as two parameters change. The finite family encodes the individual level in hidden input features, and grants the tester access to one such row per full probe. Supplying the hidden table upfront changes that observation model. First-acquisition costs need separate measurement. A follow-up that bears on T would charge the pre-score observations and exhibit deterministic individual cutoff decisions under those observations. [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

## Reproduce

Run from the repository root with Python 3.11 and enabled assertions. The independent checker uses only the standard library. Both original exchange scripts reproduced their archived output byte for byte under Python 3.11.15.

~~~sh
set -e -o pipefail
bundle=artifacts/tc-followup/reviews/exchange
probes=artifacts/tc-followup/probes
shasum -a 256 -c "$bundle/inputs.sha256"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$probes/cancellation.py" | cmp - "$probes/cancellation.txt"
python3.11 -B "$probes/one_exchange.py" | cmp - "$probes/one_exchange.txt"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/checks.txt"
~~~

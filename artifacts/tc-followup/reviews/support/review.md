# Internal check of the fixed-selection support bound

26 December 2026, 01:58 UTC. This is a retrospective code and mathematics check. The [pinned claim](../../probes/support.md) and [input digests](inputs.sha256) define the scope. The [archived decisions](../../selection/results/paid.json) and [earlier audit](../completion/review.md) identify two deliberate stress cases before the arithmetic check here. I selected the OpenBook text-loss attention requests for panel 3 with the singleton query (one full-box abstention) and panel 7 with the average query (one adverse measured cosine). I checked the extra uncertain-visible contract on those two cases using the difference of the reported full and visible centers for trial proposals and scalar 1. I priced both penalties at tolerance $1/1024$ using individual row square roots rounded up on a $2^{-64}$ grid. The two chosen cases provide no coverage estimate.

**Finding.** The support inequality holds for the three stated observation contracts. The [paid replay](../../selection/paid.py) uses the first two and supplies exact rational visible moments. A direct call with floating visible moments can issue a false guarantee at the pinned [implementation](../../probes/screen.py). The failure has a [standalone reproduction](objection.py). This is an internal Codex check. It carries no outside-author review status.

## Scaling and the two penalties

Write $c,d$ for the supplied weights, $s=ac+bd$ and $z=c-d$. Each weight is $3/4$ on winners and $-1/4$ elsewhere. Thus $x=Gc$ and $y=Gd$ are 16 times the centered means. Their Gram is 256 times the Gram of the means. The integer contraction in `paid.moments` uses $4c,4d$ and divides by 16 times the matrix denominator, giving the required scale. For $A=a+b$, the identities $a^2-K=-A\rho\lambda$, $b^2-K=-A\rho/\lambda$, $ab+K=A$ give the displayed margin. The prescribed interval makes $A>0$. A positive lower bound excludes a zero update and implies the strict cosine inequality by AM–GM.

An independent way to check the signs is to write $D=J-L$ as a positive semidefinite matrix. Let $r_i=\binom{e_i}{-w_i}$, $v=\binom{s}{-u}$ and $q=\sum_i z_i r_i=\binom{z}{-t}$. Then

$$
D=vv^\top+K\left(\sum_{i\in R}\mu_i r_i r_i^\top-qq^\top\right).
$$

The parenthesis is positive semidefinite by Cauchy–Schwarz because $\sum_{i\in R}z_i^2/\mu_i\le1$. The code uses a minimum trial length of $2^{-36}$ and rounds the total divided by each length upward. This enforces the constraint, including zero residuals. Empty switch sets give $q=0$. The candidate off-diagonals of $L=J-D$ vanish. For any feasible full and visible pair the gap satisfies

$$
\langle J,F\rangle - \langle L,F\rangle - \langle D,P\rangle
=\langle D,F-P\rangle\ge0.
$$

Thus the center is $\langle L,\widehat F\rangle+\langle D,\widehat P\rangle$. Deduct two penalties, one for $L$ on the observed full entries and one for $D$ on the visible entries. For symmetric coefficients $W$ and absolute radii $b$ each penalty is $\sum_i|W_{ii}|b_{ii}+2\sum_{i<j}|W_{ij}|b_{ij}$. Equal symmetric copies move together. The code doubles the candidate–query contributions and sums both orders of the query pairs. Its diagonal query radii can round outward. The [check](check.py) constructs $D$ by rank-one additions, then moves each unique observed entry to an adverse endpoint. These endpoints price a box and need no joint PSD realization. Exact corner values matched the rational support at the tested scalar proposals.

There are 330 distinct full slots, comprising 64 row norms, 256 dots and 10 query entries. A dense visible symmetric table has 2,346 slots. One can compute the center from the two sets of 330 observations and three visible update moments per supplied pair. This requires contractions of the **same reported visible table** and valid underlying error bounds, or a separate error charge for the tested linear combinations. For a geometric visible error model, the candidate off-diagonal part of the visible penalty has a short formula. Group rows by $(c_i,d_i)$. Write $r_i'$ for an upper bound on $\sqrt{\widehat P_{ii}}$, $R_g=\sum_{i\in g}r_i'$ and $N_g=\sum_{i\in g}(r_i')^2$. Sum over ordered groups,

$$
e\sum_{g,h}|s_gs_h-Kz_gz_h|(R_gR_h-\mathbf 1_{g=h}N_g).
$$

The check matches this to the direct doubled upper triangle and charges diagonals and query entries separately. Any error in forming the contracted centers also needs a bound. Arbitrary trial choices preserve the inequality. Certifying a list of winners still requires separate evidence.

## Two accounting failures

Fix the first set as rows 0 through 15 and the second as 1 through 16. Use $\lambda=1$, $e=1/1024$ and four orthonormal queries perpendicular to all candidates. Only rows 0 and 16 switch. Their trial weights are both 2 in each example. These are fixed-set tests.

1. Give every row visible value 64 in one common direction and increase row 1 to 68. Both visible updates equal 3. Take the observed full candidate Gram equal to the visible Gram. Pricing the zero difference as a separately measured remainder gives $36/25$. The full observations allow hidden components $2,-2$ on the switches since $e\cdot64^2=4$. The updates become $(3,2),(3,-2)$ with cosine $5/13$. Even with the visible block exact, the full-scale penalty is $144/25$, giving the exact adverse margin $-108/25$.
2. Give common rows 1 and 2 a visible Gram with unit diagonal and off-diagonal $-1+2e$. Other visible rows vanish. Add opposite hidden components of length $1/256$ on the switches to obtain the reported full Gram. Replace the two-row visible block by $(1-e)\bigl(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\bigr)$ in both Grams. These changes fit both boxes and give opposite updates of cosine $-1$. The visible penalty is $9e/25$. Charging the off-diagonal once gives a false positive lower bound $27639/419430400$. Charging it twice gives $-369/16777216$.

## Direct-call precision failure

With the same two lists, zero hidden candidates and query Gram $I_4$, pass the visible triple `(141.0, 141.0, 112.8)` to `Gram.decide`. Treat these numbers at their represented values. They define a positive definite Gram for two updates $X,Y$. Place $(3X+Y)/2$ and $(X+3Y)/2$ on rows 0 and 16, with other visible candidates zero. Their weighted sums are exactly $X,Y$. The cosine is $4/5-1/49609964645253120$. The direct call retains floating arithmetic in the visible contribution and returns a positive bound near $1.42\times10^{-14}$. Converting the triple to fractions first gives $-1/439804651110400$ and an adverse decision. [Transcript](objection.txt)

The saved caller already uses fractions. Direct callers should supply exact rational moments and scalar trials. A defensive API could convert or validate these on entry. This reproduction checks the pinned failure and the exact-input path. It changes no implementation.

## Archived checks and costs

The [arithmetic transcript](check.txt) reconciles the good counts and both box classifications in all eight summary groups of the saved 256 rows. The [attention split](../../plans/attention.md) has 48 held comparisons per query, from 24 panels at two losses. For the singleton, 48 measured cosines reach the target, 42 full-only boxes pass and 48 exact-visible plus separately measured remainder boxes pass. For the average the respective counts are 47, 44 and 47. The held readout alone has six measured singleton successes and one average success. Its corresponding box approvals are one and zero under both contracts.

For the two selected requests I ran the original positive-definiteness checks on full, visible and remainder tables. The integer congruence produces a strictly diagonally dominant matrix with positive diagonal. This proves positive definiteness and forces the square change of basis to be invertible. Exact signed-square keys recover the supplied winner lists. The stored full sum and the exact sum of the two separately rounded components differ. Both agree on winners and threshold signs. The component sum, together with the visible center, supplies a feasible witness inside the full and visible boxes. I compared the saved core and split decisions to the source on these requests only.

| OpenBook text attention | Archived core | Archived split | Full penalty | Visible penalty | Joint lower bound |
| --- | --- | --- | ---: | ---: | ---: |
| Panel 3 singleton | Unknown | Guaranteed | 30,070.143 | 145,893.643 | 5,836,496.978 |
| Panel 7 average | Adverse | Adverse | 26,891.312 | 149,669.745 | −2,057,287.299 |

The final three columns use the additional full-plus-visible contract, with rounded values on the 16-fold update scale. Signs were checked in rationals. For panel 3, retaining the visible information resolves the full-only abstention. For panel 7 the witness itself fails the target. A negative bound by itself would leave the answer open.

The [saved clock](../../selection/results/paid-clock.json) records 11.508178 seconds. The full support setup and requests account for 1.888739, the block setup, moments and requests 2.297000, the earlier diagnostics 1.653891, reads 0.357168 and the positive-definiteness checks 4.946633. The remaining 0.364747 includes unitemized work. The full setup is shared across proxies. Each proxy requires its own remainder and visible moments. The total ends before serialization. The acquisition, new two-penalty calculation and comparison to a direct end-to-end baseline have no timings here.

## Scope and replay

This checks a sufficient condition for centered updates of two **supplied** selections. The [local account of LESSER §6](../../../tc-overnight/reviews/rank/review.md) asks for prospective predictions. The data here already include full ranking keys and chosen winners. The [held design](../../plans/heldout.md) treats those inputs as paid. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) requires individual cutoff certificates, exact treatment of ambiguous cases and a savings count. None follows here. A next question is how often a paid partial ranking leaves sufficiently few possible winner lists for a simultaneous direction check, after charging all remaining score evaluations. No training, full replay, envelope calibration, external paper verification or wall-clock comparison was performed.

Run from the repository root with Python 3.11 and NumPy 2.3.5 available on the import path. On the coordination host I used Python 3.11.15 and added the cached NumPy directory shown below.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/support
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/objection.py" | cmp - "$d/objection.txt"
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV" \
    python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

# Projecting centered updates on the four archived query gradients

On 2,040 distinct old subject and selection pairs, the projected-sum and residual-difference test conditionally approves **789**. Combining it with the earlier anchor screens approves **815**. The archive supplies update comparisons for **54** of the 789 approvals and **59** of the 815. Every one of those measured approvals meets the centered cosine target of 0.8.

The diagnostic, its uncertainty contract and the four headline counts come from the supplied technical transcription of the [draft PR #22 review comment](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428). Its lines 113–142 have SHA-256 `7357e760b1a2970405928b4841ded4b4cebba0d89e5855c68d167cc8abb8c1eb`. This implementation reconstructs the test from that description and the inputs at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The comment provides aggregate counts. The [replay](replay.json) also records the per-subject counts and a digest of every decision.

## Which requests pass

Each of 26 archived subjects has 64 candidates. A request moves along one of four closed rays from the equal mixture of four queries to a single query. In each of head and full parameter space, each query dot is divided by the binary64 square root of its recorded candidate squared norm in binary64. These keys are then interpolated exactly. The lower row ID wins at equality. The replay processes the exact crossing and the open interval immediately after it separately. The 104 rays yield 2,183 membership runs, including isolated tie states. Pairs of top-16 sets are deduplicated within subject. The target compares the two means in full parameter space after subtracting the pool mean. [Archived path definition](../../tc-overnight/t/theory/query-paths.md) · [Earlier direction screens](../../tc-overnight/reports/directions.md)

| Rule | Approved | Abstained |
| --- | ---: | ---: |
| Earlier screens with center anchors | 200 | 1,840 |
| Best single query and raw row lengths | 581 | 1,459 |
| Four-query span and raw row lengths | 679 | 1,361 |
| Four-query span and residual bound | 789 | 1,251 |
| Earlier screens or span with residuals | 815 | 1,225 |

The span test adds 615 pairs to the old approvals. In 565 of those pairs the head and full winners differ. In 50 they coincide. The earlier screens approve 26 pairs missed by the span test. All 70 equal-set pairs in the archived domain pass the span test, which also certifies that their centered updates are nonzero. The 25 passing old centers are included in the 200.

| Closed radius on all four rays | Old | Span with residuals | Either |
| --- | ---: | ---: | ---: |
| 0 | 25 | 20 | 25 |
| 1/4096 | 25 | 20 | 25 |
| 1/1024 | 25 | 20 | 25 |
| 1/256 | 24 | 20 | 24 |
| 1/64 | 21 | 20 | 21 |
| 1/16 | 12 | 14 | 14 |
| 1/4 | 2 | 2 | 3 |
| 1 | 0 | 0 | 0 |

The first endpoint passes the span test on 20 of 26 subjects and the earlier screens on six. All 26 endpoint directions have a stored comparison and meet the target. At the center all 20 span approvals pass the measured target. The center of `computer_security` has measured cosine 0.642831 and both methods abstain. [Archived center and endpoint experiment](../../tc-overnight/reports/four.md)

## The numerical guarantee

Write $g_i$ for the true candidate gradients and $Q$ for the matrix of four true query columns. The recorded squared lengths are $n_i$, the full candidate–query dots are the rows $d_i$ of $D$, and $H$ is the symmetrized recorded query Gram. With $e=1/1024$, assume the absolute errors are at most $e n_i$, $E_{ij}=e\sqrt{n_iH_{jj}}$ and $J_{jk}=e\sqrt{H_{jj}H_{kk}}$, respectively. The guarantee concerns the supplied selections under these assumptions.

For head and full sets $S,F$ of equal size $k$, set $s_i=1_{i\in S}/k-1/64$, $f_i=1_{i\in F}/k-1/64$, $b=s+f$ and $z=s-f$. Then $x=\sum_i s_i g_i$ and $y=\sum_i f_i g_i$. If $\|x+y\|^2>9\|x-y\|^2$, expansion gives $x^\top y>2(\|x\|^2+\|y\|^2)/5$. Both updates are nonzero and their cosine exceeds $4/5$.

For a proposed query combination $t$, let $B(t,c)=\sum_{ij}|c_i t_j|E_{ij}$ and $G(t)=\sum_{jk}|t_jt_k|J_{jk}$. Cauchy–Schwarz gives the following lower bound on $\|x+y\|^2$ whenever the displayed denominator is positive.

$$
L(t)=\frac{\max(0,|t^\top D^\top b|-B(t,b))^2}{t^\top Ht+G(t)}.
$$

The single-query screen takes the best coordinate direction. The span screen also tries $t=\sum_i b_i w_i$, with $w_i$ a fit of row $i$ to the query span on a principal basis. The fits use dyadic rounding. Every proposed direction is evaluated with exact rational arithmetic. Multiple proposals can only raise the certified lower bound.

The raw upper bound on $\|x-y\|^2$ is $(\sum_i |z_i|\sqrt{(1+e)n_i})^2$. For the residual test, form upper bounds $u_i$ for $\|g_i-Qw_i\|$ by taking the upward square root of

$$
(1+e)n_i-2w_i^\top d_i+w_i^\top H w_i
 +2\sum_j |w_{ij}|E_{ij}+G(w_i).
$$

For $w=\sum_i z_i w_i$, expanding the squared norm of $x-y-Qw$ and applying the triangle inequality gives a second upper bound on $\|x-y\|^2$,

$$
U=(\sum_i |z_i| u_i)^2+2w^\top D^\top z-w^\top H w+2B(w,z)+G(w).
$$

Only rows in the symmetric difference enter this expression. The test compares its best sum lower bound with nine times the smaller of the raw and residual upper bounds. It uses a strict comparison. All square roots of uncertainty radii and residual upper bounds are rounded outward with integer square roots. The proof permits any fits, including rounded fits and singular query Grams. [Related sum-and-difference inequality](../../tc-overnight/t/theory/normalized-direction.md) · [Implementation](diagnostic.py)

**Worked boundary.** Give 16 rows the gradient $(c,1)$, 16 the gradient $(c,-1)$ and the other 32 the gradient $(-c,0)$. Choose the first two groups and observe both coordinates without error. The pool mean is zero. The sum has length $2c$ and the difference has length 2. The raw triangle bound on the difference is $2\sqrt{c^2+1}$. The residual test recovers the exact difference. At $c=3$ the cosine is exactly $4/5$ and the strict test abstains. At $c=4$ it approves a cosine of $15/17$ while the raw screen abstains. The [fixtures](fixtures.py) also check all four numerical bounds against exact vectors on 180 requests with perturbed norms, dots and Grams.

## Feasibility and numerical evidence

The replay exhibits a simultaneous witness on every subject. It takes the query Gram to be $H'=H+e\,\mathrm{diag}(H)$, keeps the dots $d_i$ and sets each true row squared length to $(1+e)n_i$. It solves on a principal basis, verifies the dot equations exactly and checks that each remaining squared length is nonnegative. These residuals can be placed orthogonally to the query span.

The union also requires true centered anchor squared lengths within $e$ times their respective recorded values $X,Y$, and an anchor cross term within $e(X+Y)/2$ of its recorded value. Subtract the projected anchor moments from a target anchor Gram in this box. The remaining two-vector Gram is positive semidefinite. Denote two planar vectors realizing it by $a,b$. A collection of planar segments of lengths $r_i$ can realize every length from $\max(0,2\max_i r_i-\sum_i r_i)$ to $\sum_i r_i$. The first polygon check places the signed residuals in $S\mathbin{\triangle}F$ to give difference $k(a-b)$. Their contribution to the residual midpoint has length at most $|1/(2k)-1/64|\sum_{i\in S\mathbin{\triangle}F}r_i$. The common rows, weighted by their centered coefficients, have inner polygon radius zero and enough outer radius for this bound plus $\|(a+b)/2\|$. They can supply the required translation, giving both anchors simultaneously. The checker uses lower and upper square-root bounds for each side in the direction required to prove existence. This argument uses at most two dimensions beyond the query span. [Witness code](replay.py)

Existence establishes consistency of the observation class. The actual gradient kernel's error envelope remains unverified. At zero tolerance subject 14 supplies an explicit obstruction. Its row 2 and query 2 have identical squared lengths and mutual dot, which forces the vectors to coincide. Their recorded dots with query 0 differ by exactly $2^{-40}$. IDs here are zero-based. [Fixture](fixtures.py) · [Earlier consistency audit](../../tc-overnight/reports/four.md)

## Additional retrospective checks

The two named comparisons, center and first endpoint, give 51 distinct subject and set pairs because one repeats. The archived $8\times8$ Gram also contains products among the other acquired means. Matching *each* winning set to a stored mean gives 15 additional comparable pairs. An exact linear solve on the eight membership indicators checks all remaining pairs for reconstruction from the stored means. It recovers the same 66 comparisons. [Audit code](audits.py) · [Definitions of the stored selections](../../tc-overnight/t/four_logic.py)

| Available comparisons | Distinct pairs | Below 0.8 | Span approvals checked | Union approvals checked |
| --- | ---: | ---: | ---: | ---: |
| Named center and first endpoint | 51 | 1 | 39 | 44 |
| Any two stored means, including the above | 66 | 1 | 54 | 59 |
| Both means in the span of all eight archived means | 66 | 1 | 54 | 59 |

There are **735 unmeasured span approvals** and **756 unmeasured union approvals** with respect to these archived means. The additional comparisons reuse a single acquisition. Empirical accuracy on the remaining pairs and population rejection performance remain open.

The singleton query repeats the first query of the batch of four. All 1,664 recorded full-dot differences fall within one $e\sqrt{n_iH_{00}}$ allowance. The largest normalized difference is $1.5637851\times10^{-5}$ on subject 5, row 49. All 26 repeated squared query lengths differ by at most $eH_{00}$, with largest relative gap $3.2534196\times10^{-5}$ on subject 1. The exact maxima are in the replay. This comparison covers one repeated query per subject and supplies no independent reference gradient. Checking the other dots, row norms and cross terms requires a reference computation. [Acquisition of the repeated query](../../tc-overnight/t/night_four.py)

## Reuse and cost

The public API uses only Python's standard library. Call it with full-gradient observations and zero-based winner IDs. Both selections must have the same size, strictly between 0 and 64. The no-anchor test returns three booleans.

```python
from fractions import Fraction
from diagnostic import prepare

panel = prepare(dots, squared_norms, gram, tolerance=Fraction(1, 1024))
decision = panel.check(head_winners, full_winners)
# decision keys are single_raw, span_raw and span_residual
bounds = panel.check(head_winners, full_winners, with_bounds=True)["squared_bounds"]
```

`panel.feasible` reports success of the diagonal-lift construction. If it fails to produce a witness, the panel abstains and the optional bounds are `None`. A fixture exhibits a feasible box that this construction misses. Otherwise the optional bounds are exact fractions for the squared sum and difference of the two centered means. Floating inputs are interpreted at their represented values.

Setup consumes 64 squared lengths, 256 candidate–query dots and a $4\times4$ query Gram. For $N$ rows and $d$ queries the arithmetic work is $O(d^3+Nd^2)$ in setup and $O(Nd+d^2)$ per supplied pair, apart from the cost of integer arithmetic at the required precision. The old replay prepares 26 panels and screens 2,040 pairs once each. An abstention needs a fresh update comparison if the requester needs a direction answer. The full-ranking baseline can reuse the same keys. The archived receipts charge 4,942.692 seconds of primary dependency and 4,919.435 seconds of supplementary work, plus 75.299 seconds of supplementary setup. The supplementary acquisition reread 115,158,810,624 factor bytes. Those charges include controls and mean construction. This replay used the numerical receipts. End-to-end time savings and first-request savings remain unmeasured. [Cost breakdown](../../tc-overnight/reports/four.json)

## Reproduction

Run from the repository root with Python 3.11 and assertions enabled.

```sh
set -e -o pipefail
s=artifacts/tc-followup/span
shasum -a 256 -c "$s/inputs.sha256"
(cd "$s" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$s/fixtures.py" | cmp - "$s/fixtures.txt"
python3.11 -B "$s/replay.py" | cmp - "$s/replay.json"
```

The older rules are evaluated by the [archived independent edit checker](../../tc-overnight/reviews/edit-data/check.py). The new ray enumeration verifies positive query norms along every ray and compares each subject's domain size, each closed-radius domain and both endpoint selections against the old receipts. The digest over all decisions is `357e8cfcfd913e81ea43dd4eea423ab312eb9d9426135748142ec94f79132630`. Each ASCII line contains four fields separated by spaces and ends with a newline. The fields are the two-digit subject index, the head and full winner masks as 16-digit lowercase hexadecimal integers, and five consecutive decision bits in the order single/raw, span/raw, span/residual, old, union. Lines are sorted by subject, head mask and full mask.

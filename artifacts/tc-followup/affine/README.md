# Which strict gradient cut was indexed?

**The two score definitions agree at every binary32 parameter on these
104 paths, when interpolation is exact.** They differ at 3,079 binary64
path/parameter pairs. Each definition admits its own exact six-probe index
here. Direct scoring won every single-use timing comparison. A numerical
cache had the lowest total cost on repeated requests.

The [review posted by robbiemu and attributed to ChatGPT 6.3 Pro](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428)
provided the distinction, initial counts, two witnesses, and sparse index.
This retrospective follow-up rechecks them from the saved inputs and adds
the parameter census, guards, controls and costs. See the [plan](plan.md),
[witness checks](controls.md) and [denominator follow-up](farey-plan.md).
The original [cutoff](../../tc-overnight/reports/cutoff.md) and
[simplex](../../tc-overnight/reports/simplex.md) runs stand as recorded.

## Which answers differ?

Take four stored full-gradient dots $d_j$ for one ID, excluding the singleton
control. Let $z$ be the positive binary64 square root of its saved squared
norm, and $p_j$ the binary64 result of dividing $d_j$ by $z$. The **normalized**
decision tests $\sum w_jp_j>0$. The **raw** decision tests $\sum w_jd_j>0$.
Both sums are exact. Dividing a completed dot mixture by a positive length
preserves sign. Rounding each quotient before summation can move the zero.
The [checks](checks.py) verify the round-to-nearest cells with rational
midpoints and the stored query norm along each ray.

On each path $w=(1-t)\mathbf1/4+t e_j$, $0\le t\le1$, all 2,402 switching
rows across the panel changed root between definitions. Root locations can
coincide within a bank. The [replay](audit.py) tests the six implementations
against direct endpoint interpolation **within** each definition, agreeing
on all 39,539 distinct path/parameter requests in the union of the tests.

| Subset, overlapping across rows | Requests | Different masks | Different bits |
|---|---:|---:|---:|
| Center and pure endpoints counted per path | 208 | 0 | 0 |
| Original grid including endpoints | 26,728 | 0 | 0 |
| Normalized roots | 2,304 | 1,165 | 1,165 |
| Raw roots | 2,304 | 1,139 | 1,237 |
| Original normalized open-cell midpoints | 2,408 | 0 | 0 |
| Original grid, normalized roots and midpoints | 31,440 | 1,165 | 1,165 |
| Open-cell midpoints after combining both root sets | 4,712 | 2,304 | 2,402 |
| Grid, combined roots and combined midpoints | 36,048 | 4,608 | 4,804 |

The original differences span 99 paths, all at normalized roots. At
$t=1888660894898697007/1902742880686461107$ on professional_psychology,
ray 0, ID 35, the normalized score is zero and the raw score is
$15910864331541945/4184175843965532408084969816064>0$. Indices start at zero.
Every path has a differing open interval. Across the 104 paths the mean
length of the disagreement set is approximately $4.532\times10^{-16}$.
The [transcript](audit.json) gives the sum bounded in units of $2^{-112}$,
rounding each exact path total outwards. Deliberate root tests, counts of
representable parameters and lengths say nothing about deployment frequencies.

### Simple schedules with exact agreement

Affine signs are constant between successive roots of either bank. Treat
each root separately. On each differing open interval $(l,h)$ count the
binary64 numbers strictly between its ends using the ordered positive bit
patterns of the first and last such numbers. Neighbor checks certify the
bounds. This gives 3,079 parameters in 968 open cells across 101 paths,
and zero representable disagreement roots. This concerns values of $t$,
with no floating-point interpolation error.

For a dyadic grid with denominator $D=2^k$, check
$(\lfloor Dl\rfloor+1)/D<h$ and test singletons separately. The first
disagreement is at $k=45$. At $t=21685473444501/2^{45}$ on public_relations,
ray 0, ID 12, the normalized answer is positive and the raw answer negative.
The first root of either bank exceeds $2^{-13}$. Below it, the center masks
agree. Every binary32 parameter at or above $2^{-13}$ in the unit interval is
a multiple of $2^{-36}$ by its 24-bit precision. This proves the binary32 claim.

For an arbitrary rational $t$, **a reduced denominator below 6,791,738
suffices**. Equality can fail on clinical_knowledge, ray 3, ID 57, at
$4025267/6791738$, again normalized positive and raw negative. The
[second replay](farey.py) reconstructs each differing cell. On an open
cell it finds $a/b\le l<h\le c/d$ with $bc-ad=1$ whose mediant lies strictly
inside. Every interior $p/q$ has
$q=b(cq-dp)+d(bp-aq)\ge b+d$. The mediant attains that denominator.
Starting from $0/1,1/1$, replacing one bound by the mediant whenever it
falls on or outside the cell preserves the determinant. The code jumps
over consecutive steps on the same side. Termination follows since any
fixed interior rational bounds the increasing sum of denominators. Reduced
root denominators complete the comparison. See the [witness and per-path
minima](farey.json). These thresholds depend on the pinned inputs.

## What the smaller index certifies

Store the initial mask and sort just the $m$ IDs whose endpoint decisions
differ. Equal endpoint answers certify a constant sign decision throughout.
The bit “changed since zero” becomes true **at** a falling root and **after**
a rising root. Order falling first at ties. Changed bits then form a prefix.
For $1-2t,2t-1,0$ the initial mask is 1 and the ordered IDs are 0, 1. At
$t=1/2$ only ID 0 has changed, so toggling it returns mask 0. Reversing these
IDs breaks the prefix. The same rule handles a rise from zero at the start
and a fall to zero at the end.

Binary search halves the $m+1$ possible lengths up to rounding, using at
most $\lceil\log_2(m+1)\rceil$ exact source scores. Toggling the prefix costs
up to $m$ ID visits. The [implementation](affine.py) checks membership,
uniqueness, initial signs, root order and tie priority during setup. The
largest list here has 56 IDs, saving at least 58 of 64 scores per request.
The synthetic all-switch case still requires up to seven. This addresses
[T](../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) conditionally
on an acquired, frozen bank and a strict affine cut. A new checkpoint, a
non-affine decision or a new metric requires fresh justification.

Both banks happened to have the same verified packet on each path. Never
assume that. For example two rows with raw endpoint pairs
$(-x,y),(-y,y)$, $y=1.75$, $x$ the next binary64 above $y$, and length
$1.5$ have raw switch order 1, 0. The rounded positive magnitudes coincide,
so normalized ID order is 0, 1. The [control](audit.py) catches the invalid
reuse and also tests endpoint zeros, mixed ties, damaged packets and constants.

### A row-level margin guard

When a normalized score is available and a raw bit is required, first check
$2^{53}|d_j-zp_j|\le z|p_j|$ exactly on every acquired anchor. All 6,656
full anchors pass. Set $M=\max_j|p_j|$. For any convex weights, the triangle
inequality bounds the distance from $\sum w_jp_j$ to $\sum w_jd_j/z$ by
$M2^{-53}$. Return positive strictly above this margin, false at or below its
negative, and read the raw row otherwise. An unverified row always needs
fallback. Use the **raw** packet. Correct replies along its search path give
the same probes by induction.

The replay checked the guard along each actual raw search transcript.
The grid needed 117,494 normalized probes and zero raw fallbacks. The
36,048-request refinement needed 162,606 normalized probes plus 6,966 raw
fallbacks on 6,912 requests. Charge both banks, the anchor checks, one
bound per row and the margin comparisons. This separate control was untimed.
If raw scores cost the same, direct raw probes avoid this extra work.

## Costs after acquisition

The following counts apply to either convention. Setup reads include
verification and repeated rows. A grid pass returns 26,728 full masks.
The sparse search saves 1,593,098 source evaluations against direct and
43,046 against the all-row search, with 366,725 prefix ID toggles.

| Method | Setup row reads | Grid source scores | Grid cached threshold comparisons |
|---|---:|---:|---:|
| Direct | 0 | 1,710,592 | 0 |
| Per-row thresholds | 6,656 | 0 | 1,710,592 |
| Endpoint trits | 13,312 | 617,314 | 0 |
| All-row search | 26,624 | 160,540 | 0 |
| Sparse | 22,370 | 117,494 | 0 |
| Numerical mask cache | 29,026 | 0 | 117,494 |

The sparse payload is $64+6m$ bits per path, 21,068 total, or 21,796 with
seven-bit list lengths. Sharing one center per subject would reduce the
framed total to 16,804. The timed implementation kept separate paths. The
numerical cache uses 160,384 mask bits plus 269,319 normalized or 267,868
raw threshold bits under the [original field accounting](../../tc-overnight/t/cut_cached.py).
These logical counts omit the source table, object overhead and addressing.

The [timings](timing-summary.json) below are pooled milliseconds over
312 fresh setups per convention. Each cell gives **normalized / raw**.
Grid totals omit the one half request before the grid. The ratio is the
median paired setup-plus-grid time divided by its corresponding direct
time, computed per pair before taking the median. Break-even is the first
strict win assuming the same pooled mean cost per future request.

| Method | Setup + one | Setup + 257 | Median paired ratio | Break-even |
|---|---:|---:|---:|---:|
| Direct | 1.746 / 1.779 | 322.030 / 323.446 | 1 / 1 | — |
| Per-row thresholds | 13.453 / 13.165 | 284.791 / 284.164 | .886 / .880 | 63 / 60 |
| Endpoint trits | 7.218 / 7.264 | 122.341 / 123.726 | .332 / .338 | 9 / 9 |
| All-row search | 79.557 / 79.182 | 233.944 / 234.128 | .735 / .734 | 122 / 121 |
| Sparse | 16.525 / 16.302 | 99.909 / 100.179 | .302 / .299 | 18 / 17 |
| Numerical mask cache | 21.052 / 20.909 | 50.896 / 50.552 | .153 / .149 | 19 / 19 |

Common coefficient preparation took 2.619 / 2.186 ms once. All methods
reuse the [paid features](../../tc-overnight/reports/four.md). These Python
timings on one shared host give no end-to-end training or selection result.

## The last uncertain quarter-radius prefix

On international_law, the reviewer's $(142,170,291,153)/756$ has minimum
weight above $3/16$. Both normalized orders are strict. The [original draw](../../tc-overnight/plans/query-draws.json)
gives **184 disagreements on 56 IDs against a limit of 183**. The same
weights give 208 against 258 at 60 and 223 against 504 at 64. The witness
refutes uniform approval at 56. It leaves the later approval and the full
Kendall classification intact. The earlier depth-44 stop remains unknown
as a run. These counts establish no maximum or new risk bound.

For a pair with coefficient difference vector $v$, a zero-sum weight change
of total variation $\epsilon$ changes its score gap by at most
$\epsilon(\max v-\min v)$. Check all nonconstant pairs in both orders and
the smallest slack above $3/16$. The [transcript](simplex.json) supplies a
strict radius about $5.318\times10^{-6}$ that preserves all comparisons
and feasibility. The [replay](checks.py) also checks positive definiteness
of both symmetrized query Grams and replays the original successful 60 and
64 trees. At each closed leaf, drop only pairs whose priorities agree and
are fixed in both modes at all vertices. Affinity preserves that priority
throughout the cell. The largest remaining counts were 258 over 545 leaves
and 504 over 34 leaves.

## Reproduce

Base revision 8e0069e1566e73d77940a5c363b619a09b0ceaa7. OpenAI Codex
implemented the follow-up and checks in Python 3.11.15 using the standard
library and the pinned prior builders. Run inside this directory.

    shasum -a 256 -c SHA256SUMS
    shasum -a 256 -c inputs.sha256
    python3.11 -B checks.py | diff -u simplex.json -
    python3.11 -B audit.py | diff -u audit.json -
    python3.11 -B farey.py | diff -u farey.json -
    python3.11 -B bench.py | diff -u timing-summary.json -

The [receipt](times.json) groups panel, convention, bank digest, preparation
nanoseconds and 12 round-major ray blocks. Each method entry stores name,
setup, half and grid nanoseconds, half mask and SHA-256 of grid masks in
order, eight little-endian bytes each. Verification checks all 3,744 timed
results against endpoint interpolation without retiming. For fresh clocks
run [bench.py](bench.py) with the --measure flag and retain stdout separately.
A useful next check is how often both banks share a packet after changing
the candidate pool or validation endpoints.

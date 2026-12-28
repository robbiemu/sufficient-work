# Certifying gradient signs for all labels near one feature vector

[Question T](../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks when a cheap summary decides a gradient cutoff and how many exact evaluations it saves. Here the score is a dot product of two softmax-head gradients and the cutoff is zero. Two inequalities computed **before the candidates arrive** suffice to classify every label throughout a checkable neighborhood. In one family they hold for every choice of the exceptional class IDs, even though the largest class probability tends to zero. The family also gives a lower bound on the bits needed to avoid all candidate head reads.

This is a conditional result in a specified work model. It gives no estimate of how often trained heads satisfy the conditions.

## The decision

Freeze a linear head with $C\ge3$ rows $w_i^\top$ of width $d$. All inputs are finite rationals. Use one scored position, adding a constant feature when the bias is trained. For candidate $(x,y)$ and validation example $(v,t)$, let $p=\operatorname{softmax}(Wx)$ and $q=\operatorname{softmax}(Wv)$. Accept exactly when

$$
S=H(p-e_y)^\top(q-e_t)>0,\qquad H=x^\top v.
$$

This is the [factorized head score](../records/46d671dc-b29e-4546-b9c5-48de2f816e4b.md). Both paths start from available features and labels. Neither needs a materialized gradient. A zero $H$ rejects. For $y=t$ the decision is $H>0$, since the two residuals have matching nonzero signs in every coordinate.

Choose a common anchor feature $c$ in advance. Its logits $a_i=w_i^\top c$ and the validation logits $b_i=w_i^\top v$ define

$$
P_i=e^{a_i},\quad R_i=e^{b_i},\quad T=\sum_{j\ne t}R_j,\qquad
r_t=-T,\quad r_i=R_i\ (i\ne t).
$$

Store the coordinate ranges $D_j=\max_i w_{ij}-\min_i w_{ij}$.
A candidate is inside the neighborhood when

$$
\Delta(x)=\sum_{j=1}^d D_j |x_j-c_j|\le 1/2.
\tag{1}
$$

Indeed $\delta_i=w_i^\top(x-c)$ has range at most $\Delta(x)$ by the triangle inequality applied to each pair of rows. With $\omega_i=e^{\delta_i-\min_l\delta_l}$ we have $1\le\omega_i\le 2$ inside, since $e^{1/2}<2$. The screen checks (1) without evaluating any $\delta_i$.

## Two tests at the class boundary

Retain the IDs $J$ of the $m$ largest off-$t$ validation logits, breaking ties by ID, with $1\le m\le C-2$. Put

$$
s_L=\max_{i\notin J\cup\{t\}} r_i,\quad
s_H=\min_{i\in J} r_i,\quad
A(s)=\sum_i P_i(r_i-s)_+,\qquad B(s)=\sum_i P_i(s-r_i)_+.
$$

**Claim.** Inside (1), the following two flags authorize the indicated strict decisions for $H\ne0$.

| Flag computed at setup | Labels covered | Accept when |
| --- | --- | --- |
| $A(s_L)>2B(s_L)$ | $y\notin J$ | $H>0$ |
| $B(s_H)>2A(s_H)$ | $y\in J$ | $H<0$ |

Each flag works independently. A failed test, a missing bound or an inconclusive comparison leaves that flag unset. Use the direct zero and same-label rules first. For every remaining case without a certificate, evaluate the exact score. In particular a tie at the table boundary cannot make both flags pass.

**Proof.** Since $q-e_t=r/\sum_i R_i$, the exact score is

$$
S=\frac{H\, \Psi(r_y)}{(\sum_i P_i\omega_i)(\sum_i R_i)},\qquad
\Psi(s)=\sum_i P_i\omega_i(r_i-s).
\tag{2}
$$

The numerator after removing $H$ is decreasing in $s$. Splitting its coefficients by sign gives

$$
A(s)-2B(s)\ \le\ \Psi(s)\ \le\ 2A(s)-B(s).
\tag{3}
$$

The low-label flag uses the lower bound at $s_L$, since $r_y\le s_L$ even for $y=t$. The high-label flag uses the upper bound at $s_H$. Both denominators in (2) are positive. Multiplication by negative $H$ reverses the sign. Equality of the true score with the represented zero cutoff always rejects.

Both endpoints in (3) are attained for independent weights in $[1,2]$ by assigning opposite endpoints to the two signs. This sharpness concerns the relaxed box. Actual shared linear features can force much stronger relations. If both flags hold, set

$$
g=\min\{A(s_L)-2B(s_L),\ B(s_H)-2A(s_H)\}.
$$

Then $|S|\ge |H|g/(2\sum_iP_i\sum_iR_i)$. The same sign decision works at any cutoff whose absolute value is strictly smaller than this lower bound.

## A sufficient condition using only rational comparisons

Let $C=4^h$ with integer $h\ge2$, $\epsilon=1/64$, and

$$
L_h=\sum_{j=1}^h \frac{1}{j2^j},\qquad
M_0=2+\frac{\lfloor4hL_h\rfloor}{4}.
$$

Use the low band $[-\epsilon,0]$ and the high band $[M_0-\epsilon,M_0]$. Require the following conditions on the anchor and on each validation query.

* The anchor logits are high on a set $U$ of at most $\sqrt C$ IDs and low elsewhere.
* The validation logits are high on $m\ge1$ IDs $J\subseteq U$ and low elsewhere. The validation label $t$ lies outside $U$.

The bands allow independent variations and strict orders within each group. Checking them requires no softmax or exponential arithmetic. These conditions imply **both flags**, so the candidate needs only the IDs $J$, the feature test (1) and the sign of $H$. In particular, labels absent from the table are covered.

**Proof.** Write $E=e^{M_0}$. The tail of the series for $\log 2$ is at most $2^{-h}/(h+1)$ after term $h$. Truncating $hL_h$ to a multiple of $1/4$ loses less than another $1/4$. Thus $3/2+h\log 2<M_0\le2+h\log 2$. Since $e^{3/2}>4$ by the first four series terms and $e<3$,

$$
4\sqrt C<E<9\sqrt C.
$$

The low mass band is $[e^{-\epsilon},1]\subset[7/8,1]$ and the high mass band is $E$ times that interval. Each has width at most $\epsilon$ times its upper endpoint by $e^{-\epsilon}\ge1-\epsilon$. Both $\sum_i P_i$ and $\sum_i R_i$ are bounded by $C+\sqrt C E<10C$.

At $s_L\le1$ the $m$ high classes give
$A(s_L)\ge m(7E/8)(3E/4)=21mE^2/32$, using $E\ge8$.
The term of $B$ at $t$ is at most $mE+C$ since $P_t\le1$. The other negative terms together cost at most $\epsilon\sum_iP_i<C$. Hence

$$
2B(s_L)\le2mE+4C\le mE^2/2.
$$

At $s_H\ge7E/8$ only the high classes can contribute to $A$, so
$2A(s_H)\le2mE^2\epsilon\le18CE/64$.
There are $C-1-m\ge C/2$ low off-$t$ classes. Each contributes at least $(7/8)(3E/4)$ to $B(s_H)$, giving $B(s_H)\ge21CE/64$.

Consequently $g\ge\min(5mE^2/32,3CE/64)\ge3C/4$. Every inside candidate with $H\ne0$ has

$$
|S|>|H|/(400C).
$$

For example, the same answer holds at the positive dyadic cutoff $1/(512C)$ whenever $|H|\ge1$. The direct same-label sign shortcut outside the neighborhood applies only at zero. In this family $\max_i q_i$ and, inside (1), $\max_i p_i$ are $O(C^{-1/2})$, by the lower mass bound on every class and the upper bound $2E$ on any one reweighted mass.

## Cost and exact completion

Consider $Q$ validation queries and $N$ candidates. Count a head-row product as one length-$d$ logit dot. The matched dense path computes $C(Q+N)$ such products, sharing each candidate across all queries, and makes $NQ$ full-score requests. Neither path deduplicates across indexed examples, and both pay for $NQ$ feature dots. Count a request even if the exact scorer returns immediately on a known tie. At cutoff zero, let $Z$ count pairs with $H=0$. Only $NQ-Z$ dense requests need a numerical contraction. A contraction can require repeated precision passes.

Setup uses $C(Q+1)$ head-row products for validation and the common anchor, plus $O(Cd)$ comparisons for the coordinate ranges, which can share the anchor pass. For general flags, keep the leading $m+1$ IDs with a heap in $O(C\log(m+1))$ comparisons per query, then sum the four bounds in $O(C)$ exact-real operations per query including exponentiation. Sort the retained $m$ IDs by ID for binary search within the same comparison budget. With finite arithmetic use certified outward bounds and leave inconclusive flags unset. For the band condition, forming $M_0$ takes $O(\log C)$ rational operations once. The remaining setup after the logits takes $O(C)$ per query with a scan in increasing ID order. To test $J\subseteq U$, keep the anchor membership bits during setup. The temporary anchor and current validation arrays need $O(C)$ entries. The summary afterward uses $d$ ranges, $Qm$ class IDs and $O(Q)$ flags, in addition to $c$ and the query features and labels. Each candidate costs $O(d+Q(d+\log(m+1)))$ screening operations. These counts measure arithmetic operations. Their bit costs depend on the input precision.

Let $P$ count unresolved pairs, $F$ the number of candidates in those pairs and $V$ the number of validation queries in them. Charge all $P$ exact scores, including their contractions and any precision refinement. In a batch retaining the validation logits, charge another $QC$ entries of state. In a compact batch, collect unresolved pair IDs and their $H$ values and rebuild each required validation vector once, using up to $VC$ temporary logits during fallback. Both plans can stream the $F$ full candidate rows, reloading their features as needed. The [compact implementation](../scripts/exact_tc_t2_bands.py) instead handles each candidate's pending pairs immediately and lazily rebuilds each affected validation vector once per call to `BandScreen.select`. It uses $O(C(V+1))$ working logits during this batch. Retaining every symbolic fallback score adds $O(C(F+V)+P)$ storage, with the vectors shared across pairs. Processing another batch pays its own rebuilds. Each plan saves

$$
NQ-P\ \text{full-score requests},\qquad
NQ-Z-P\ \text{numerically scored pairs},\qquad
C(N-F)\ \text{candidate logit products}.
$$

After the extra anchor and any validation rereads, the **net** head-row saving is $C(N-F-1)$ with retention and $C(N-F-1-V)$ with rebuilding. In addition to the $NQ$ output bits, allow $O(P)$ pair records for batching. Rebuilding can lose work on short streams.

Suppose all queries pass the band condition and at least $\rho N$ features satisfy (1). These hypotheses use neither candidate logits nor score decisions. They save at least $\rho NQ$ full-score requests, at least $\max(0,\rho NQ-Z)$ numerically scored pairs and at least $\rho NC$ candidate products. In the compact batch, $\rho N>1+Q$ suffices for a positive net product saving. If every feature passes, there is no fallback and the ratio of screened to dense head-row products is $(Q+1)/(N+Q)$. No elapsed-time conclusion follows.

A stronger baseline already skips $H=0$ and $y=t$. If $B_0$ pairs on $N_0$ candidates and $Q_0$ queries remain after these checks, it needs $B_0$ exact scores and $C(N_0+Q_0)$ row products when it postpones validation setup until after the checks. Relative to this baseline the compact plan saves $B_0-P$ exact scores and $C(N_0+Q_0-Q-1-F-V)$ products. In particular each inside pair with $H\ne0$ and $y\ne t$ contributes a further saved exact score when the two flags hold.

For each ambiguous pair the raw rational candidate and validation logits, labels and $H$ specify an exact symbolic score by (2), with $P_i\omega_i$ replaced by $e^{w_i^\top x}$ after canceling the common scale. For each such pair the iterator returns a `SymbolicScore(a,b,y,t,h)` and its exact Boolean comparison. The `accepts()` method decides the strict zero cutoff, and `bounds(bits)` gives an outward rational interval. To decide its strict comparison, clear the positive denominators. For rational logits and cutoff $\tau$, the result is a rational Laurent polynomial at $e^{1/D}$ for a common positive integer denominator $D$ of the logits. That base is transcendental since its $D$th power is $e$. Thus grouping identical exponents decides a tie. At formal base one the polynomial evaluates to $H(C^2\mathbf1_{y=t}-C)-\tau C^2$. This rules out ties at zero when $H\ne0$. At the exceptional cutoff the Boolean comparator can use a quadratic grouping. The [sparse tie test](tc-sparse-ties.md) is a separate prefilter used by the wide replay. The symbolic selector calls `exact_decision` directly. For non-ties, convergent outward bounds eventually separate the score from the cutoff, with input-dependent precision. [Tie argument](../records/93584212-7563-4bc4-8d28-c224fb8a32e5.md) · [Exact Boolean fallback](../scripts/exact_tc_t2_fallback.py)

## One head realizes arbitrary tables

Fix $Qm\le\sqrt C$. Choose any $Q$ subsets $J_\ell$ of size $m$ among the first $C-1$ classes. Use the last class as every validation label and take $U=\bigcup_\ell J_\ell$. Choose anchor logits $a_i$ and validation logits $b_{\ell i}$ in the prescribed bands. With coordinates numbered from zero, set

$$
c=e_0,\quad v_\ell=e_0+e_\ell,\quad
w_i=(a_i,b_{1i}-a_i,\ldots,b_{Qi}-a_i,f_i),\qquad |f_i|\le1.
$$

Then $x=e_0+z e_{Q+1}$ has $H=1$ and $\Delta(x)\le 2|z|$. For every $|z|\le1/4$, query $\ell$ rejects exactly the labels in $J_\ell$. All logits can be distinct within each anchor or validation vector. The construction allows arbitrarily many different candidate features.

Consider deterministic summaries prepared before the candidate label is known. Require correct answers to every label at one fixed inside feature with no further head access or uncharged head-dependent information. Two distinct tuples of subsets differ on some query and label, and hence must produce different summaries. A fixed-length representation therefore needs at least

$$
Q\log_2\binom{C-1}{m}\ \ge\ Qm\log_2((C-1)/m)
$$

bits. This is $\Omega(Qm\log C)$ in the stated range. The IDs meet this order. Even the ranges fit in $O(Q\log C)$ bits on the subfamily with offsets $-i/(64C)$ from the band tops and $f_i\in\{-1,1\}$. This lower bound allows no fallback and does not apply when the decoder can inspect head rows.

## Small exact check and a failure of extrapolation

Use $C=16$, $J_1=\{0,1\}$, $J_2=\{1,2\}$ and $t=15$. Here $M_0=13/4$. Offset each anchor and validation logit by $-i/(64C)$ from its band top for zero-based class $i$, with $f_i=-1$ on $J_1$ and $+1$ elsewhere. At $H=1$, label 2 is accepted by query 1 and rejected by query 2 throughout the neighborhood. At $z=2$ the candidate downweights both classes in $J_1$ and upweights $t$. Query 1 now rejects label 2. In fact 2 has the largest low validation logit for that query, so only $J_1$ can contribute positively. With the unscaled candidate weights $e^{w_i^\top x}$, the total positive contribution is at most $e^{M_0-2}T$, below the single negative term of magnitude at least $e^{2-\epsilon}T$ from $t$. Dropping (1) would give a wrong answer.

The following replay adds a zero head column to vary $H$ without changing the logits. Its first panel has ten distinct feature vectors across 145 labeled examples. The second panel uses 145 distinct values of $z$, so both the feature vectors and candidate logit vectors are all distinct. Run from the repository root with Python 3.10 or later. The all-row audit is outside the screening bill.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
from itertools import product
from scripts.exact_tc_t2_fallback import exact_decision, score_bounds
from scripts.exact_tc_t2_signs import sign_screen, table

if not __debug__:
    raise RuntimeError('enable assertions')

C, m, t = 16, 2, 15
M0, eps = F(13, 4), F(1, 64)
blocks = ({0, 1}, {1, 2})
c = (1, 0, 0, 0, 0)
vs = ((1, 1, 0, 0, 1), (1, 0, 1, 0, 1))
W = []
for i in range(C):
    a = M0 * (i in blocks[0] | blocks[1]) - F(i, 1024)
    b = [M0 * (i in group) - F(i, 1024) for group in blocks]
    W.append((a, b[0] - a, b[1] - a, -1 if i in blocks[0] else 1, 0))

def dot(x, v):
    return sum(a * b for a, b in zip(x, v, strict=True))

def logits(x):
    return tuple(dot(w, x) for w in W)

def band(row):
    ids = {i for i, z in enumerate(row) if M0 - eps <= z <= M0}
    assert all(i in ids or -eps <= z <= 0 for i, z in enumerate(row))
    return ids

grid = list(product(range(C), (F(-1, 4), 0, F(1, 4)), (-2, -1, 0)))
distinct = [(y, F(2*i-143, 4*143), r) for i, (y, _, r) in enumerate(grid)]
assert len({z for _, z, _ in distinct}) == len(distinct)

def run(mode, cases):
    use_bands = mode in ("bands", "both")
    use_cold = mode in ("cold", "both")
    rebuilt, tables, tops = {}, {}, {}
    work = C * (len(vs) + int(use_bands))
    if use_bands:
        D = [max(col) - min(col) for col in zip(*W)]
        anchor = band(logits(c))
        assert t not in anchor and len(anchor) <= 4
    for j, v in enumerate(vs):
        b = logits(v)
        if use_bands:
            tables[j] = band(b)
            assert len(tables[j]) == m and tables[j] <= anchor
        if use_cold:
            tops[j] = table(b, t, 2)
        if not use_bands and not use_cold:
            rebuilt[j] = b
        del b
    if use_bands:
        del anchor
    requests = contractions = rows = accepts = ties = 0
    for y, z, r in cases:
        x = (1, 0, 0, z, r)
        inside = use_bands and dot(D, [abs(a-b) for a, b in zip(x, c)]) <= F(1, 2)
        seen = {}
        def read(i):
            if i not in seen:
                seen[i] = dot(W[i], x)
            return seen[i]
        missing = False
        for j, v in enumerate(vs):
            H = dot(x, v)
            flag = None
            if mode != "dense" and (not H or y == t):
                flag = H > 0
            elif inside:
                flag = H < 0 if y in tables[j] else H > 0
            elif use_cold:
                flag = sign_screen(C, H, y, t, tops[j], read)
            if flag is None:
                if j not in rebuilt:
                    rebuilt[j] = logits(v)
                    work += C
                a = tuple(read(i) for i in range(C))
                flag = exact_decision(a, rebuilt[j], y, t, H, 0)
                requests += 1
                contractions += H != 0
                missing = True
            # Audit only, outside the work count.
            lo, hi = score_bounds(logits(x), logits(v), y, t, H, 32)
            assert (lo > F(1, 512*C)) if flag else (hi < 0 if H else lo == hi == 0)
            if inside and H:
                assert lo > F(1, 400*C) or hi < -F(1, 400*C)
            accepts += flag
            ties += H == 0
        rows += missing
        work += len(seen)
    if mode == "both":
        assert set(seen) == {0, 1, 15}
    print(mode, requests, contractions, rows, work, accepts, ties)

for panel in (grid, distinct):
    for mode in ("dense", "shortcuts", "cold", "bands", "both"):
        run(mode, panel + [(2, 2, 0)])
PY
~~~

Both panels give the following counts. Row products include setup and fallback. For $H=0$, the exact scorer returns without a numerical contraction. On every other pair the audit verifies separation at the initial 32-bit grid of the fallback, so every nontrivial full-score request uses one contraction here.

| Path | Full-score requests | Numerical contractions | Candidates sent to fallback or dense scoring | Row products | Acceptances | Ties |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dense | 290 | 194 | 145 | 2,352 | 96 | 96 |
| Zero and same-label shortcuts | 182 | 182 | 91 | 1,488 | 96 | 96 |
| Cold sign test, cap 2 | 156 | 156 | 84 | 1,423 | 96 | 96 |
| Band test | 2 | 2 | 1 | 96 | 96 | 96 |
| Band then cold | 0 | 0 | 0 | 51 | 96 | 96 |

The band test saves 180 full scores beyond the two direct shortcuts. Its 96 row products include one anchor and two rebuilt validation vectors. Adding the [cold sign test](strict-head-signs.md) stores three extra validation logits with IDs per query. The outside candidate then needs only rows 0, 1 and 15 across both queries. This yields 48 setup products and three probes. The outward audit also checks the positive cutoff on these inputs. The counts measure work on a constructed example.

## Scope and related checks

[Defant, §§4.2–4.4](https://arxiv.org/pdf/2612.35056) identifies a signed coefficient extraction with a geometric pushforward. Effectivity then yields nonnegative Schubert coefficients. The reusable idea is to change representation before bounding the remainder. Here (2) makes the candidate perturbations positive multiplicative weights on a fixed list of signed coefficients. Separating their two signs gives (3), and monotonicity in the validation label reduces all labels to two tests. The work saving needs the additional range and band hypotheses. No Schubert identity or geometric positivity theorem enters this proof.

The two screens have complementary failure cases. The cold test may lack the candidate label in its short table. The band test may lack a nearby anchor. The [earlier moment screen](../records/72789763-b1d1-485e-8a81-088d1e33a172.md) found poor coverage from an independent residual envelope on held-out features. The separate [kernel study](tc-head-replay.md) addresses strict numerical decisions. The constructed family supplies no full-network selection guarantee.

## The anchor condition on the four pinned panels

Can one choose the anchor after seeing the features and make (1) useful anyway? For any two features $x,x'$ in the same neighborhood, the triangle inequality implies

$$
 \mathrm{range}\big(W(x-x')\big)\le\sum_j D_j|x_j-x'_j|\le 1.
$$

In the [saved audit](../artifacts/tc-decision-sprint/t-anchor-limits.jsonl), **no pair within any one panel** passes this necessary test on the weighted coordinate distance. This rules out even an adaptively chosen common anchor for two examples on a panel.

The [checker](../scripts/audit_tc_t2_anchors.py) starts with just the first 128 head rows and the [strict FP64 kernel](tc-strict-product.md). Multiply each computed logit by $2^{20}$ and round down to an integer. Its scaled error before flooring is at most one, so the exact scaled value minus that integer lies between $-1$ and 2. A difference of two candidate differences has two plus and two minus signs. Its true value is at least the computed integer difference minus six. Subtract six from the range of the difference of the two integer vectors before testing for strict separation. Values before scaling have magnitude below $2^{30}$, so the integer operations fit in signed 64 bits. Retain equality for refinement.

| Panel | Candidate pairs | Lower bound on range for pairs separated by the 128 rows | Remaining to refine | Compatible pairs |
| --- | ---: | ---: | ---: | ---: |
| Original prose | 30,628 | 2.584 | 0 | 0 |
| Original code | 30,628 | 1.539 | 0 | 0 |
| Public code | 662,976 | 1.294 | 6 | 0 |
| Public prose | 662,976 | 2.194 | 0 | 0 |

For the last six pairs evaluate the weighted coordinate distance itself, scaling features and coordinate extrema by $2^{55}$ before taking differences. The input range and binary32 storage make this exact. The smallest resulting integer divided by $2^{110}$ exceeds 27.12. There were no duplicate feature pairs. Input hashes, probe error radii and the minimum integer distances are recorded. This is an offline diagnostic, with $128Nd$ multiply terms for the first probes, $O(128N^2)$ pair work and a scan of the head for refinement when needed. It is separate from the setup cost in the theorem.

Thus, even ignoring validation rereads, an anchor costing a full head pass can save at most one candidate pass **through (1)** on any one of these panels. This leaves open sharper displacement tests, setup amortized across other jobs, and savings from other rules. The [ranked tail](tc-ranked-tail.md) uses reuse without a shared neighborhood.


## Proof boundary and executable checks

The [Lean proof](../lean/DecisionCertificates/StrictCutoff/Signs.lean) derives the normalized score identity for a duplicate-free finite row list containing the candidate label, proves monotonicity, gives the sharp extrema over the independent multiplier box and derives both strict decisions for positive masses in that box. It allows either sign of $H$ and exact zero. The explicit three-class example has residuals $(-5,1,4)$. With anchor masses $(1,1,8)$ and multipliers $(2,1,1)$, label 1 and $H=1$ give $2/11$. Replacing 8 by 4 makes the lower test an equality and the score zero. Replacing the multiplier 2 by 5 while keeping 8 violates the box and gives $-1/14$. This tie is in the relaxed mass model. It cannot arise with $H\ne0$ from the specified rational logits. Establishing the exponential box from the head, the rational band inequalities, the work and information bounds and the Boolean comparison algorithm are separate mathematical arguments.

Run `python3.11 -B scripts/exact_tc_t2_bands.py` for the [compact ledger](../artifacts/tc-decision-sprint/t-bands.json). The 96 head-row products comprise 48 setup, 16 candidate and 32 rebuilt validation products. The [independent replay](../artifacts/tc-decision-sprint/t-symbolic-review.py) reconstructs both examples with 4 and 145 distinct logit vectors. Direct 128-bit rational Taylor enclosures verified all 580 decisions. [Additional checks](../artifacts/tc-decision-sprint/t-symbolic-review.txt) include 405 pairs at 16 and 64 classes, 294 symbolic fallbacks, failed setup, the neighborhood boundary, and 32 analytic cutoff controls. For instance $a=(0,0,r,r)$, $b=(0,-r,0,-r)$ and zero-based $y=0,t=1$ give $S=-H/4$ for nonzero rational $r$. The comparator rejects equality and separates cutoffs $2^{-90}$ away. The [earlier independent checks](../artifacts/tc-decision-sprint/t-main-review.txt) also cover the box and work counts. These checks support the conditional answer to T. They supply no runtime bound for T2.

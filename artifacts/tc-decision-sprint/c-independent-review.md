# Independent C review of exact continuation and the scope of the result

23 December 2026 · Local evidence review on srvmini3 · Base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`

**Verdict.** I support the [short-tail result](../../drafts/tc-short-tail.md) under its stated hypotheses. Precontraction preserves every rational score and code for a fixed incoming prefix. Agreement with the original full-Gram path additionally requires that the prefix be correct for the same inputs. I found no counterexample under those conditions. The new timing comparison establishes a faster implementation of the selected repairs. None of the four unchanged banks needed one.

## How far this goes

| Question | Evidence and limit |
| --- | --- |
| [C](../../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) | The [one-row construction](../../drafts/tc-one-row.md) meets the stated bound-and-work criterion on a specified, testable class. The same grid and codes imply exactly zero change in the damped objective and the undamped reconstruction loss. Successful construction and reading take $O(nd+md)$ arithmetic. The dense full-rank family with $n=d+1$, $m\le d$ gives quadratic work against the named cubic dense methods. Faster structured baselines are possible. The linear bound ends when a test fails. |
| [C2](../../investigation/6750bb57-7218-4663-887e-8d6c189ef682.md) | The [matched study](../../drafts/tc-moment-suffix.md) supplies the fixed-parameter, pinned comparison and exact code agreement. It charges a checked continuation on the original inputs. The measured runs used zero rational repairs. The algorithm with unrestricted exact restart and a run that refuses over-budget work have different availability guarantees. A refusal supplies no answer. |
| [C2a](../../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md) | The [frozen comparison](matched-plan.md) on layers 1 and 22 of both splits addresses the requested held-out experiment. A directional packet changed the common prefix from 1 to 230 within the FD16 retained-state budget. The added construction lost time on a single bank. The later [reuse](../../drafts/tc-projected-keys.md) and [tail](contracted-plan.md) comparisons used those same panels. The tail needs fresh reads and extends no sketch prefix. |

These conclusions are about the stated criteria and inputs. Formal changes to the research map require separate records and a maintainer decision.

The one-row test spends linear work accumulating a diagonal and off-diagonal bounds. Expanding the weighted squares gives both signs of the quadratic error, and each row's absolute sum avoids a quadratic pair loop. Curvature at least $19/20$ then gives the factor $1/19$ in the displacement bound. Strict cell clearance and induction carry this to the last code. For $a$ unfinished rows and common prefix $p$, the dense restart adds $O(n(d-p)^2+(d-p)^3+a(nd+(d-p)^2))$ arithmetic, including the frozen cross products. The timed row reader returns no bank on failure. Its measured wins are on successful constructed inputs. On a fixed discarded block in the sign family, the $2^h$ final banks have identical adjacent observations, which gives the $h$-bit lower bound for fixed-width summaries without rereads. The [rank test](../../drafts/tc-rank-obstruction.md) obstructs this particular uniform spectral argument on the ten earlier trained banks.

## Proof and boundary checks

For integer activation lift $A$, let $E=\|A\|_F^2>0$ and $H=EI+50dA^\top A$. The trailing principal determinants are positive. A lower cross entry after eliminating the later columns is a bordered minor. The reverse pivot maps each pair of cross rows to $(h_{jj}h_i-h_{ji}h_j)/D$ for the same previous determinant $D$. Taking a dot with the fixed vector $f=Bq-3b$ commutes with this update. Each component quotient was an integral minor, so the contracted quotient is integral too. The diagonal shift belongs only on the suffix triangle. At a forward read use the frozen dot once, then add only the errors of newly read suffix codes. This yields the same stationary equation and the same positive denominator $B h_{jj}$. Rounding to nearest with even ties and clipping gives identical next codes.

**Lean scope.** [Contracted.solve](../../lean/DecisionCertificates/Prefix/Contracted.lean) proves the [challenge](../../lean/DecisionCertificates/Prefix/ContractedChallenge.lean) by equality of the folded rational tables before readout. Accuracy and readability are strong. The single-step lemma exposes the invariant directly. The theorem is correct even for arbitrary common schedules and Lean's totalized division by zero. Identifying a valid damped table, using reverse pivots and forward reads, proving positive divisors and establishing the native integer bounds remain separate arguments. The theorem does not check the binary32 decoder or Python control flow. [OneRow.raw_certified](../../lean/DecisionCertificates/Prefix/OneRow.lean) starts from exact rational inputs and positive energy. [Reuse.projected_suffix](../../lean/DecisionCertificates/Prefix/Reuse.lean) requires the projected packet and moment checks, positive energy, row width and packet scale. Those numerical hypotheses remain external to the rational proof.

For $X=(3,1)$, $b=(169,180)$, the correct first code 3 gives $f=33$ and $3-300\cdot33/(180\cdot110)=5/2$, rounded to 2. Substituting code 2 gives $115/22$ and code 3. The four-column example gave $3521/1207,-1121/814,821/828$ and codes $3,-1,1$. The independent width-four check also recovered the coupled $5/2$ tie with three free variables still present.

**Cross-check linking the two results.** Take the [one-row collision](../../lean/DecisionCertificates/Prefix/OneRow/Collision.lean), with retained row $(1,0,1)$, discarded $I_3$ changed at entry $(1,3)$ to $\pm1/64$, and raw $(125,1500,188)$. Both matrix checks pass. Both readers stop at $[0,3]$ with center $501/1000$ and squared radius $5/23104$. All input values are exactly binary32-representable. At its exact 55-unit admission threshold the contracted solver reread the original arrays and returned $[0,3,0]$ for the minus sign and $[0,3,1]$ for plus. This exercises a genuine screen failure on a constructed input.

**Native limits.** I checked both lift passes, signed offsets, bounds, prefix indexing and reconstruction in [C++](../../scripts/tc_tail.cpp) and the [wrapper](../../scripts/tc_tail_native.py). With stable native contiguous binary32 arrays, int8 grid prefix, dimensions at most 1024, width 1–4 and lifted magnitudes below $2^{52}$ and $2^{31}$, absolute partial sums for energy, Gram entries and the two limb contractions are below $2^{124},2^{114},2^{106},2^{96}$ respectively. Signed remainder and truncating division at $2^{62}$ reconstruct the original entry, including negative values. Wider scalar products and elimination use Python integers. The cooperative timeout cannot interrupt the native call.

## Costs and independent checks

The [paired driver](../../scripts/replay_tc_c2_contracted.py) recomputes each method from resident inputs, including damping, direct first code, key proposal, checked sweep, repair and conversion. It alternates order after one warm-up, checking each result and prefix outside the timer. Loading, validation, resident widening, library preparation, audit and comparison are excluded. The [receipts](contracted-receipts.txt) support 96 pairs over 24 configurations. Each method matched 344,064 code positions counting each configuration once. The 608 recomputed positions comprise 384 withheld and 224 on synthetic or changed inputs. Of the latter, 128 are tie positions and 96 are later padded positions.

All 80 repaired pairs had lower total time for the native contracted path. The implementation changed both arithmetic order and language. Their separate effects are unknown. At widths 1 through 4 the direct counts were 739,200, 979,076, 1,221,366 and 1,466,064. The corresponding two-limb counts were 752,641, 1,003,294, 1,253,706 and 1,503,880. The contracted limit received 10,000 extra units. Five width-two cases and one width-four case exceed the prior numeric limits. Filtering the saved pairs to repairs whose new work fits the old cap leaves 56 wins in 56 pairs across 14 configurations. This is a post hoc tally of existing samples. The smallest paired difference was 48.960 ms. These counts are structural proxies and exclude integer width, fixed radix splits and joins, copying and allocation from the unit model.

I rechecked the [matched receipts](c-matched.jsonl) against [integer audit metadata](c-matched-audit.jsonl), including input and code digests, stage sums, medians and charged widths. All 57,344 codes agreed. Totals below are medians of four panel medians over nine measured single-worker returns per method. The continuation column includes all resumed work.

| Method | Shortest prefix | Retained bytes | FP64 activation operand bytes | Continuation ms | Total ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Blocked full Gram | — | 6,422,528 | 5,332,992 | — | 24.925 |
| FD16 | 1 | 107,536 | 8,884,352 | 26.257 | 36.369 |
| Checked moments from first | 1 | 16 | 8,882,368 | 17.079 | 17.255 |
| Checked moments from packet | 230 | 107,188 | 17,316,352 | 12.918 | 25.891 |

The packet requires another 1,714,768 logical packet bytes and 1,321,344 bytes of temporary suffix keys. Its 12.518 ms build outweighs the continuation saving. FD16 uses empirical floating guards. The two checked paths assume the written arithmetic contract. The separate integer audit took 27.199 seconds. The [five-batch comparison](c-projection.jsonl) gives 71.102 ms for projection, 85.475 fresh, 79.233 FP32, 82.046 FP64, 23.516 full cache and 23.231 joint. Projection used 41,434,256 combined logical activation and packet bytes versus 37,301,264 fresh. Reuse timing under a retained-state ceiling implies no hardware traffic reduction. A useful next test would freeze batch sizes on new inputs and report natural stop widths and all refusals under unchanged numeric limits.

I compiled the local helper with Apple Clang 21.0.0. The existing native, direct and contracted tests and receipt checks matched their archives byte for byte using Python 3.11.15 and NumPy 2.3.5. The previous rational comparison replayed 1,204 scores, 24 halves, 17 clips, 96 cap stops and 37 guard stops. The one-row checks reproduced 7,941 returns and 1,320 abstentions over 9,261 combinations. The independent integer audit self-test passed 270 enclosures and four singleton ties. All six rank controls passed. Release and undefined-behavior sanitizer builds gave identical output on both the existing rational comparison and my additional determinant comparison. I did not access Spark, reload original NPZs, regenerate full-size timings or verify the compiled Spark binaries. Timing and panel conclusions rely on the recorded executions and hashes.

For an independent oracle I formed $M=\lambda I+X_{:,j:}X_{:,j:}^{\top}$ and $P=\sum_{i<j}x_i(q_i-u_i)$ in the original units. Expanding the determinant of the block matrix with rows $(M,P)$ and $(x_j^\top,u_j)$ and dividing by $\det M$ computes the next scalar directly. All 4,072 scores across 428 valid-prefix calls on 115 banks matched, including 1,113 exact cell boundaries and 15 clips. All 2,616 conditional scores on 328 deliberately changed prefix calls matched their modified problems too. Across these calls, 565 row suffixes changed relative to the true full path.

I compiled 16 Lean modules from source copies in an empty scratch tree with Lean 4.36.0, using a single worker and warnings as errors. An initial 256 MB compiler limit stopped in `Proof.lean`. The 512 MB rerun passed. The 11 named axiom checks below all returned only `propext`, `Classical.choice` and `Quot.sound`. The broader [Lake audit](lean-audit.log) is archived separately.

## Reproduction

Use the project root, Python 3.11 with NumPy, a C++17 compiler with signed 128-bit integers, GNU timeout and the pinned Lean executable. The first commands set up a fresh private directory. Keep that directory variable for the remaining checks.

~~~sh
set -euo pipefail
R=$(mktemp -d)
S=artifacts/tc-decision-sprint
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off scripts/tc_tail.cpp -o "$R/native.so"
python3.11 -B "$S/contracted-review.py" --lib "$R/native.so"
python3.11 -B scripts/test_tc_tail_native.py "$R/native.so"
python3.11 -B scripts/exact_tc_c2_contracted.py --lib "$R/native.so"
python3.11 -B "$S/contracted-receipts.py"
python3.11 -B scripts/exact_tc_c2_tail.py --self-test
python3.11 -B "$S/c-tail-review.py"
python3.11 -B "$S/c-tail-receipts.py"
python3.11 -B scripts/exact_tc_c2_row.py
python3.11 -B "$S/c-one-review.py"
python3.11 -B scripts/audit_tc_c2_directional.py --self-test
python3.11 -B scripts/audit_tc_c2_rank.py --self-test
python3.11 -B -c 'import check_tc_sprint as s; s.calibration(); s.matched_banks(); s.projected()'
~~~

For the sanitizer comparison add `-fsanitize=undefined -fno-sanitize-recover=undefined` to the compilation flags and repeat both rational comparisons.

<details>
<summary>Combined one-row and short-tail check</summary>

~~~sh
python3.11 -B - "$R/native.so" <<'PY'
from fractions import Fraction as Q
import sys
import numpy as np
import exact_tc_c2_contracted as C
import exact_tc_c2_row as O
from tc_tail_native import load

lib=load(sys.argv[1])
raw=[[125,1500,188]]
for sign in (-1,1):
    x=[[1,0,1],[1,0,Q(sign,64)],[0,1,0],[0,0,1]]
    y=O.summary(x)
    p, visits=O.screen(y,raw[0])
    assert y==[1,0,1] and p==[0,3]
    assert visits[-1]==(Q(501,1000),Q(5,23104))
    cap=C.estimate(4,3,1,len(p))["work"]
    f=lambda a: np.array(a,dtype=np.float32)
    exact=Q(25974419+100000*sign,52059625)
    got, ledger=C.repair(lib,f(x),f(raw),np.array([p],np.int8),cap)
    assert got.tolist()==[[0,3,round(exact)]] and ledger["work"]==cap
    print(sign, p, visits[-1], exact, got.tolist(), cap)
PY
~~~

</details>

<details>
<summary>Independent determinant comparison with seed 231225</summary>

~~~sh
python3.11 -B - "$R/native.so" <<'PY'
"""Run from the root with scripts on PYTHONPATH and the freshly built native library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random
import sys
import numpy as np
import exact_tc_c2_contracted as solver
from tc_tail_native import load

lib = load(sys.argv[1])
rng = Random(231225)
counts = Counter()

def det(a):
    if not a:
        return 1
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in a[1:]]) for i,v in enumerate(a[0]))

def check(X, B, show=False):
    x, b = (np.array(a, dtype=np.float32) for a in (X, B))
    n, d = x.shape
    m = len(b)
    a = [list(map(Q, r)) for r in x.tolist()]
    ridge = sum(t*t for r in a for t in r)/(50*d)
    assert ridge > 0
    cuts = []
    for j in range(d):
        g = [[ridge*(i == k)+sum(u*v for u,v in zip(r[j:],s[j:])) for k,s in enumerate(a)]
             for i,r in enumerate(a)]
        assert det(g) > 0
        cuts.append((g, det(g)))
    def exact(i, q):
        orig = list(map(Q, b[i].tolist()))
        w = [3*t/(max(map(abs,orig)) or 1) for t in orig]
        scores=[]
        for j in range(len(q), d):
            gram, D = cuts[j]
            rhs = [sum(r[k]*(q[k]-w[k]) for k in range(j)) for r in a]
            aug = [r+[v] for r,v in zip(gram,rhs)] + [[r[j] for r in a]+[w[j]]]
            s = det(aug)/D
            scores.append(s)
            q.append(min(range(-3,4), key=lambda t:(abs(s-t), abs(t)%2)))
        return q,scores
    valid, full_scores = zip(*(exact(i, []) for i in range(m)))
    counts['banks'] += 1
    for p in range(max(0,d-4),d):
        for changed in range(2 if p else 1):
            pref = [list(r[:p]) for r in valid]
            if changed:
                for r in pref:
                    r[-1] = 3 if r[-1] != 3 else 2
            expected, scores = zip(*(exact(i,r.copy()) for i,r in enumerate(pref)))
            if not changed:
                assert expected == valid and scores == tuple(r[p:] for r in full_scores)
            traces=[]
            rounded = solver.direct._round
            def report(top,bot):
                assert bot > 0
                traces.append(Q(top,bot))
                return rounded(top,bot)
            cap = solver.estimate(n,d,m,p)['work']
            solver.direct._round = report
            try:
                got, ledger = solver.repair(lib,x,b,np.array(pref,np.int8),cap)
            finally:
                solver.direct._round = rounded
            assert traces == [z for r in scores for z in r]
            assert got.tolist() == list(expected)
            assert ledger['work'] == sum(ledger['counts'].values()) == cap
            if changed:
                counts.update(wrong_prefix_calls=1, wrong_prefix_scores=len(traces),
                    different_suffixes=sum(r[p:]!=s[p:] for r,s in zip(expected,valid)))
            else:
                counts.update(correct_prefix_calls=1, correct_prefix_scores=len(traces),
                    exact_boundaries=sum(z.denominator==2 and abs(z)<3 for z in traces),
                    clipped_after_rounding=sum(abs(z)>=Q(7,2) for z in traces))
            if show and p==1:
                print('p=1', 'modified' if changed else 'certified', traces, got.tolist())
check([[3,1]],[[169,180],[-169,-180]],True)
check([[1,2,-1,1]], [[1,4,-2,1]],True)
check([[9,1,1,-1,1]], [[2483,2700,1,-1,1]],True)
check([[2**52-2**28, -2**51, 2**51, 2**49, -2**47, 1, -1], [3,-1,1,1,-3,3,-1]],
      [[2**31-2**7,2**29,-1,1,-2**24,1,-1], [0]*7])
check([[2**-149, -2**-149, 2**-126, -0.0, 2**-147]], [[2**-149,2**-147,2**-126,2**-148,-0.0]])
for r in product([-1,0,1], repeat=4):
    if any(r):
        check([r], [[1,-3,5,6],[-5,6,3,-1],[0]*4,[3,5,1,-6]])
for n in (2,3):
    for d in (1,2,4,5,7):
        for _ in range(3):
            def rows(m):
                return [[rng.randint(-31,31)*2.**rng.randrange(-8,9) for _ in range(d)] for _ in range(m)]
            a=rows(n)
            a[-1][0]=3
            check(a,rows(4))
print(dict(counts))
PY
~~~

</details>

<details>
<summary>Lean check with the project toolchain</summary>

Set `LEAN` to the absolute path of the locally installed pinned Lean 4.36.0 binary. These commands use fresh outputs for every imported project module.

~~~bash
(
P=DecisionCertificates/Prefix
mkdir -p "$R/check/$P/OneRow"
review_sources=(Challenge Proof Squared Coefficients ContractedChallenge Contracted Residual Solves OneRow/Challenge OneRow/Discarded OneRow/Reader OneRow OneRow/Collision Moments Projection Reuse)
for module in "${review_sources[@]}"; do
  cp "lean/$P/$module.lean" "$R/check/$P/$module.lean"
done
cd "$R/check"
export LEAN_PATH="$PWD"
for module in "${review_sources[@]}"; do
  timeout 15 "$LEAN" -j1 -M512 -DautoImplicit=false -DwarningAsError=true -o "$P/$module.olean" "$P/$module.lean"
  echo "ok $module"
done
cat > Review.lean <<'LEAN'
import DecisionCertificates.Prefix.Contracted
import DecisionCertificates.Prefix.OneRow.Collision
import DecisionCertificates.Prefix.Reuse
open DecisionCertificates.Prefix
#print axioms Contracted.combine_dot
#print axioms Contracted.commute
#print axioms Contracted.fold
#print axioms Contracted.solve
#print axioms Contracted.tie
#print axioms Contracted.two_pivots
#print axioms OneRow.raw_certified
#print axioms OneRow.Fixture.guard_collision
#print axioms Coefficients.Moments.suffix_certified
#print axioms Coefficients.Projected.projected_screen
#print axioms Coefficients.Reuse.projected_suffix
LEAN
timeout 15 "$LEAN" -j1 -M512 -DautoImplicit=false -DwarningAsError=true Review.lean
)
~~~

</details>

<details>
<summary>Reviewed SHA-256 revisions</summary>

The [source deltas](source-deltas.json) identify pre-fix timed dependencies where they differ from the current checkout.

**Handoff correction.** A later check of all 24 full-cache samples gave 17.34546525 ms through the first call. The digest below for the [projection note](../../drafts/tc-projected-keys.md) covers the table corrected to 17.345 ms. Replacing that entry with 17.346 restores the reviewed revision e09285f48e55aa42bb8908406eb98962bb0cc691e04c7fa268dbd76d96bf71b5. The measurements and comparisons are unchanged.

~~~text
df444dfbe3207eea5b9738a464cc4f5a4f57fc6fa93e6f6deaaf2dde3a062955  drafts/tc-short-tail.md
5bbe9cecf5ce2dedcc286a9526ff73efb01aab9dce76e0703da892c6f00c1bf7  drafts/tc-one-row.md
26e7229252251415c41f5448e1d8c5a0aa2346575b197dbddd0bd41f014be77b  drafts/tc-moment-suffix.md
a9dc491eb64dc1f50fd22420cb23e94b4309dcda09901448b349e04db394915e  drafts/tc-projected-keys.md
15ab8d11b1f76b62a54a87a761305adb0800b03509c5a1dbc1e76cc7882a7c5e  lean/DecisionCertificates/Prefix/Contracted.lean
2447f12f47fadb9378f6b2e4ef40309fc3eb018ad4db192193125910d0ab68aa  lean/DecisionCertificates/Prefix/ContractedChallenge.lean
ed0d28e29b76f1344f2aea5501a722fc920360d8c3460ef2bd9a4d48c1e2723f  lean/DecisionCertificates/Prefix/OneRow.lean
50bd36b26cba9677d857b737258c484dfee0a24c18394ee912969690ae716202  lean/DecisionCertificates/Prefix/OneRow/Collision.lean
6e3b31cf04cff8d20fb1e6ab7b444755b5810304756aaf44524735c2a46a9b02  lean/DecisionCertificates/Prefix/Moments.lean
e0eb05a1374f027afb76cf9b2088290a543c1f14863945bb645dccad33116939  lean/DecisionCertificates/Prefix/Projection.lean
ad889915946e076b51d7f4627e2d832e92f55839bd4629580a093ef034a2c069  lean/DecisionCertificates/Prefix/Reuse.lean
34e5e22409b712ef34c22a847356b7ed201300c6de3114b474334ab058c43550  scripts/exact_tc_c2_contracted.py
9e7b1774c300f2867280fc6e20d9be176f452087dbad37438f60ce87610b233e  scripts/replay_tc_c2_contracted.py
eb769109b854de889fb8ecb62212b18110bf473aeedd1cef98762ebae71d0085  scripts/tc_tail.cpp
d648c2d77c65915da37029afb7a8c6c9468e75ac9f0c922043c4f11cc8cbf891  scripts/tc_tail_native.py
2d7a332ad9d539577bc7a95d8ce8c962154938449252db8ee2142717a3618bff  scripts/exact_tc_c2_tail.py
d2134c6cb8d6d97951b56ba152adf84319409f94edbe0098af5689d4aaed6f58  scripts/exact_tc_c2_row.py
64abd55f45ef421c0915711549c09ab0631169e0dcbca54e1329d163b6a71712  scripts/replay_tc_c2_row.py
dfb7df4d03fb3573d740a36f9fd127c91f797c7d5eb94f287428cfa9cfb47294  scripts/replay_tc_c2_matched.py
5b2915a295de6d255d74a15ee6703c78e39efb56616c2b35021c1702bb57dfa8  scripts/replay_tc_c2_projection.py
6928eb3a13e8370c7f8c336fe085fde03d19fdc437d297f536edb628056ed57c  scripts/check_tc_sprint.py
cedb7e1effe702504bbf872ab42c9010f659508e110a11172991b622e4509910  artifacts/tc-decision-sprint/contracted-findings.md
6b1758c99e813518eb68c55189a27d7607fe61ac554a6ee19bb99458fa920831  artifacts/tc-decision-sprint/contracted-plan.md
6b89eaaed5945dc44230978f489e928bd9cc7b0db465e1b46416b92ca209d834  artifacts/tc-decision-sprint/c-contracted-pinned.jsonl
774ef6c2c5b81463954ad0e4115cb4ffd5caef88a15f32612e9136638900b611  artifacts/tc-decision-sprint/c-contracted-forced.json
9921dd916d954e9c561c2c1a5fcb8a3540f10d732c5cbc6a3fd97cd003ac2557  artifacts/tc-decision-sprint/c-matched.jsonl
5e51fe3bbd4c2f89dc7e4b886b12f347cb7ec7e9de649a810e7046e7e3ce69a0  artifacts/tc-decision-sprint/c-matched-audit.jsonl
7e366dd1e56b20b35006f15b670f3649287e91da44737844914079b6ef827a03  artifacts/tc-decision-sprint/c-row-bench.jsonl
c05d170a7658bcc2c031cfa5308ec01d8024974f4f083cb4c5f598ad68a9b997  artifacts/tc-decision-sprint/c-projection.jsonl
0299c1899f881ca2a048b60a7dd002ab376689e4dca33502c0eca6f194b88a9a  artifacts/tc-decision-sprint/source-deltas.json
4d79acc1dead23f82161abd38f3f63f2c882a409ceb8ef9e59f46b2fbd2e661b  artifacts/tc-decision-sprint/lean-audit.log
~~~

</details>

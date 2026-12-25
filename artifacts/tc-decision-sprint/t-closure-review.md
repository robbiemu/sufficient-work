# Internal review of T, T2 and T2d

23 December 2026. Base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`, with the local files identified below. This is a fresh internal AI check of the mathematical and experimental evidence. It does not satisfy the outside-author requirement for a map resolution in CONTRIBUTING.md. No publication or status change follows from it.

## Verdict

* **T** (`b5b93d2d-6e5b-4679-92be-417d295592cf`). Supported as a conditional result in the stated arithmetic and work model. The three-feature construction alone fixes an actual gradient score and a strict nonzero cutoff, supplies checkable sufficient conditions for cheap decisions of both signs, returns symbolic exact scores on the remaining cases, and counts the saved exact requests. The rational band rule supplies another sufficient condition with a different cost profile. Nothing here establishes prevalence, full-network selection, training benefit, universal speedup or optimality among nonlinear summaries.
* **T2** (`3c4605f7-1785-4f1b-a895-3c2d9100d227`). Supported as a comparison on the frozen head under the stated implementation assumptions. Cold pooled-label screening and reuse each have a matched guarded dense comparison with setup and repairs charged. The two comparisons answer different requests. One uses only the positive cutoffs and one uses two successive sets of queries with both cutoffs. Do not rank the cold and warm methods by their raw times against each other.
* **T2d** (`fb1b77f6-13da-4d19-9342-60b74adb781a`). Supported for the guarded CPU arithmetic contract and the pinned cases. Strict tie recovery was checked with small exact cases and the nine observed raw BF16 errors with separate directed enclosures. The full wide reference is guarded FP64 under the arithmetic argument. It does not consist of 19,424 independent arbitrary-precision evaluations. BF16 rounding of the candidate followed by FP32 operations is distinct from a native BF16 device kernel.

## Why the conditional result works

The score is the dot product of two single-position softmax-head gradients. At the public three-coordinate template the feature dot equals one. The validation target has zero logit, the distinguished class has logit two and the ordinary validation mass before normalization is below 1/6. Thus the distinguished probability exceeds 6/7 and each ordinary probability is below 1/48. Clearing the positive candidate denominator after subtracting 1/4 gives a positive coefficient for the distinguished class and uniformly negative ordinary coefficients. The selected logit falls on opposite sides of the gap between 3/2 and 7/2. At the small end the cleared margin exceeds 19/96 and the denominator is below 18. At the large end the selected mass Y exceeds four times the distinguished mass, the cleared margin is below −Y/24 and the denominator below 2Y. Both imply the stated strict 1/96 gap.

For N=2 with ordinary rows (−15/4,13,−8) and (−28,32,−8), only the first centered constant differs, by 1/4. The squared test passes exactly at 1/16. With a single fixed ordinary label, s=1 and z=−1/40 gives selected logit 29/20 and acceptance. At s=2 and z=1/40 the selected logit 19/5 forces rejection. Lowering the ideal second row's middle entry by 3/2 makes its central logit 1 instead of 4. The old bit would give the wrong answer. Requiring a fresh test for the same immutable head, row indexing and public pattern is essential.

I tested all 64 corners of the two ordinary rows' six independent centered errors at ±1/4. All pass the maximum test and fail the sum test. Both closed jitter endpoints, both z endpoints and all four labels gave 2,048 correct strict gaps. Another 2,048 ordinary-label comparisons reversed with the designated ±3 selected-logit shift and each extreme peer shift. The additional check below uses directed Decimal endpoints for each rational exponential followed by exact rational probability bounds. It does not call the selector's exact comparator to establish a reference.

The mixed-rank argument requires at most one requested output per index, unbounded perturbations of the unknown second and third entries, preceding answers as the only private source for probe choices, and universal soundness even off the template. Two distinct accepted directions force both coordinates in every row. With one accepted direction the perpendicular space is exactly the common kernel of its N known logits, leaving rank k−N there. Restricting to rejected rows and scaling a largest coefficient gives the claimed simultaneous collision. Taking no accepted direction leaves the same argument on second entries alone. Repeated indices can be collinear. The rank count does not measure physical reads and is unnecessary to settle T.

## Exact fallback and accounting

For finite rational stored inputs, the symbolic logits, labels and feature dot specify the actual score. Clearing positive denominators yields a rational Laurent polynomial in a common rational power of e. Transcendence of e implies equality precisely when all grouped coefficients vanish. Evaluating formally at one first rules out ties away from the uniform-score cutoff. After excluding a tie, a lower endpoint equal to the cutoff suffices. Before exclusion it does not. The shifted alternating series with outward integer rounding converges under precision refinement. Resource exhaustion is possible. The strict decision theorem assumes a correct answer on abstention. It does not by itself construct the exact score.

Under the matched indexed dense baseline, M candidates, N ordinary classes and F failed guards save M−F exact score requests and (M−F)(N+2) candidate row products. Charge all 3(N+2) setup entries, M guards, one validation pass for each batch with fallback, every fallback and any precision refinement. An arbitrary private pattern costs additional information. The constant retained bit assumes a public rule and availability of the head for fallback. The maximum check limits per-row rational growth. The direct sum can grow with N. In the mixed 50-candidate replay, 54 setup entries and 50 guards led to two symbolic scores, 36 candidate products and 18 validation rows. Dense uses 900 candidate products and 18 validation rows. The 864 saved candidate products are a work count.

For the band rule the common logit shift puts the multipliers in [1,2]. Separating the signs gives the two extremal bounds and monotonicity reduces all labels to the two boundary checks. A negative feature dot reverses the decision. Zero rejects. Both flags require the narrow bands or an independent certificate. The compact 145-candidate, two-query example charges 48 setup, 16 candidate and 32 rebuilt validation products, with two exact requests. The shortcut baseline needs 182 requests and 1,488 products. The extra 180 saved requests exclude shortcuts. No pair on any of the four saved Qwen panels shares the sufficient common-anchor neighborhood. This rules out amortizing that specific anchor by certifying several candidates on one such panel.

## Measured comparisons and limits

The cold query uses one token position per example, four validation directions, 1,152 positions per domain, width 896 and 151,936 classes. Each method charges a weight norm scan and full FP64 validation, then its own metadata, guards, full FP32 rows and FP64 repairs. The pooled plan charges repeated probes on each FP32 reread. The norm scan touches the whole head even though many candidate-class products are avoided. The wall-column ratios below include resident input validation and the harness ledger. They exclude file loading, tuning, pin verification and separate reference construction.

| Cold positive cutoff | Early accept | Early reject | Pending pairs | Full FP32 / FP64 rows | Pooled / dense head products | Pooled / dense seconds with checks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Code | 31 | 4,442 | 135 | 100 / 0 | 18,248,192 / 175,638,016 | 1.696 / 12.355 |
| Prose | 98 | 3,965 | 545 | 385 / 6 | 62,438,528 / 176,549,632 | 4.747 / 12.431 |

The 2,124 and 2,104 inspected IDs cost 8,237,184 and 8,165,344 query payload bytes, plus common validation and norm state. The two positive-only dense/pooled ratios are 7.29 and 2.62. The added mean saved one more full row across both panels and increased the medians. At zero the same pooled reads leave 1,127 and 1,116 rows for fallback. For the cold measurements, the two-cut diagnostic records early counts and a combined mask hash. The positive-only timed run compares the full positive mask and wide-row hashes with its own warm-up as part of the ledger and checks all final flags against the reference. The saved counts and joint digest alone cannot reconstruct every positive-only ID independently.

| Compact second request | Early accept | Early reject | Pending pairs |
| --- | ---: | ---: | ---: |
| Code zero | 2,960 | 1,616 | 32 |
| Code positive | 62 | 4,546 | 0 |
| Prose zero | 3,507 | 1,089 | 12 |
| Prose positive | 463 | 4,140 | 5 |

The compact arm builds the normalizer and summary on its first full pass. Its 7,133,184 retained array bytes exclude the original inputs, working tiles, output and an eight-byte norm. The second request probes 1,796 IDs per candidate, with 30 and 17 full FP32 repeats plus 4 and 10 FP64 repeats respectively. Including checks for both calls, compact versus fresh is 13.672 versus 23.797 seconds on code and 13.198 versus 22.836 on prose. Full retention and joint offline scoring both beat compact on elapsed time. The compact method requires immutable features, labels, weights and arithmetic. I reproduced the stale-cache example in which the overlap agrees, yet the old interval is negative and refreshing gives a positive one.

For T2d, 248×4 plus 2×1,152×4×2 gives 19,424. The three guarded variants share the validation precision. Packing needed 1,883 full candidate FP64 rereads versus 21 for FP32. Five raw false acceptances and four false rejections all received correction. Guarded FP32 beat guarded FP64 by the recorded median on each panel. Packed BF16 lost on all three. The faster unguarded library32 path agreed on these inputs. The guarded and library arms also differ in validation and exponential evaluation. These are small rotated live-server measurements, without a claim about native GPU speed, new documents or tail latency.

## Proof boundary

`StrictCutoff.strictCutoff` handles missing or reversed intervals and a common decoded threshold. An upper endpoint at the threshold rejects. `Guard.solve` derives the enclosure from the evaluated dot, mass, reduction, gain, feature and outward-corner obligations. The current challenge and proof structure separate the arithmetic from the output equality. The real exponential, mapping the C++ and NumPy computations to those operations, the cold mean arithmetic beyond the shared kernel, the fallback implementation and the accounting are external. Rounded span ≤256 and the gain domain must hold as specified. Unsupported calls can stop. The simple equality logic must never be applied to NaNs as if they were members of a linear order. The dense code explicitly maps invalid intervals to pending and refuses a nonfinite cutoff.

I read the relevant Lean statements, checked the saved axiom and replay logs and examined the caller code. I did not run a new Lean build or regenerate the wide traces. The saved log covers 1,626 declarations across 58 modules and lists only the standard axioms for the named results examined. I found no conclusion-changing objection under these assumptions.

## Commands and results

From the root using Python 3.11.15, NumPy 2.3.5 and Apple clang 21 on arm64. The native tests used a fresh local library, separate from the Spark binary. All commands below passed. The sprint and mean checks verify receipts. They do not rerun the wide workloads.

```sh
export PYTHONPATH=.:scripts
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.11 -B scripts/check_tc_sprint.py
python3.11 -B artifacts/tc-decision-sprint/t-mean-receipts.py
python3.11 -B artifacts/tc-decision-sprint/template/small.py
python3.11 -B artifacts/tc-decision-sprint/template/selector_check.py
python3.11 -B artifacts/tc-decision-sprint/t-symbolic-review.py
python3.11 -B scripts/exact_tc_t2_bands.py
python3.11 -B scripts/exact_tc_t2_template.py
python3.11 -B scripts/exact_tc_t2_fallback.py
tmp=$(mktemp -d)
clang++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off -dynamiclib scripts/tc_strict_dot.cpp -o "$tmp/strict.dylib"
python3.11 -B scripts/replay_tc_t2_certified.py --self-test --lib "$tmp/strict.dylib"
python3.11 -B scripts/replay_tc_t2_means.py --self-test --lib "$tmp/strict.dylib"
python3.11 -B scripts/replay_tc_t2_reuse.py --self-test --lib "$tmp/strict.dylib"
python3.11 -B scripts/check_tc_t2_cache.py --lib "$tmp/strict.dylib"
```

The independent selector and symbolic replays checked 6,395 early flags, 1,600 returned symbolic scores, 155 lazy validation passes, both 145-candidate panels, 405 additional band pairs and 32 analytic fallback boundaries. The local native tests covered 90 guarded enclosures and 2,049 masses, 324 cold enclosures and 5,184 decisions, 1,182 compact intervals and 2,376 exact comparisons, and 288 cache-boundary cases. The positive 1/4 control gave FFF, TFF and TTT across the three adjacent thresholds. The wide negative tie at −1/512 gave TFF with one rational equality check and two Decimal separations.

### Additional independent corner check

Run from the root. Expected output is `2048 2048`.

```sh
python3.11 -B - <<'PY'
from decimal import Context, Decimal, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from itertools import product
from scripts.exact_tc_t2_template import TemplateScreen

D = Context(prec=55, rounding=ROUND_FLOOR)
U = Context(prec=55, rounding=ROUND_CEILING)
def term(a):
    n, d = Decimal(a.numerator), Decimal(a.denominator)
    return F(D.next_minus(D.exp(D.divide(n,d)))), F(U.next_plus(U.exp(U.divide(n,d))))
def prob(z):
    l,h = zip(*(term(v) for v in z))
    return [(a / sum(h), b / sum(l)) for a,b in zip(l,h)]
def direct(p,q,y,flag):
    lo = sum(a*c for (a,b),(c,d) in zip(p,q)) - p[0][1] - q[y][1] + (y==0)
    hi = sum(b*d for (a,b),(c,d) in zip(p,q)) - p[0][0] - q[y][0] + (y==0)
    assert lo <= hi
    assert (lo>F(25,96) if flag else hi<F(23,96))
def signs(d):
    return (-F(1,d),F(1,d))

regular = flipped = 0
for e in product(signs(4),repeat=6):
    w = [(0,0,0)]
    for i,(da,db,dc) in enumerate((e[:3],e[3:]),1):
        c=-8+dc
        b=db-3*F(i%2,i)-2*i*c
        w.append((4-3*(i%2)+da-i*b-i*i*c,b,c))
    w=tuple(w+[(2,0,0)])
    assert not TemplateScreen(w,'sum').valid
    r=TemplateScreen(w,'max')
    assert r.valid
    q=prob([a for a,b,c in w])
    for s,jitter,z in product((1,2),signs(4096),signs(40)):
        u=s+jitter
        x=(1,u,u*u+z)
        a=[sum(b*c for b,c in zip(row,x)) for row in w]
        p=prob(a)
        for y,(flag,value) in enumerate(r.select((x,k) for k in range(4))):
            assert value is None and flag == (y==0 or (y in (1,2) and s==1))
            direct(p,q,y,flag)
            regular+=1
        for peer in (-3,3):
            b=a.copy()
            b[s]+=3 if s==1 else -3
            b[3-s]+=peer
            p=prob(b)
            for y in (1,2):
                direct(p,q,y,s==2)
                flipped+=1
print(regular,flipped)
PY
```

### Evidence revisions

SHA-256, relative to the worktree. The saved wide-kernel binary digest is `0c5d24d451d1b5985966fd02450aa9e44fd9d038828a2003a3df43b23756ef19`. The locally rebuilt test binary was `117c0f9d843eb78e2a0ddf43db18b6562062aad9e287012d2b911581e875f575`.

```text
a77b015da73dc488f29020b33373f827aaee274f2732a35da17344a9de4d25e3  drafts/tc-template.md
33d7c9e6054f4b3c666c7427d83571129ff9c3a44b1a01087b805c0e1197f1f8  drafts/tc-selection-conditions.md
382cc046ba7df000ff1720d0b4b2e40f6c954b086ad5a0f91c12ca9c76938da4  drafts/tc-head-replay.md
ab397ce8b3d985fb3cb9527e5abca3384fd633383eedb610b5ee32cbdc5fa9e1  drafts/tc-strict-product.md
03de28f7adaf777d2a6efe8f5c8d4253ad3be8c6a971226630253df6920260ed  drafts/tc-kernel-proof.md
86769adb6221e5df7c5afd4447646901281f217a3de5b67cadf434401b6f2bf9  drafts/tc-mean-screen.md
2036cf99e9d7c014fd95351891a71c49faf7361120e9d4bc8cce08f9f0390b01  drafts/tc-online-reuse.md
a2bb857cdff0fbe38c7a46996cae97a6ff936855660c592f737e8710fc4b9f7b  scripts/exact_tc_t2_template.py
5baa710939dbc020f9abac4f7841449cdcb8edda4eabc3eaa1a1202d13795557  scripts/exact_tc_t2_bands.py
e4fbae52ab2b7f15a490970ad1bf42a7ede1c905fc490002ec7624f327333fae  scripts/exact_tc_t2_fallback.py
6c079f722e77c97d57b511481ecc27a322e949f4ddc29a9c41d36ed80c559a6a  scripts/audit_tc_t2_rational_ties.py
e2ac54bde4fe5223e26d848f97b5af0c12837102abc7a3ad49ee70643243967e  scripts/exact_tc_t2_sparse_ties.py
b96acacd65373181b2a962a0840da715d950bf98f8c1ecf87d561f7c396b33c3  scripts/replay_tc_t2_certified.py
698fb10a916f9c4c9cb311165dd983dabe93add1d653dbd2c6aa14d9db9d44b2  scripts/replay_tc_t2_means.py
554935467dd9a729dddd1c683f362b10647c779ac5ad79325b497d907e0acfed  scripts/replay_tc_t2_reuse.py
2c105cd921cc88011d68eefafe3a037c8754269c4e1c4779c6ebf04aa58ed8f5  scripts/check_tc_t2_cache.py
6928eb3a13e8370c7f8c336fe085fde03d19fdc437d297f536edb628056ed57c  scripts/check_tc_sprint.py
15b1e6b6e6d9e296142e6c199ca2c86aefeb4d8d2a9a6af3c80f1587862c4685  scripts/tc_strict_dot.cpp
abfcd21686825912c48ca947c321f843401a847d0056fffe742fec20cad12328  lean/DecisionCertificates/StrictCutoff/Challenge.lean
bb0d26ed3921da6335af139bc29cf6c1146c6c9c2daa20094ff84b8f83c60a9a  lean/DecisionCertificates/StrictCutoff/Proof.lean
b40a39e6e9ff9cf9c92b2555a45077473d568938e775fdcec19cda48416c0b49  lean/DecisionCertificates/StrictCutoff/CurveChallenge.lean
e17f8fb1573bc4f275a7e54c0efa02f9f107b69fb3cdd4117d65011bbfdec61d  lean/DecisionCertificates/StrictCutoff/JitterChallenge.lean
57709227bcebe7128d215ca2cb9075a39c49943e71d876a727e16fe351c42684  lean/DecisionCertificates/StrictCutoff/KernelChallenge.lean
5370c9b5d67793ae9eb53df15667e5b574d62788e078f604f8efb1b27697e09c  artifacts/tc-decision-sprint/t-final-controls.json
a5857b8b71eacdef05edc95aa5e04445576f6dbcee6e00d3bef9fe60610b1d80  artifacts/tc-decision-sprint/t-final-public_code.json
deac9b71da246a3891287a9da1b02a2aec0bb895471559645ba8c4cdc2dbcc60  artifacts/tc-decision-sprint/t-final-public_prose.json
6d288edb07eb85cc1463ee42be902caa499bf2d0dc48c670f6046333da6ebb8c  artifacts/tc-decision-sprint/t-final-shift.json
ce607d5ec5100b0bfa0e85ba49904f6046dc2d72c648627b6b3e81b1ef856fe2  artifacts/tc-decision-sprint/t-means-code.json
a72dc7069b2f337962bb16aa32e1f65c799f7d7d59bb2414d06586d15ace9822  artifacts/tc-decision-sprint/t-means-prose.json
78c23afb006f969df5d64e415b48ba6603fb6f819edfbce6574dfc3f18ab401a  artifacts/tc-decision-sprint/t-reuse-public_code.json
de626245bbe78b4adf85d38461e7907f4bca5730103508e8c0bb35812a15f937  artifacts/tc-decision-sprint/t-reuse-public_prose.json
82c10ad8a07107872a8cfa6025816f2996486d72a87dd20b0b5f471a9a77b30b  artifacts/tc-decision-sprint/t-directed.jsonl
736bd39c43b110448c98dc2046e28f5a362534a20d443df71d14f6e126968f14  artifacts/tc-decision-sprint/t-template.json
2aeb3f4edd72d8bfac5f3f05edc104b8f7d015eee145cd2c8055e22a127c2792  artifacts/tc-decision-sprint/t-bands.json
4d79acc1dead23f82161abd38f3f63f2c882a409ceb8ef9e59f46b2fbd2e661b  artifacts/tc-decision-sprint/lean-audit.log
6d459e5e2d71f4fb6cf306b060e45776f0bb826294f9c1d36aa7dd976d037bd4  artifacts/tc-decision-sprint/t-mean-receipts.py
7c49ab73d58a4489e4f6765d28f8168aa1f295b87ade105ce67428d2b26daebb  artifacts/tc-decision-sprint/t-symbolic-review.py
88d394a1cd59d656a5dee61a4ae18007d387e737fe25a326cdd3efb1af9b9a6a  artifacts/tc-decision-sprint/template/small.py
dff1beeebd629e5ad110c4a2cad9bb4da829aa3b2eb6c36bb7eb8f285c440e7c  artifacts/tc-decision-sprint/template/selector_check.py
```

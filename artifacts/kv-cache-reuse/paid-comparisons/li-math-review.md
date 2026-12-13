# Fresh review of Li candidate retrieval and numerical issuance

I independently checked the mathematical claims of commit `b2b8b29e785c4f17bef5d6ee827acde73e188201` against K (`6ff60e91-f7a4-4257-ba96-5232ea94e392`). I had no role in the submitted research or its historical reviews. This assessment covers the theory and the finite arithmetic checks only. Paths below start in `artifacts/kv-cache-reuse/li-k-search/` unless prefixed with `records/`.

**Verdict.** The fixed-dimensional proofs support output-sensitive exact retrieval and a separate deterministic certificate for K. A qualification is missing from one result summary. The theoretical cost formula already includes the relevant term.

## Window size and the output obstruction

In `records/741491f4-f2e6-43b9-acc4-2d8d956ce452.md` line 77, the sufficient condition for sublinearity omits the addressed window. For $q=0$, $\tau=1$ and $R=\{1,\ldots,n-1\}$, the only sampled ID is $n$. The reader still processes $n-1$ supplied window addresses. The widths and number of levels can be constant. With polylogarithmic widths and grid size, $|R|+\mathbb E Z=O(n^{1-\epsilon})$ for fixed $\epsilon>0$ suffices. The bounded-window version is already in `rational-inputs/proof.md` line 17 and `README.md` line 66.

The corresponding flat-query reporting lower bound is $\Omega(n-|R|)$ IDs. It is linear in $n$ for a linear-size pool, as with Li's default window of at most 191 rows. Read the shorthand in `README.md` lines 82–84 and `records/4f624cb1-50de-4d6c-b16a-0130a279c70c.md` line 79 with that qualification. Charging a large exact window and reporting a large sample are distinct costs.

## Proof checks

- [Li, §§3–4](https://arxiv.org/html/2610.24991v1#S3) and [Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) measure loss of sampled Horvitz–Thompson weight. A common uniform per row realizes the perturbations. Exact recovery makes this loss zero at each reached level. No guarantee follows for ordinary mass outside the sample. A supplied hash seed, evaluation of Li's stopping rule and dense fallback require separate accounting.
- [Matoušek, §3, pp. 8–9](https://kam.mff.cuni.cz/~matousek/hlf.ps), author file SHA-256 `4bf9941267dc642062f33757243d46150ad4e1d4c2ae19349b934afef5d8fd50`, permits relatively open cells of any affine dimension and *at most* $L/r$ points on one open side. Lifting IDs to dimension 129 preserves the denominator 64 in the exponent. I checked the fixed-arity choice predicates, the quota error and capacitated assignment, true witness, and contraction $(K+1)(3/r)^\beta=1/2$ in `partition/proof.md` and `shallow-sampling/geometry.md`. The construction pays for bounded retries and exhaustive fallback in expectation.
- In `shallow-sampling/proof.md` lines 23–84 the summed cap bound, after removing $R$, is $1+16r(\mu+|R|)$ for true pool expectation $\mu$. The simultaneous excess bound on the preassigned grid handles a selected stop. The symbol $Z$ counts distinct reached true IDs. The geometric skip comparison and all privately resolved row tests have summable precision tails. This prices fresh bits, final empty suffixes, and the work of installations. The claim requires fixed dimension, fixed heads and pre-mark inputs including the entire grid.
- [Nesterenko–Waldschmidt, Theorem 1](https://arxiv.org/pdf/math/0002047) yields the required inverse separation for rational thresholds and default-grid atoms, where the joint field degree is at most eight. For $2^{u/v}$ with $u<0$, the same theorem also suffices independently for the heavy label by comparing $\log 2$ with $vr/((-u)s\sqrt{128})$ for dot deficit $r/s$. General finite atoms need the explicit comparator assumption of `rational-inputs/finite-marks.md`.
- The count errors in `shallow-sampling/relative-issuer.md` enter through nonnegative coefficient differences. Centered Cauchy–Schwarz pays for discarded weights. Using the original BF16 value gap at subnormals and nearest-word optimality, I get an upper factor below 0.018523 for actual FP32. The rational-value proofs give below 0.018405 for their distinct decoded formats. Both emit numerical zero at zero RMS. The compact lower bound concerns the whole message at fixed shape with no data-dependent side information.
- In `adaptive-history/proof.md` the inputs must precede fresh construction coins. Uniform conditional costs can then be summed before taking the joint horizon and width moment. The bound allows a large individual carry. Per-call correctness on the realized prefix permits diverging trajectories.

## Independent boundary and replays

With one head, empty window, $n=3\cdot2^{17}$, equal scores and all values $e_1$, the relative counter gives $D=n\le U<(33/32)n$. The one-level threshold is exactly two. Every nonempty sample emits $e_1$, and an empty one emits zero. The failure probability is $2^{-393216}$ with independent row marks. Reusing one uniform across all rows preserves each marginal but raises failure to $1/2$. Within-row sharing across heads and levels remains valid.

I checked all 74 artifact references, result targets and K criterion links in the following result and historical review pairs. IDs identify files in `records/`.

| Subject | Result | Prior review |
| --- | --- | --- |
| Rational keys, queries and finite marks | `741491f4-f2e6-43b9-acc4-2d8d956ce452` | `ffcb4aa5-46ce-4ef7-b196-cf8cff7105fa` |
| Shallow candidates | `4f624cb1-50de-4d6c-b16a-0130a279c70c` | `2fac8a11-a1ab-4e40-9b59-1a87d36a9884` |
| Deterministic FP32 | `10f83de3-ebc0-4548-87c6-de39ffb5a9fb` | `492a4c08-ffe2-4755-bdfa-430f5d782a1c` |
| Growing values | `3a6182d0-bd7c-41ba-b29a-72d268d64771` | `43809220-b466-498a-87f8-95f733550d2d` |
| Compact output | `b05c8c22-4419-4b22-8dd6-782b4590fb24` | `120657ed-9cd3-497c-8974-6d37aace9159` |
| Adaptive histories | `40f82ab4-97b6-4dae-8604-e09805ce4d52` | `0dfd102d-07a9-4a94-80be-6b1d054a0648` |
| Synthesis, theory only | `fded66b9-f3f2-4526-a8d6-d8e8ec290ae2` | `91e7f3ce-341e-40dd-9ad4-3514300c6e88` |

Python 3.12.10 with NumPy 2.5.5 reproduced all eight short checks in `REPRODUCE.md`, both `rational-inputs` checks, `review/rational-finite/check.py`, both `shallow-sampling` checks and the author checks for growing values, compact output and adaptive histories. All 16 outputs matched their JSON receipts byte for byte. The eight short checks also matched under Python 3.13.18. Python 3.9.6 fails on an inherited type annotation in `scripts/replay_kv_region_index.py` line 88 when importing the rational checker. No general 129-dimensional compiler, native serving run, Lean proof, or K3 pinned-trace replay was executed for this assessment.

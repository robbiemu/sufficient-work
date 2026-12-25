# C4 · Internal review of scalar sumset attainment

**Verdict.** Supports the result under its explicit hypotheses. It settles the scalar lower bound, construction and positive diagonal comparison for the manuscript's model. The question text alone could include every pair of nonempty finite books. On that reading the record leaves a scope gap. A counterexample below demonstrates why extending its formula verbatim would be incorrect.

| Review field | Value |
|---|---|
| Question and criterion revision | `c6996cc8-c36b-422c-881b-dab42beecb1e` |
| Target result | `b1d6efdb-b98d-4098-ade7-bac0da903949` |
| Evidence revision | `40977a929f31b931c4372f2c9e1d462c6d3c5b1b` |
| Manuscript | `drafts/fixed-grid-contraction-quantization.tex`, lines 26–134 and 473–488 |
| Model and role | OpenAI GPT-6 in Codex, fresh internal reviewer. Runtime variant, version and reasoning effort unavailable. |
| Checks | Mathematical audit, Lean source comparison and separate exact rational examples on 2026-12-23 UTC |

The written criterion reads

> For two fixed finite scalar codebooks and one contracted scalar product, prove a pointwise lower bound on optimized squared product error and give a product-preserving inner transform that attains it. State which quantities determine the optimum and whether they suffice under positive diagonal transforms.

The map at this revision says **Open**. This check comes from the same Codex contributor group. The outside-author-group review and maintainer decision described in `CONTRIBUTING.md` remain separate requirements for formal resolution.

## Mathematical check

Take finite real books $A,B$ each containing zero and a nonzero point, $k\ge1$, $a,b\in\mathbb R^k$ and $c=a^\top b$. For each fixed deterministic scalar nearest rule, including its endpoint cells and midpoint choices, the decoded sum belongs to
$$
S_k=\left\{\sum_{i=1}^k \alpha_i\beta_i:\alpha_i\in A,\ \beta_i\in B\right\}.
$$
Hence $\operatorname{dist}(c,S_k)^2$ bounds every squared loss from below.

**Attainment for $c\ne0$.** Finiteness gives a nearest sum $z$. If its representation uses only zero right codes then $z=0$. In that case change one pair to $(0,\beta_j)$ with $\beta_j\ne0$ and preserve the sum. Now select any index $j$ with $\beta_j\ne0$. Set $y=\beta$, keep the other left coefficients fixed, and set $x_j=\alpha_j+(c-z)/\beta_j$. This forces $x^\top y=c$. All code centers round uniquely to themselves. Only coordinate $j$ can change, so nearest rounding bounds the absolute error by
$$
|\beta_j|\,|Q_A(x_j)-x_j|
\le|\beta_j|\,|\alpha_j-x_j|=|z-c|.
$$
The lower bound forces equality. This uses no uniform spacing, symmetry, sign restriction or bound on $x_j$.

For the actual transform, form a source basis matrix $P$ beginning with $y$ and completed by a basis of $\ker x^\top$. Form $R$ from $b$ and a basis of $\ker a^\top$ the same way. Both are invertible since the leading evaluations equal $c\ne0$. Then $G=RP^{-1}$ satisfies $Gy=b$ and $a^\top G=x^\top$ by evaluation on all columns of $P$. This also works at $k=1$ where each kernel has dimension zero.

**Attainment for $c=0$.** Here transitivity on all factor pairs would fail. Let $r$ be half the smallest nonzero left code magnitude. Taking $G=tI$ with $t=r/(1+\sum_i|a_i|)>0$ places the row strictly inside its zero cell. Even an arbitrarily large inverse-scaled column then gives decoded zero. This covers both vectors zero, either zero and nonzero orthogonal vectors. The fixed unbounded endpoint cells matter.

**Small tie example.** For unit ternary books use $a=(1,1)^\top$, $b=(1/2,1)^\top$ and $G=\operatorname{diag}(1/2,1)$. The transformed pair is $(1/2,1)^\top,(1,1)^\top$ with $c=3/2$. Choosing $z=1$ represented by $(0,1)^\top,(1,1)^\top$ gives this one-coordinate repair. The first coefficient can round either way. Both decoded outputs $1,2$ give the optimal loss $1/4$. Attainment concerns the error value. A preselected minimizing output need not survive the repair.

**Positive diagonal comparison.** At fixed books the unrestricted value depends on $c,k$ alone. A positive diagonal gauge instead preserves every $p_i=a_i b_i$. On the unit ternary books with ties toward zero, channel $i$ always permits zero and can give $\operatorname{sgn}p_i$ as a nonzero output exactly when $|p_i|>1/4$. Necessity follows by multiplying the two strict half-step inequalities. Sufficiency follows from equalizing magnitudes at $\sqrt{|p_i|}$ via $t_i=\sqrt{|p_i|}/|a_i|$. Scaling a factor into its zero cell realizes zero. Independent choices give every integer from $-N_-$ through $N_+$ with $N_\pm=\#\{i:\pm p_i>1/4\}$. The loss is the squared distance of $c$ to this integer interval. The counts determine the interval, while $c$ is still needed for the error. At equality $|p_i|=1/4$ the two magnitudes can both reach the threshold but cannot both strictly exceed it. Changing the tie policy can change reachability.

The manuscript's two nine-term columns each have first-column target $2-\varepsilon$ for $0\le\varepsilon<1/2$. The four entries $(1-\varepsilon)/4$ never activate, even at $\varepsilon=0$. The signed $3/8$ entry changes the counts from $(2,0)$ to $(1,1)$. The scalar losses are $\varepsilon^2$ and $(1-\varepsilon)^2$. This already demonstrates failure of sufficiency for a single scalar output. Appending opposite columns doubles both losses by oddness. The plus witness $t_6=3/5$ gives transformed magnitudes $3/5,5/8$ there. The minus witness is the identity. Other scales are one, and the first entries pin both absolute maxima at one. The ratio diverges as $\varepsilon$ decreases to zero through positive values. The two-column right Grams agree because they depend only on the squared column norm, so their singular values agree too. The separate multilevel example at lines 124–134 gives supplied-factor errors before optimization.

**Other scalar corollaries.** Freezing the smaller positive half-width index gives a coarse arithmetic grid across the full output interval. The largest two sums differ by precisely this grid spacing, since any submaximum term loses at least one such step. The top midpoint and the two extreme sums therefore give the sharp in-range and overload errors. For signed copies odd rounding preserves the factorization into a scalar error times the fixed outer matrix. The claimed squared norm factor follows by summing its squared entries. Arbitrary real copies additionally require the stated scale compatibility.

## Limits of the record

A singleton cannot contain both zero and a nonzero code. A book equal to $\{0\}$ makes the output identically zero. The more substantial issue is absence of a zero code. For $k=2$ and $A=B=\{-2,1\}$ the single-channel alphabet is $\{-2,1,4\}$ and $S_2=\{-4,-1,2,5,8\}$. If $a=b=0$, every gauge gives rounded output $2$ and loss $4$, although the alphabet bound is $1$. If instead $a=e_1,b=e_2$, then $c$ is still zero. The invertible matrix with rows $(1,-1),(0,1)$ gives transformed vectors $(1,-1)^\top,(1,1)^\top$ and output $-1$, attaining loss $1$. All roundings here are unique. This falsifies an unrestricted reading of the ordinary formula and leaves the recorded theorem intact.

The separate candidate `C4-any-finite-books.md` addresses this ambiguity by treating the forced rounded zero of an identically vanishing vector and classifying all zero-pairing orbits. It also gives a finite diagonal calculation for arbitrary books. This new argument needs independent review. Neither the 40977a9 result nor its Lean statement contains this extension.

## Lean comparison

The Lean project pins `leanprover/lean4:v4.36.0` and Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The Git tree for `lean/FixedGridQuantization/Scalar` is `361c682b5ec08981fcab54a94e0d088a2534be06`. Below, paths are relative to that directory and declaration names use the prefix `FixedGridQuantization.Scalar.`.

| Source | Checked correspondence |
|---|---|
| `Basic.lean` lines 15–72 | `Codebook` requires both zero and a nonzero code. `Nearest` gives a real function with code membership and weak nearest inequality. `decoded` uses the row times a genuine general linear group element and its inverse times the column. `alphabet_lower_bound` bounds the absolute error. |
| `Orbit.lean` lines 68–102, `Repair.lean` lines 19–60, `ZeroCell.lean` lines 17–64 | `exists_gauge_of_pairing` requires nonzero contraction. `repair_at_code` implements the pivot, including an alternative representation of zero. `exists_zero_decoded` uses uniform positive scaling. |
| `Attainment.lean` lines 17–40 | `scalar_sumset_attainment` assumes $k>0$ and proves `IsLeast` for the range of squared absolute errors over gauges at squared `Metric.infDist`. Membership gives attainment, including zero and all tie choices. |
| `../Ternary.lean` lines 13–45, `Diagonal.lean` lines 18–47 and 101–143 | `FixedGridQuantization.ternary` has strict thresholds, with both ties at zero output. `unit_ternary_diagonal` gives equality of ranges. `unit_ternary_diagonal_minimum` proves an attained minimum for the actual diagonal matrices. |
| `TernaryAbsmax.lean` lines 41–124, `MultilevelAbsmax.lean` lines 81–95 | `matched_absmax_diagonal` proves the two-column losses on both positive-scale domains. `matched_absmax_multilevel` uses the identity gauge. The geometry declarations check the signed multisets and right Gram. Equal singular values follow mathematically. |
| `Uniform.lean` lines 75–98, `Copies.lean` lines 123–160 | `signed_uniform_grids` covers the gap and two loss regimes. `signed_copies` assumes oddness and signed outer factors. `scaled_copies` requires compatibility identities for the quantizers. |

* **Accuracy.** The source matches the written construction, including the separate zero case and the exact positive diagonal domain.
* **Correctness.** The inspected statements express the intended model. A source scan of the scalar directory and `Ternary.lean` returned no `sorry`, `admit`, `axiom`, `native_decide` or `unsafe` occurrences. Kernel certification and transitive axiom dependencies remain unverified in this review. The checkout had no built scalar modules. No Lean build or axiom audit ran here.
* **Elegance.** The scalar proof composes named constructions in the order of the paper. The separate interval and minimum theorems make the roles of the two counts and the target explicit.

The project guide lists the following full checks from `lean/` for a later clean build. The fixed-grid part of `ReplayTC.lean` covers matrix fixtures. It does not replay the scalar construction.

```sh
lake --wfail build FixedGridQuantization ManuscriptAudit
lake env lean -DwarningAsError=true CheckFixedGridQuantizationAxioms.lean
```

## Verification and reproduction

The following blob hashes were independently checked against the evidence revision. Both manuscript hashes match the result record.

| Git path | SHA-256 |
|---|---|
| `records/c6996cc8-c36b-422c-881b-dab42beecb1e.md` | `f82476e1a17905bc9409a138e03b03d03c91a8609dc99f1345f3dda092175284` |
| `records/b1d6efdb-b98d-4098-ade7-bac0da903949.md` | `d4a41e7e690f10cc75bfb3d2cdf071e8faefacc33eb5ee3c0068644d5d4d1298` |
| `drafts/fixed-grid-contraction-quantization.tex` | `05f183973c5c5f2450d5d3657bd506e9ab2e9baa3569de82800e5a0c90762d80` |
| `drafts/fixed-grid-contraction-quantization.pdf` | `145f3f147c96bdbe3286d1211bf10c2c97107bdefad6ac8c40a8c7b68c678d8d` |

For any listed path from the repository root use `git show 40977a929f31b931c4372f2c9e1d462c6d3c5b1b:PATH | shasum -a 256`, replacing `PATH`. The proof audit read the TeX. The PDF was hash-checked only.

From the directory containing the independent fixture and its log run

```sh
set -o pipefail
python3 -B replay_record.py | diff -u replay_record.txt -
```

Python 3.9.6 and 3.15.2 produced the same output. The first draft failed on Python 3.9.6 because it passed the `strict` option to `zip`. Explicit length assertions now support both interpreters. The final fixture uses only standard-library rational arithmetic and deterministic inputs. It enumerates the product sumset independently, constructs actual one- and two-dimensional matrices and their inverses, checks both inverse identities and the exact unrounded product, then compares the rounded loss to the alphabet bound. Four pairs of tie rules include lower, higher, toward zero and away from zero. Inputs include every adjacent sumset midpoint, overloads, zeros and asymmetric or one-sided grids. All 632 checks passed over 158 gauges with 32 zero contractions. In 38 checks the rounded output differed from the selected nearest sum while attaining the same minimum.

The replay also checked 27 signed uniform grids, six signed-copy cases, ternary channel boundaries on both sides of $\pm1/4$, eight matched range-preserving diagonal witnesses and 96 supplied-factor multilevel cases. These finite examples support the proof. No archived large run, model experiment, timing or published-source verification was repeated.

## Separate check of the proposed extension

To reproduce the supplementary tests from the same directory run

```sh
set -o pipefail
python3 -B replay_any_books.py | diff -u replay_any_books.txt -
```

Both Python versions also agreed on this log. The file checks 17 explicit $2\times2$ witnesses under four independent pairs of tie policies, including the omitted singleton and zero-factor cases. It directly enumerates the relevant code-vector products and compares the resulting lower bound with each witness. For 3,136 one-channel inputs and tie-policy pairs it compares all code pairs found by threshold sampling with a separate feasibility test. The latter expands pairwise nearest-distance inequalities. Multiplication of the right comparisons by the positive scale gives linear inequalities in that scale, with strictness determined by tie priority. The method tests the intersection including its boundaries. Sixteen final diagonal witnesses check the two examples, including the scale attainable only at a simultaneous tie. These checks are internal tests by the author of the extension.

## Scope and next question

The parent C criterion requires a calibration sketch with quantified error and work. C4 proves an optimum for one fixed-grid scalar output with free real changes of basis. Enumerating its sumset may be expensive. As framed in the repository's C page and manuscript, the wider [Sao et al. question](https://arxiv.org/html/2609.05641v1#S10) concerns finite-rate matrix products. This proof supplies no general answer for coupled outputs, adaptive ranges, correlated rounding or charged transform communication. The signed-copy corollary identifies special shared outer geometry. A useful next question is which other shared-output structures preserve the scalar repair without changing the other rounded products.

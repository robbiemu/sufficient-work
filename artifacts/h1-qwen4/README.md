# Does the bank-size condition hold in practice?

**Yes for the products tested.** The [third-edition theorem](../../drafts/shared-signs-from-a-table-or-circuit-v3.pdf) solves [Sao et al.'s Open Problem 2](https://arxiv.org/html/2609.05641v1#S10) for a fixed bank of $m\ge d$ vectors given a full table. This is a **constrained solution** with an application in the authors' experiments and in Qwen4. [H1 as written](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remains partially answered. [H](../../records/d336fd98-12cb-4c76-bc4c-04066172c4a8.md) also asks about low-bit output error. The [error measurements](layer-error.md) give positive and negative results even when the peak tests all pass.

The practical evidence concerns **a certified early exit**. It passed every table–bank pair below. Most passed with all positive signs. Here $T$ counts the calibration or test tokens the expert actually received. The experiment includes genuine initial violations, a slow fallback forced on purpose, and easier ways to get a fast answer on this hardware.

| Fixed input | Bank size | Bank configurations | Table–bank pairs passing | Needed one repair |
| --- | --- | ---: | ---: | ---: |
| [Sao et al.'s generators](#the-authors-experiments) | $m=2d$ or $11d/4$ | 199 | 398 / 398 | 2 |
| [Qwen4 shared down projection](#one-token-is-enough) | $d=512$, $m=2048+T$ | 5 | 20 / 20 | 5, all stress cases |
| [Routed down, both operands](#where-real-weights-needed-new-signs) | $d=512$, $1\le T\le67$, $m=2048+T$ | 484 | 968 / 968 | 18 |
| [Routed down, weights only](#where-real-weights-needed-new-signs) | $d=512$, $T=0$, $m=2048$ | 28 | 56 / 56 | 0 |
| [Eight selected experts together](#changing-the-direction-of-the-product) | $d=2048$, $m=8193$ | 2 | 4 / 4 | 0 |
| **Qwen4 total** | | **519** | **1,048 / 1,048** | **23** |

We tested each shared bank on four tables and each routed or wide bank on two. Of the 1,048 pairs, **992 contained both operands**. Fourteen routed experts received no calibration tokens. Two weight settings and two tables per expert gave **56 weight-only pairs**. All 18 routed repairs occurred in pairs with both operands. We count each pair once, excluding retries, control runs and separate activation-only probes. These tests reuse inputs and do not estimate how often the condition holds in other workloads.

## What this demonstrates

For an $M\times K$ matrix times a $K\times N$ matrix, take every left row and every right column. They all have length $d=K$. One sign vector must work on **both sides at once**. Reading the $K^2$ entries of the supplied table fits in the input budget when

$$M+N \ge K.$$

This includes square products and the usual low-rank case with inner dimension smaller than either outer one. It even includes a single token if enough weight vectors use that token. The count concerns the operands actually protected by the mask. Reusing the same weight vector as padding buys nothing.

Write $H=A/\sqrt d$ for a supplied array $A$ of signs. For power-of-two widths, the target from [Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7) is

$$
\frac{\|H\operatorname{diag}(s)x_i\|_\infty}{\|x_i\|_2/\sqrt d}
\le \sqrt{2\log(4md)} = \lambda
$$

for every nonzero input. Zero rows stay zero. We call this ratio the peak in RMS units. Orthogonality of $H$ makes the common rotation cancel in the product. The peak proof works even without orthogonality.

* **Guarantee.** The [proof](../../lean/WalshSigns/Scan/README.md) and [paper](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) give $\widetilde O(d^2+md)$ deterministic selection with setup in the paper's exact-real model. For $m\ge d$ that is the requested $\widetilde O(md)$. Even a polylogarithmic factor between $d$ and a smaller $m$ can be absorbed. The unrestricted small-bank question for arbitrary supplied tables remains open.
* **What ran.** Try all positive signs, check every row with the paper's rounded certificate, then protect up to $\lceil m/d\rceil$ failed vectors per round. Recompute a common mask on the accumulated list and recheck the **entire** bank. The [integer rule](fallback.md) guarantees the selected rows pass. The [cost argument](algorithm.md) charges reading, normalizing, packing, selecting and checking at most four candidates within the same exact-real budget. No structural information about the table enters selection.
* **Where the distinction matters.** The [paper's walk](../../drafts/shared-signs-from-a-table-or-circuit-guide.md) would preserve the bound after four failures. Even at $d=64$, $m=128$, its schedule takes about $2.18\times10^{99}$ outer steps. We did not implement or time it. The width-512 code then runs a full $O(md^2)$ coordinate selector. A [fixed 128-row example](evidence/controls.json) really does require that fallback. The wider and binary64 test code would report failure instead. No measured application needed either path. The new code has computational checks and written arguments. The existing Lean proof covers the theorem.

## Try a real rejection

Run from the repository root with Python 3.11 or newer. No dependencies, internet access or model files are needed.

```sh
python3 -B artifacts/h1-qwen4/demo.py
python3 -B artifacts/h1-qwen4/verify.py
```

[The demonstration](demo.py) uses the balanced binary64 factors from the authors' general-gauge trial 21 and our non-Walsh table of order 64. Right column 35 is vector 99 after the 64 left rows, counting from zero. With all positive signs its peak is **4.578173** against **4.560089** allowed. The integer test rejects it too, 52,119 against 51,866.

Recompute the signs using that single column. Its peak drops to 1.777362. The [worked example and plot](../../drafts/shared-signs-from-a-table-or-circuit-guide.md#9-what-ran-in-practice) show why the remaining checks matter. The peak rose for 55 vectors. Column 41 now sets the maximum at **3.664209**. The whole-bank integer maximum is 41,715. The script uses the exact binary fractions, encloses the logarithm between rationals, reconstructs both masks and checks all **4,096** product entries by integer equality after canceling the shared denominators. Protecting one column suggested a mask. Rechecking the other 127 vectors established that it worked.

The [second command](verify.py) verifies the archived inputs, results and failure decisions. For the sources, full replay and independent checks see [reproduction](reproduce.md).

## The authors' experiments

We ran the [released generators and comparisons](https://github.com/piyush314/gauge-floors/tree/da2aa53827d51f6341f6449f0464020d780dd8f8/experiments) for [Section 9](https://arxiv.org/html/2609.05641v1#S9) at seed 20260723. These are reconstructions with the authors' code. Against the released CSVs the largest relative differences were below $2.50\times10^{-12}$ in the leading objective and $3.02\times10^{-11}$ in coherence. We kept the factors in binary64 throughout.

* 151 square cases use $K=64$. There are 50 trials each of spiky, dense-diagonal and general-gauge factors, plus the fixed comparison. Use the balanced factors and the released deterministic baseline.
* 48 rectangular cases use $M=3K/2$ and $N=5K/4$, eight trials at each of $K=16,32,64,128,256,1024$. Use the authors' already balanced construction and their seeded randomized baseline.
* For **each** case supply the Sylvester array and a second array as raw entries. The second uses an order-32 Paley factor except at order 16, where it uses a switched doubling. At each order the binary ranks of the dephased arrays differ, ruling out equivalence by sign changes and row and column permutations. See [the design](benchmark.md), [trial data](evidence/sao.json) and [independent replay](evidence/saoaudit.json).

All 398 selections passed with no more than one repair. The largest relative Frobenius change of the balanced product under the rotation was below $8.41\times10^{-16}$. The two repairs both corrected genuine peak violations. In the authors' squared units, the limit is 20.7944 for these square $K=64$ cases.

| Family and zero-based trial | Table | Initial squared peak | Final squared peak |
| --- | --- | ---: | ---: |
| Dense diagonal 10 | Walsh | 21.5250 | 12.3609 |
| General gauge 21 | Paley × Walsh | 20.9597 | 13.4264 |

The authors' single randomized draws in the rectangular sweep exceeded the target on trials 0 and 2 at $K=1024$. Their squared peaks were 34.17 and 40.09 against 32.52. A randomized algorithm can check and retry. These two misses concern the saved draws only.

**Cost and quality point in different directions.** On the single fixed $64\times64$ comparison, median warm times on one Spark CPU core were 28.435 ms for the released deterministic implementation, 0.970 ms for packed selection, 0.287 ms for the same decisions checked densely and 0.113 ms for one checked random draw. This example passed with all pluses. All eight random draws passed as well. [Timing code](sao.py) includes table construction, a mask and a peak calculation after balancing, with a warmup and eight rotated rounds. The public routine also solves with an identity transform and measures norms after rotation. The other arms use the original norms. These are implementation times on one easy instance.

On that same example the equal-bit leading objective divided by the nuclear floor was **6.044** for the public routine, **7.020** for our Walsh choice and **6.744** for our alternative. Lower is better. Over the 100 dense-diagonal and general-gauge cases, median paired ratios to the released routine were 1.089 and 1.086 respectively. Each table improved on the public routine just once. The spiky cases tied at one. Satisfying the theoretical peak bound leaves considerable freedom in this objective.

## One token is enough

The first shared expert in [Qwen4-35B-A3B](https://huggingface.co/Qwen/Qwen4-35B-A3B/tree/c93e56b88723044caa5fb44d752795e41f7a0cc8) computes its down projection on a 512-wide gated activation. We ran the causal prefix through this site using the published BF16 checkpoint widened to FP32. The bank includes 2,048 distinct output channels. With one token the bank already has 2,049 vectors. An activation-only test with that token has just **one** vector and falls outside the large-bank condition.

The [first plan](plan.md) uses five known banks per table. Select separately for one token, 576 calibration tokens and 1,728 tokens in each of news, documentation and C. The tables are [Walsh](evidence/walsh.json), [Paley-128 × Walsh-4](evidence/paley.json), [mixed recursive doubling](evidence/mixed.json) and [a stress case](evidence/aligned.json) aligned to the signs of the first calibration vector. Their dephased binary ranks are 9, 65, 197 and 197. Selection sees only the entries. Orthogonality is checked separately. See [the table definitions](tables.py) and [independent check](evidence/bankcheck.json).

All 15 ordinary table–bank pairs passed with all positive signs. On the aligned table **all 576 calibration activations** failed the initial rounded test. Protecting just the first six and rechecking all 2,624 vectors reduced the actual peak from 10.3121 to 5.1349 against 5.5672. Each of the other four aligned banks also needed a single repair. One fixed random draw (seed 104729) passed all 20 pairs. The 12 separate activation-only probes at 1, 512 and 576 vectors passed as well.

**Calibration time in milliseconds.** One pinned CPU core, first packed call after common setup, then warm medians of five rotating rounds. Every timed selector reads the supplied table, normalizes the bank and checks the candidate. The packed methods build their columns on every call. The full coordinate selector uses the cheaper dense check.

| Supplied table | First packed | Warm packed | Full coordinate | Same rule, dense check | Random, packed check | Random, dense check |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Walsh | 360.12 | 346.72 | 945.49 | 26.77 | 350.05 | 27.26 |
| Paley product | 361.87 | 347.00 | 947.21 | 26.80 | 349.97 | 27.27 |
| Mixed | 362.28 | 347.38 | 946.74 | 26.83 | 349.95 | 27.39 |
| Aligned stress | 706.17 | 696.15 | 946.55 | 50.80 | 350.45 | 27.05 |

The [first plan's practical test](plan.md) passes. On a machine the wide registers cost time. The dense version was faster on all four tables and made identical decisions, including the rejections. The dense verification has cubic cost at $m=d$ under ordinary matrix multiplication. Prefer it at these measured sizes if elapsed time is the objective.

Common setup was separate. Loading the library took 1.4 ms, reading captured inputs about 10 ms, generating example tables 7.6 ms, checking orthogonality and rank 4.8–6.9 ms and assembling the calibration bank 0.30–0.33 ms. Multiplying both operands by the signed table took about 22 ms. That clock stopped before division by $\sqrt d$, coding or multiplying the transformed factors. The [logs](evidence/walsh.json) separate these stages. None of these clocks includes running the model prefix, downloading weights or an inference loop.

## Where real weights needed new signs

The [routed test](followup.md) included all 256 experts in block zero. Each received only its actual top-eight routes. We kept the same BF16-prefix hidden states and routing while substituting [FP8 checkpoint](https://huggingface.co/Qwen/Qwen4-35B-A3B-FP8/tree/96ea0a8503cae69ab63ba4710bce595e50d2998e) expert weights reconstructed in FP32 from E4M3FN and $128\times128$ block scales. These are two sets of weights on the same incoming data. We did not run the native FP8 model.

| Expert weights | Table | Banks | Initial actual violations | Repairs | Final failures |
| --- | --- | ---: | ---: | ---: | ---: |
| BF16 | Walsh | 256 | 5 | 5 | 0 |
| BF16 | Mixed | 256 | 3 | 4 | 0 |
| FP8 reconstructed | Walsh | 256 | 5 | 5 | 0 |
| FP8 reconstructed | Mixed | 256 | 4 | 4 | 0 |

All 18 repairs were triggered by weight vectors. Two cases explain why it matters to keep both peak readings.

* [Expert 29](evidence/expert0.json), mixed table, received seven calibration tokens. Its weight for output channel 1,423 is row 1,430 of the joint bank. With a limit of 5.5232 the peak went from **5.7991 to 5.4954** on BF16 and **5.7971 to 5.1879** on reconstructed FP8. We retained the masks for 81 later visits.
* [Expert 109](evidence/expert96.json), mixed table, BF16, reached **5.522962** against **5.523776**. It met the target. The rounded integer peak 590,280 exceeded the conservative cutoff 589,902. The repair was safe and unnecessary for the original inequality. At the other precision the initial peak really was too high at 5.542104.

There were 4,608 calibration routes, with median 16 visits per expert. Fourteen experts had **weight-only** banks. Eleven of those received a total of 113 visits later. The [independent audit](evidence/routeaudit.json) checked all 1,042 bank and candidate combinations. At the original per-expert limits there were zero later peak violations in 41,472 routes for each table and weight setting. The same 5,184 positions supply those routes each time.

## Changing the direction of the product

The eight experts chosen for the first scored token all see the same 2,048-wide input. Concatenating their gate and up maps gives 8,192 real output channels. The joint bank of 8,193 qualifies. A single expert in isolation gives $1+1024=1025<2048$, outside the simple sufficient condition, though still within a factor two of the width.

[Both tables and both sets of weights](evidence/wideaudit.json) passed immediately. The largest peak was 5.4180 against 6.0037 and relative product errors were below $1.13\times10^{-15}$. The 65,536-bit packed check took 13.36–13.51 seconds, compared with 1.19–1.20 seconds for the dense version. These were ordered single calls. This rules out recommending our implementation for per-token selection.

## How far the result goes

A short description suitable for citing is

> For arbitrary explicitly supplied Hadamards we obtain the requested deterministic peak guarantee in near-linear exact-real time, including preprocessing, for fixed banks with at least as many vectors as coordinates. A certified early exit worked on products reconstructed from Sao et al.'s experiments and on Qwen4 expert projections, including cases requiring new signs. The unrestricted small-bank case remains open.

For the [project map](../../investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), a scoped marker could read **H1 · fixed banks, $m\ge d$**. The entire H criterion would overstate this evidence. A mask chosen today gives no uniform guarantee for tomorrow's input. For example, giving a Walsh transform its own chosen sign vector as the next input produces a peak of $\sqrt d$ in RMS units. And even on a known bank, lowering the peak can increase rounding error.

The useful combination is to spend a small repair budget **before** a rejection, so that the signs can help quantization and still be checked on all inputs. The [frozen-mask experiment](layer-error.md) tests exactly that proposal. A next test would freeze the same six-row rule on other layers before examining their errors. A separate mathematical question is how to get a comparable all-input guarantee with short machine words or with genuinely small arbitrary banks.

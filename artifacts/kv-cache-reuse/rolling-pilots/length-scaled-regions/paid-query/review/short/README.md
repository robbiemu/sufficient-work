# Independent review of the 16K comparisons

I support the short-history claims in [the 16K replay](../../short.md) for the [reviewed revision](inputs.sha256). Under [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md), the useful result is a paid output certificate on the same four BF16 queries and dense attention inputs. **The short branch buys every first-string line.** It makes no whole-region skip. This review covers those comparisons and the change to the issuing path. It leaves the other proposed indexes outside its scope.

## Prices and decisions

I read the [oracle](../../oracle16.py), [live branch](../../short.py) and [pairing harness](../../short_walk.py). [check.py](check.py) uses only the standard library. It joins 1,152 pairs to the frozen [walks](../../../dyadic/evidence/walk/) and [source records](../../../dyadic/evidence/source/). Each p95 below is the 365th lowest of 384 whole-call sums, in bytes. Joint K/V excludes a common 128 B norm on each side. The priced column adds the candidate's random-source charge, rounded per call to 128 B. Split receives the tape for free.

| Window | Dense exits | Oracle | Short | Short priced | Split |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 | 1 | 947,200 | 1,649,408 | 1,668,352 | 1,675,904 |
| RULER | 1 | 984,576 | 1,725,440 | 1,745,152 | 1,761,920 |
| Nested | 4 | 1,148,672 | 1,814,656 | 1,835,648 | 1,854,720 |

With source included, the p95 margins are 7,552 B, 16,768 B and 19,072 B. These are differences of separate percentiles.

The oracle grants the exact maximum weight among eligible keys in each aligned four-row block, excluding the retained sink. It keeps the original metadata price, grid and reached levels. For every hit, its own weight already exceeds or equals its threshold times its mark. The group maximum must pass too. The observer checks separation of directed endpoints on the full tape. This is a diagnostic price without source or manufacturing cost. It does not demonstrate that a paid index can deliver that maximum.

For \(m\) sealed rows there are \(m/128\) pages. The short reader retains a 128 B descriptor, 33,024 B basis and bit layout, 512 B rails per page and four radius bytes per page rounded once to whole lines. It removes \(2,688+4m\) bytes of phase and node purchases and buys \(32m\) first-string bytes. First-line sets changed on 46, 36 and 22 calls. All second-string row and line hashes, raw K and V hashes, output digests, guards and reached check counts agreed. At all 12 detailed checkpoints I replaced only the proposal counts, first-string traffic and metadata prices in the frozen stage records. The resulting hashes matched the short transcripts including every hit and heavy digest and gate decision.

I reconstructed every seal from page geometry and split payload extents, retaining all writer phases, partial-line reads, the 12-phase merge at 16,384 sealed rows, appends and norms. With the [deferred schedule](../../../dyadic/deferred.md) at visible lengths of at least 16,384, priced fused savings were **25,518,208 B** and **27,916,672 B** on the separate 16K histories. Across all six separate histories the saving was **351,145,728 B**. The single carried history saved **167,449,088 B** over 388 publications. The nested 16K row above belongs to this history.

## Why the certificate transfers

A validated centered coordinate has magnitude at most 1,024. A group norm is at most \(1024\sqrt{32}<8192\). The zero template with unit diagonal therefore gives a valid bound using only local constants. The pre-mark grid uses the same lower mass. Its terminal eligibility can change with the upper bounds.

The unit proposal band exposes every eligible row without a stochastic gap. At either depth, the OR of active heads' survival tests is nonincreasing in the mark. Agreement at both endpoints fixes the decision. Ambiguity buys further digits of the same mark. Every exact trial obtains its full rounded word, and ambiguous comparisons still refine the original uniform. The offline compiler transposes requested digits of the affine conditional marks into a forward stream. In deployment the reader can consume fresh independent bits directly.

The [existing gate proof](../../../dyadic/proof.md) applies to this reader's own preassigned grid. Five early levels spend \(20/400\) in total. When the terminal is enabled, the budget is \(20/480+4(10004)/2^{23}<0.05\). Thus the chance that any emitted FP32 vector misses dense attention by more than 5% of its original weighted value RMS in Euclidean norm is at most 5% per fixed call with fresh bits. Dense recovery keeps the sunk purchases. Ordinary unopened mass remains separate.

## Two boundaries

[witness.py](witness.py) runs 192-row BF16 examples with one sealed page. It checks the compiled prefixes against conditional tape intervals, brackets the masks and first entries independently, and checks the candidate words against FP32 rounding midpoints. It also prices the true maxima from the original coordinates. An outage after one 64-bit purchase retains the source line and the first-string pass on dense recovery.

* With the first coordinate as template, the same stops \((2,3,3,3)\) and outputs still cost nine more second strings and three more original keys at rows 24, 100 and 112. Equal final addresses on the native panels are empirical.
* Let the two active coordinates of the template be \((1,1)\), each query \((16,16)\) and the pool keys alternate between \((-24,0)\) and \((0,-24)\). Give the pool unit values and retain only zeros. The original upper weight near \(1.82\times10^{-15}\) arms the terminal and all heads stop there. The short bound above one disables it. The same tape then leads to grid exhaustion and 136,192 B of joint traffic.

## Reproduction

From the repository root with assertions enabled, I used CPython 3.12.10 and NumPy 2.5.5 for the fixtures. The compact records contain digests. I did not regenerate the full native traces, independently decode every native wire or measure latency.

```sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
(cd "$P" && shasum -a 256 --check review/short/inputs.sha256)
python3 -B "$P/review/short/check.py"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B "$P/review/short/witness.py"
```

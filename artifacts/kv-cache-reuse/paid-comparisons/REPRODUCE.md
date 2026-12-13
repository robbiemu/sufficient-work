# Reproduce the integrated comparison

Use an assertion-enabled CPython 3.12 from the repository root. Keep the public artifact directories read-only during a replay. Choose a new scratch directory outside the checkout for each output. The [evidence guide](README.md) explains which guarantee each check addresses.

## Check the checkout

```sh
A=artifacts/kv-cache-reuse/paid-comparisons
L=artifacts/kv-cache-reuse/li-k-search
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$A/verify.py"
python3 -B scripts/check_manuscript_coverage.py
ruby scripts/build_map.rb --check
python3 -B scripts/render_research_coverings.py --check
```

The first command uses the standard library. It checks the original [manifest](archive/b2b8b29/DEPOSIT-SHA256SUMS), the 120 current research manifests with 5,285 entries, the [paid-query report](../rolling-pilots/length-scaled-regions/paid-query/reproduce.md), the new evidence and all four price tables. It also repeats the [delivered integration checks](../li-k-search/review/round-integration/review.md), the arithmetic counterexamples and the independent ledger against 15 generated calls and 5,760 native call receipts. A receipt check can verify recorded prices and compare decision digests. It cannot recover missing operands from those digests.

For the CPU fixtures and independent checks on original Qwen words, use CPython 3.12.10 with NumPy 2.5.5. The numerical checks exercise the dictionary, growing-precision, packing and rounding fixtures. They also replay the two opposing examples from a cold start, reconstruct all 960 bills and [check both targets on all 1,920 returned vectors](both-tests.md). The complete check can take several minutes on one CPU core.

```sh
python3 -B "$A/verify.py" --numerical
python3 -B "$A/rounding/check.py"
```

The [new rounding check](rounding/review.md#reproduction) is separate from the archived numerical verifier. It uses rational enclosures, direct row sums and nearest-word comparisons on 14,171 range replies and 640 FP32 words. It also checks the 2,048-row guard counterexample. The [Li enumeration review](li-math/enumeration-review.md#verification) lists the 13 portable receipt comparisons.

To check the proof itself, use the [Lean build, axiom audits and three replays](../../../lean/KVReads/Halfspace.md#reproduce-the-checks). They require no model capture. The end-to-end test calls the chronological writer and attention reader, then independently checks cutoffs, sums, costs and FP32 words in Python. The [source manifest](../../../lean/HALFSPACE-SHA256SUMS) covers the original proof and the exact v2 paper. The [transfer review](../../../records/9ee7a1fb-dad7-4329-a601-5ca4a935acc0.md) pins the two additional files that check the line count against visits and storage.

To rebuild the [integer-halfspace PDF](../../../drafts/certified-attention-from-integer-halfspace-sums-v2.pdf) in a fresh scratch directory with TeX Live, including TikZ and `needspace`, run the following from the repository root.

```sh
OUT_PDF=$(mktemp -d)
SOURCE_DATE_EPOCH=1797091200 FORCE_SOURCE_DATE=1 TZ=UTC \
  latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error \
  -outdir="$OUT_PDF" drafts/certified-attention-from-integer-halfspace-sums-v2.tex
```

The PDF document ID can change with the output directory. On a clean local rebuild, all other bytes matched. Typesetting can vary with the TeX installation. The [result record](../../../records/904c501e-4f4b-45d0-b388-73bcb722b718.md) pins the deposited source and PDF.

The [Li paper](../../../drafts/certified-candidate-generation-for-li.pdf) has its own [build, axiom audit and five replays](../../../lean/KVReads/Li.md#reproduce-the-checks) and [manifest](../../../lean/LI-SHA256SUMS). These checks need no model or GPU. To render Section 11, TeX reads the [Lean example](../../../lean/KVReads/Li/Example.lean) directly. Run from the repository root with TeX Live, TikZ, `fancyvrb` and `latexmk`.

```sh
OUT_LI=$(mktemp -d)
latexmk -pdf -halt-on-error -interaction=nonstopmode \
  -outdir="$OUT_LI" drafts/certified-candidate-generation-for-li.tex
cmp "$OUT_LI/certified-candidate-generation-for-li.pdf" drafts/certified-candidate-generation-for-li.pdf
```

The comparison was byte-identical with the same TeX Live 2026 installation. Other installations can vary.

The [second Qwen review](qwen-audit/unit-check.md) independently decodes the selected append frames and checks the original weights with Decimal enclosures. [Its script](qwen-audit/unit-check.py) runs as part of `--numerical`. The [all-call review](qwen-audit/joint-check.md) separately recovers the gate inputs before dense observation and checks the rounding of all 245,760 FP32 words. Its [independent program](qwen-audit/joint-check.py) is included in the same command.

The [earlier Li review](li-math/window-check.md) identifies the [seven reviewed files](li-math/revision.sha256). The [earlier arithmetic checks](../li-k-search/REPRODUCE.md#short-independent-arithmetic-checks) include the shallow geometry, adaptive stops and finite issuers. These checks do not instantiate the high-dimensional geometric compiler.

## Replay the SmolLM3 histories

The [original protocol](../rolling-generalization/capture/README.md) and [native setup](../rolling-pilots/length-scaled-regions/paid-query/reproduce.md#native-replay) describe the inputs. Use CPython 3.12.10, NumPy 2.5.5, zlib 1.3.1 and the authenticated archives. The six separate folders under `RAW` contain their published Metal BF16 words in `layer_17.npz` and matching `manifest.json`. The carried history under `NEST` contains the distinct CUDA `nested.npz` and `nested.json`. The archives stay outside Git. A model name or another backend’s output cannot substitute for these checksums.

```sh
OUT=$(mktemp -d)
python3 -B "$P/split_pack_walk.py" "$RAW" "$OUT" --nested "$NEST" --redraws
python3 -B "$A/verify.py" --raw "$RAW" --nested "$NEST" --live "$OUT"
```

The [six-history audit](split-audit/split-check.md) independently verifies the SVG, the two observations setting the narrowest 16K redraw margin and the PG-19 lifetime reversal. With the captures supplied, the [numerical probe](split-audit/split-probe.py) checks hit and heavy masks, entry levels and actual trial words on 66 reached head-level tests from five calls. It uses binary64 as a diagnostic on these inputs.

The [carried-history audit](split-audit/carried-check.md) independently checks all twelve writer checkpoints, including 125 seals in the first gap and 253 in the second. With the authenticated inputs the same command compares 48 returned checkpoint vectors with binary64 dense attention. The two review notes also give commands for replaying 25 selected calls through the original driver.

The live command uses the published seed rule and replayed primary tapes. Each of the three short histories also runs draws 1 and 2 directly from the public [seed formula](../rolling-pilots/length-scaled-regions/paid-query/split_pack_walk.py). The verifier requires the fresh result of every call, packet, stop, digest, guard, fallback purchase and history to match. It independently encodes the split packets and checks their rank extents against the receipts. A different zlib version may change both bytes and costs.

We ran the unmodified driver in separate CPU processes using one `--case` per history and combined the six independent primary ledgers with the same sums as the public driver. No carried window runs in isolation. The evidence files are gzip-compressed JSON. For a short check of the decisive PG-19 fallback, use a fresh output directory.

```sh
SPOT=$(mktemp -d)
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --case pg19-65536 --offsets 230
python3 -B "$A/split-audit/native_ledger.py" "$SPOT" --case pg19-65536 --offsets 230
```

The optional MPFR audit in the [native setup](../rolling-pilots/length-scaled-regions/paid-query/reproduce.md#native-replay) independently checks the original numerical observers and short-path fixtures. The four-arm driver itself needs no model forward.

## Replay Qwen from the deposited words

The delivery includes the original Qwen BF16 arrays and exact source texts. Use a Linux CPU, a C99 compiler and a Python with NumPy 2.3.5 and **runtime zlib 1.3.2** for byte-identical whole frames. The deposited environment used CPython 3.12.16. We used CPython 3.12.3 on Linux AArch64 for the following reader checks. These commands use the existing capture and do not fetch a model.

```sh
QOUT=$(mktemp -d)
unset SNAPSHOT
export PY=$(command -v python3) PYTHON_FOR_REVIEW=$(command -v python3)
"$PY" -B -c 'import zlib; assert zlib.ZLIB_RUNTIME_VERSION == "1.3.2"'
sh "$L/seal-boundary/reproduce.sh" "$QOUT/reader"
sh "$A/qwen-audit/verify-boundary.sh" "$QOUT/reader" "$QOUT/ports"
```

The first wrapper reproduces the original 960 cold requests and compares the deterministic rows, streams, decisions and accounting. Allocation peaks can vary. The second uses the deposited independent implementations on all three layers, including the freshly built physical frames. It uses the [archived model-forward receipt](../li-k-search/review/seal-boundary/native.json) only as an input for the prefix overlap and lifetime check. See [model-forward requirements](../li-k-search/REPRODUCE.md#reproduce-the-native-model-forward) for the distinct AVX512 CPU, checkpoint and environment constraints. We did not regenerate the PyTorch forward.

## Earlier controls and input provenance

With the same Qwen interpreter and its environment first on `PATH`, the following independent CPU checks also reproduced. The first two locate the root with Git and manage their own temporary files.

```sh
sh "$L/review/aggregate-mass/reproduce.sh"
sh "$L/review/small-scratch/reproduce.sh"
sh "$L/review/append-fine/reproduce.sh" "$QOUT/append"
sh "$L/review/finer-cap/reproduce.sh" "$QOUT/finer"
```

The Qwen texts include the notices in the Project Gutenberg editions of [Alice](../li-k-search/native-screen/capture/gutenberg-11.txt) and [Sherlock Holmes](../li-k-search/heldout-native/capture/gutenberg-1661.txt). The [CPython 3.12.0 text](../li-k-search/aggregate-native/capture/cpython-v3.12.0.txt) comes with its [license](../li-k-search/aggregate-native/capture/sources/LICENSE). The public checkout contains the Qwen reader inputs. The separate SmolLM3 operands and model weights are outside this deposit.

## Preserve the evidence while the map evolves

The [delivered commit](https://github.com/robbiemu/sufficient-work/commit/b2b8b29e785c4f17bef5d6ee827acde73e188201) recorded the then-current catalog and K page in its deposit manifest. The [current manifest](../li-k-search/DEPOSIT-SHA256SUMS) names the byte-identical [catalog](archive/b2b8b29/catalog.json) and [K page](archive/b2b8b29/K.md.snapshot) under this directory. The verifier compares the manifests entry by entry, permitting just those two substitutions with unchanged digests. Map checks still run on the live catalog and pages. All earlier result and review records keep their original targets.

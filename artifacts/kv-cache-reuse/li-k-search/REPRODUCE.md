# Reproduce the Li/K research round

The [scientific synthesis](README.md) states the claims and their limits. This page explains how to check the deposited bytes and choose a replay. The [final independent integration review](review/round-integration/review.md) checks the complete synthesis, the original K3 ledger and the new native comparisons. The original PR18 repair has its own [verification protocol](../rolling-pilots/length-scaled-regions/paid-query/README.md); the extended research is a separate branch of evidence.

## Check the deposit first

From the repository root:

```sh
python3 -B artifacts/kv-cache-reuse/li-k-search/verify_deposit.py
ruby scripts/build_map.rb --check
```

The first command uses only the Python standard library. It validates each current SHA-256 manifest against its declared path base. Most manifests use repository-root paths; a documented list uses paths relative to the manifest directory. Four original absolute capture paths resolve to identical deposited files. Historical manifests identify their archived revisions and are retained without pretending that their old path names describe the current tree. Use `--json` for each manifest's verified-entry count and path base, plus the aliases, archived manifests and failures.

The local integration used Python 3.12.16, NumPy 2.3.5, zlib 1.3.2 and Ruby 3.3.14. Keep Python assertions enabled. Native arithmetic checks additionally require a little-endian host and a C99 compiler named `cc`. Allocation peaks can vary across processes; exact words, decisions and serialized byte bills are the reproducibility targets.

Invoke a virtual environment through its `bin/python` path. The continuation's initial shell wrapper dereferenced that executable symlink, selected the base interpreter and failed to import PyTorch. The corrected wrapper preserves the executable path; its [original failure and regression checks](seal-boundary/README.md#reproduction) remain deposited. This packaging correction leaves every frozen numerical input and result unchanged.

## Short independent arithmetic checks

These checks do not load a model. They exercise finite witnesses and exact or directed arithmetic supporting the mathematical arguments. They are not an implementation of the enormous general dimension-128 geometric compiler.

```sh
set -o pipefail
study=artifacts/kv-cache-reuse/li-k-search
python3 -B "$study/review/shallow-lemma/check.py" | diff -u "$study/review/shallow-lemma/receipt.json" -
python3 -B "$study/review/shallow-core/stopped.py" | diff -u "$study/review/shallow-core/stopped.json" -
python3 -B "$study/review/shallow-core/physical.py" | diff -u "$study/review/shallow-core/physical.json" -
python3 -B "$study/review/shallow-issuer/check.py" | diff -u "$study/review/shallow-issuer/receipt.json" -
python3 -B "$study/review/rational-values/check.py" | diff -u "$study/review/rational-values/receipt.json" -
python3 -B "$study/review/compact-format/check.py" | diff -u "$study/review/compact-format/receipt.json" -
python3 -B "$study/review/adaptive-history/check.py" | diff -u "$study/review/adaptive-history/receipt.json" -
python3 -B "$study/review/root-integration/orientation.py" | diff -u "$study/review/root-integration/orientation.json" -
```

The accompanying proofs specify the real-number model, source widths, threshold encodings, independent random marks and output representation. No new Lean formalization is claimed. The ordinary geometric construction, shallow construction and numerical issuers have separate independent reviews; passing these finite checks does not replace those proof audits.

## Replay native decisions from the archived words

All native Q/K/V arrays needed by the reader experiments are in this repository. Reader-only replays require Python, NumPy and the C compiler, but do not require a model download, GPU or Hugging Face session. They operate on original BF16 words and compare actual FP32 output words. Full panel replays include multiple policies, dense accuracy observers and codec trials, so they are substantially longer than the arithmetic witnesses.

| Study | What to run or read |
| --- | --- |
| Initial global-order and projection failures | [Native screen and commands](native-screen/README.md), [independent review](review/native-screen/review.md) |
| Progressive local packets and complete certificates | [Native packet study](local-envelope/README.md), [independent source-port and boundary checks](review/local-envelope/review.md) |
| Separate Sherlock Holmes text | [Frozen transfer](heldout-native/design.md), [independent reader commands](review/heldout-reader/review.md) |
| Residual moments on Alice and CPython | [Independent aggregate replay](review/aggregate-mass/reproduce.sh), [full review](review/aggregate-mass/review.md) |
| Stronger whole-key compression | [Independent C frame audit and commands](review/key-codecs/review.md) |
| Compact chord and quadratic certificates | [Independent full replay](review/small-scratch/reproduce.sh), [all decisions and placement limits](review/small-scratch/review.md) |
| Consecutive decode workload and append full K | [Author reader-only instructions](decode-workload/README.md#reproduction), [independent native, source-port and accounting commands](review/decode-workload/review.md#evidence-identities-and-reproduction) |
| Immutable fine-index blocks | [Author format and commands](append-fine/README.md), [independent codecs, original-row decisions and lifecycle costs](review/append-fine/review.md) |
| Full eight-bit coordinate-cap control | [Independent full replay](review/finer-cap/reproduce.sh), [native bounds, original words and complete costs](review/finer-cap/review.md) |
| Continued native queries across two publication boundaries | [Registered schedule and author replay](seal-boundary/README.md#reproduction), [independent native, frame, source-port and lifecycle audit](review/seal-boundary/review.md) |

The aggregate and compact review wrappers create fresh temporary output directories and compare their complete receipts with the deposit. For example:

```sh
sh artifacts/kv-cache-reuse/li-k-search/review/aggregate-mass/reproduce.sh
sh artifacts/kv-cache-reuse/li-k-search/review/small-scratch/reproduce.sh
```

The wrappers deliberately include independently implemented arithmetic and separate source access checks. Some later audits reuse earlier independently reviewed primitives; their input manifests and disclosures identify those dependencies. This is layered validation, not a claim that every review reimplemented every primitive from scratch.

The declared backing-byte boundary includes serialized index and original source accesses. Working arrays, allocation peaks, codec trials and writer arithmetic are reported separately. Those resources must not be silently interpreted as zero-cost or as measured physical DRAM traffic. Ordinary omitted-mass and weighted-RMS results are separate executions with separate stopping gates.

The native example distinguishing the two accuracy contracts has a short separate arithmetic replay. It uses NumPy to load the original BF16 arrays, exact Python-integer dots and directed Decimal enclosures; it does not run a model or import the reader's arithmetic:

```sh
set -o pipefail
root_checks=artifacts/kv-cache-reuse/li-k-search/review/root-integration
python3 -B "$root_checks/native_contracts.py" | diff -u "$root_checks/native_contracts.json" -
```

The continuation preserves all 96 measured whole-prefix KZ01 frames through self-contained lossless delivery bundles. The delivery format reconstructs the original measured files; their full aligned lengths remain charged to the experiment. Extraction requires the pinned C codec, NumPy and zlib 1.3.2, but no model, capture archive or external initial K prefix:

```sh
study=artifacts/kv-cache-reuse/li-k-search
temporary_frames=$(mktemp -d)
python3 -B "$study/seal-boundary/frame_bundle.py" \
  "$study/seal-boundary/results/layer-00/full/whole-frames.bundle" \
  --extract-to "$temporary_frames"
```

The [delivery definition](seal-boundary/accounting.md#lossless-delivery-of-whole-prefix-frames), [standalone author check](seal-boundary/transport-check.json) and fresh continuation review distinguish delivery storage from experimental compression.

## Reproduce the native model forward

The capture audits require the pinned `Qwen/Qwen3-0.6B` snapshot at revision `c1899de289a04d12100db370d81485cdf75e47ca`. The model files are external inputs, not duplicated into the repository. Capture manifests pin all nine tokenizer/model/configuration files by SHA-256. The recorded environment uses CPU PyTorch 2.7.1, Transformers 4.51.3 and tokenizers 0.21.4, with four intra-op threads and one inter-op thread. Capture scripts enforce their recorded environment and run offline once those files are present.

Use the [initial capture guide](native-screen/README.md), [CPython capture audit](review/code-capture/review.md), [consecutive workload audit](review/decode-workload/review.md#evidence-identities-and-reproduction), or [publication-boundary audit](review/seal-boundary/review.md) for the exact corresponding command. Supply a local snapshot path; do not infer a different checkpoint from the model name alone. The auditors intercept actual native scaled-dot-product attention inputs, verify causal masks, and compare the returned cache. They do not treat a synthetic reconstruction of Q/K/V as a model-forward reproduction.

The consecutive workload follows one dense teacher-forced history. Its alternatives consume the same captured history offline; later queries do not feed back the approximate outputs. The two texts used by the compact reader retain the same model, selected layers and two shared heads. These protocols do not rerun the original 256-call K3 pinned-trace experiment or supply the missing original SmolLM3 Metal/CUDA archives.

## Read freezes, corrections and negative results correctly

Registration times identify when a policy, dataset or comparison was fixed within this session. Alice is development data. Holmes was a separately selected text for the local-packet reader. CPython was a frozen-policy transfer whose earlier results informed later follow-ups. The consecutive workload extends that same CPython history. These distinctions limit claims about independent generalization.

Some reviews pin an exact earlier synthesis copy. Those copies preserve the bytes that were reviewed; their relative links have the original synthesis directory as their base. Navigate through the current [synthesis](README.md) or the individual study pages when following links. A review of an archived copy is not a review of subsequently added conclusions.

The record format retains earlier UUIDs and evidence when a claim is corrected. Archived failing arithmetic, unsupported-width fixtures, losing native policies and stronger comparator results are part of the deliverable. A preserved source file may retain a harmless final blank line because its byte identity is already pinned. Checksum success establishes file identity; the linked derivations and replay receipts establish the narrower scientific conclusions.

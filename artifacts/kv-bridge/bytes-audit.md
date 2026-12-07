# Independent review of the retrieval byte ledger

I replayed all 256 frozen six-head calls from the seventh near-32K BF16 panel. The capture manifest hash was `dc42f933d03bc98b079a2dc893b69e333a1761838c9452f58ad5e3487493339b`, and the prior leaf-width receipt hash was `ab8fda761abfd00cb402fec73c546a0adf701c0e554826c212dc545d3019b53a`. The joint replay verified the token IDs and operand files. The other replays used the same manifest and the same BF16 operands, causal boundaries and PCG64 seed convention.

| Evidence | SHA-256 | Independent result |
| --- | --- | --- |
| `caps/replay_join.py` | `4ad33479a0e13e129214acf90f00d998282391936fa8d2f9ebd53390c9a00fe8` | Replayed the free oracle, both four-row boxes, and the four-bit Lloyd code |
| `caps/joint.json.gz` | `09709094546f97480c0c5dddcc5317f96f7ff2eff4fd2db2dfc866784f83ce9c` | Matched all rows and summaries for those four methods across seven schedules |
| `caps/stops_v1.json` | `c2b6b92a18d71359e8dad77355fee1d185a592cd6039791c731990a3ae01c26e` | Matched all levels, sample counts and fallback decisions in the final stop receipt |
| `stop/levels.json` | `76fac863ad34a52b7c9c62a32907f6a34c3fa7a2040003c145a9374430b9cb94` | Final stop receipt |
| `replay_lower_join.py` | `34a249be041096c715ef78271f2906ddb8da4b0b92f3ecaf8c8a9d60985c3360` | Replayed all three lower-weight arms |
| `first-hit-join.json.gz` | `ca2115b146cd8da05fbc4fbec3f7985baaaca925af7c79c976f35482fd2f6b85` | Matched the complete JSON |
| `caps/replay_progressive_li.py` | `cee31ff131769014910b348fa5732e024f4e3235993961e7dd6923d2b72eaea7` | Replayed with the original and extended schedules |
| `caps/progressive.json.gz` | `62eb8c510fed5a77b200d9e1f6d11640a8b8645639ddfd2f30e85b6aed16c0d8` | Matched the complete JSON after excluding the invocation field |
| `caps/stops_first_entry.json` | `fe7eb17b0c907d113513cedd94ad8fc47fa9350204fac50bacb1b5cef9ac4aad` | Checked every first-entry result against the bound direct-mask receipt |
| `caps/progressive_first_entry.json.gz` | `bc4d3fc3baf81b05e7c0894f8c81993b8b92063d4e336753a4fe887a798cd20a` | Matched the complete JSON after excluding the invocation field |

The added stopping schedule is drawn from `direct-all.json` at SHA-256 `3722edaa33b8848cc68340bcac4da04aa0e14c99382d6b271413786b5cb77a16`. All 256 group identities, six levels, sample counts and errors matched their join. The extended packed receipt preserved every existing arm entry. The packed reader source and independent exponent dictionary were bound to `7b5b93f07546ac11f6b8232d248ab58744f78e1a93d121effcc813c4fbbe1041` and `a3688f32b4249536484e379793799c8dde4eb5e4f3bf87a957433f3a683eb1c0` respectively.

## Which reads fund the stopping test

For each head, the exact suffix first supplies a lower score witness. Visit cold rows in decreasing upper score order until the next cap falls strictly below the best exact-score lower witness. A row attaining the final lower witness has a cap at least as large as that witness. The visit therefore reaches the witness before any cap below it. With shared fetched keys, the union over heads is exactly the charged set of caps at or above their final lower witnesses. The maximum score and a valid enclosure are available from this union and the exact suffix. The dense pivot in the replay supplies reference decisions. The same search can serve the live computation from the paid operands.

For one head and row, let \(e\) be the first exact level on its decreasing grid for which \(w\geq\tau_e U\). The first possible level from the upper cap can only be earlier or equal. At that level the lower cap either establishes entry or calls for a raw key. The fetched key supplies exact membership and its weight for any later stage. A row with upper weight below the final threshold stays light at every earlier tested level. Its coefficient when sampled is the current \(\tau\), so its value and first-entry level suffice for the pure first-entry test. Any row whose upper weight admits heavy status by the stop pays an exact key, and a heavy row always belongs to the sample because \(U\leq1\). The possible-entry and possible-heavy sets grow as thresholds fall. Their final union charges every earlier fetch, including candidates that fail exact membership.

As a check, take \(U=0.6\), \(w=0.54\), and a weight interval \([0.515,0.57]\). At \(\tau_0=1\), the upper endpoint excludes entry. At \(\tau_1=2^{-1/4}\), the lower endpoint certifies entry and the upper endpoint excludes heavy status. The value alone can contribute with coefficient \(\tau_1\). Its lower weight \(\tau_1 U\) is about \(0.505\), which is at most \(w\) and greater than \(2^{-1/4} w\). The relative bound comes from failure at the preceding level. At \(e=0\), \(U=0.01\) and \(w=0.4\) give a valid lower weight of \(0.01\) and illustrate the need for a preceding level. At the storage boundary, skipping a sampled key can leave its 128-byte suffix line charged through the other row on the line.

I independently reconstructed the paid pivot, each head’s first-entry events through the stopping level, heavy membership, final samples, and charged key rows or suffix lines from paid operands on 16 cases. The cases span the first prompt of each workload, both layers, both groups and the first and last selected offsets. Every checked result matched both first-entry readers. The focused reproduction is in `paid_retrieval_check.py`.

The Lloyd arm that reuses paid weights obtains those weights from ambiguous entries and pivot rows already on the key ledger. Every other sealed light row uses the maximum of its interval and first-entry lower endpoints. The unfinished 1,024-row seal falls on the exact-key path, including its in-pool rows. This arm matched the six exact-weight Bennett levels and sampled-union counts on every call, with 5,741 and 4,943 p95 pool rows on PG-19 and RULER. The pure first-hit Lloyd arm also uses exact light weights in the unfinished seal. The format-independent first-entry schedule uses \(\tau_e U\) throughout the pool. These two first-entry schedules agree on 240 of 256 group calls and both have p95 sample counts of 5,741 and 5,006.

The original receipt uses reference exact values to calculate the pool maximum value norm. An outward upper norm per completed 128-row tile funds the same operation. A causal query reads the prefix maximum at its pool boundary. This costs eight bytes of stored metadata per tile with an outward norm update as each value is appended. The accompanying norm probe preserved 3,072 head-level decisions for the first-entry and exact-weight Bennett arms. Total bytes below add one 128-byte read for this field on every call. Each other value read is a BF16 row in the six-head sampled union or the exact window. A group fallback charges the full raw key scan and all values with prior reads deduplicated. All paired schedules stopped on every measured call. The lower-join replay's error calculation applies to these nonfallback calls, since it computes the sampled estimate even if its fallback branch were triggered.

## Matched byte arithmetic

The quantile is rank 122 of 128 within each workload. Ratios use the denominator for the same call before computing the quantile. The original Li and Bennett-based schedules each target 5% relative to attention-weighted value RMS with a 5% failure budget per head. Shared uniforms allow a six-head union bound of 30% under that allocation. The reported worst normalized errors for first entry are 0.0112983 and 0.0125476, on PG-19 and RULER respectively.

| Packed reader and schedule | p95 K / raw BF16 K, PG-19 / RULER | p95 K / full same packed K | p95 K+V / dense BF16 K+V |
| --- | --- | --- | --- |
| Li, certain-light keys skipped | 65.8803% / 66.2416% | 82.4547% / 82.6058% | 43.2338% / 42.8880% |
| Bennett, exact light weights | 63.5617% / 64.0367% | 79.6783% / 79.8172% | 39.5668% / 39.1451% |
| First entry, certain-light keys skipped | 63.5571% / 64.0823% | 79.6954% / 79.8058% | 39.5607% / 39.1398% |

The first-entry total is 83.2070% and 82.8611% at p95 compared with a full scan of the same packed keys and identical sampled value traffic, including the norm read on both sides. Compared with Li using the same packed reader and certain-light rule, its paired K+V ratio at p95 is 98.1663% and 98.4894%. It saves total bytes on all 128 paired calls in each workload. The packed first-entry path can leave nine to eleven sample keys unopened at p95. Opening an entire suffix page for each requested line changes its p95 key fractions to 80.3040% and 80.3262% of raw BF16 K.

Packed query bytes include the directory, aligned exponent and high-mantissa prefixes, escape trailers, exact window and the union of 128-byte low-mantissa suffix lines. Each line restores two BF16 rows. There were no raw-format seals on these calls. The complete packed comparator reads each remaining suffix line on top of the same fixed bytes. I checked the byte identity between the complete scan and every first-entry bill using the count of unopened lines. Packing seals replaces the raw sealed-key storage. Each seal needs one exponent encoding pass, a per-channel low-bit width assignment, mantissa partitioning, an escape trailer and directory insertion. Scratch, retention and device execution time are outside the distinct-read model.

The four-bit Lloyd synopsis adds 71,936 bytes per 1,024 sealed rows to raw key storage. Encoding processes each channel through eight Lloyd iterations and stores one outward residual radius per row. The two four-row box synopses add 35,584 bytes for four-bit endpoints and 133,120 bytes for BF16 endpoints. Sealing the spatial layout also requires partitioning the keys and writing the reordered raw layout, with value lookups mapped through the paid member IDs. A free query-dependent exact oracle is an optimistic control. For the paid-weight Lloyd arm, p95 is 81.3660% and 80.0987% of dense key bytes with row gathers and 126.6351% and 127.2466% with whole 128-row raw key gathers.

The modeled 84-byte comparison uses \((K-256(\lvert S_\mathrm{group}\rvert+n-m))/m\). The subtraction removes raw BF16 bytes of the actual sampled pool union and exact window, and the divisor is the original pool length. It gives the scan-excess comparison in addition to the directly priced complete packed scan. None of the packed first-entry calls passes 84 B per pool row. The paid-weight Lloyd arm passes on 14 PG-19 and 16 RULER calls out of 128 each.

## Settlement scope

The proof and replay address the error of the randomly reweighted attention output with exact retrieval of its required sample events. The ordinary mass outside the six-head value-read union was also evaluated against the dense reference. Its p95 worst-head share was 38.2909% for PG-19 and 36.6230% for RULER, with zero calls at or below 5% on every head. K3's criterion of a sound ordinary missed-mass bound or exact scan remains open for this construction. Every packed pool prefix is read, so the byte reduction is a finite-trace fraction and still grows linearly with the pool. The arithmetic contract is a real-arithmetic proof supported by a binary64 offline replay.

## Reproduction

From the repository root, run the four replay commands below with an output directory of your choosing. Run the packed scripts from the directory containing the pinned `artifacts/kv_decoder_exact_exponents_16k.json` file. The review scripts used NumPy 2.5.5 with one BLAS thread.

```sh
bridge=/private/tmp/k3-bridge.N6nQ3k
hierarchy=/private/tmp/k3-hierarchy.nWAE5t
captures=/private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/seventh-bf16
manifest="$hierarchy/seventh-manifest.json"
prior="$PWD/artifacts/kv-lazy-tree/seventh-leaf-width.json.gz"
output="$bridge/review-bytes"
python_bin=/private/tmp/sufficient-work-kv-round/capture/venv/bin/python
imports="$bridge/caps:$bridge/stop:$hierarchy/leaf:/private/tmp/rekv-mlx-pinned:$hierarchy/documented-repro/scripts:$hierarchy/documented-repro/artifacts/kv-summary-sprint"
replay() {
  rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH="$imports" "$python_bin" -B "$@"
}

replay "$bridge/caps/replay_join.py" "$captures" "$manifest" "$prior" "$output/joint.json.gz" \
  --stops "$bridge/caps/stops_v1.json" --methods oracle-4 box-4-16 box-4-4 lloyd-4
replay "$bridge/replay_lower_join.py" "$captures" "$manifest" "$bridge/stop/levels.json" "$output/lower-join.json.gz"

(
  cd "$bridge/caps" || exit
  replay replay_progressive_li.py "$captures" "$manifest" "$prior" stops_v1.json "$output/progressive.json.gz"
  replay replay_progressive_li.py "$captures" "$manifest" "$prior" stops_first_entry.json "$output/progressive_first_entry.json.gz"
  replay "$output/paid_retrieval_check.py" "$captures" "$manifest" "$bridge"
)
```

# Independent audit of the compressed K3 readers

## Signed BF16 first-entry reader

The 256-call fixed-stop ledger balances for every `row/signed/0-1-2-3-7` row. I reproduced all 16 serialized prefix and paid-query rows in the two physical receipts. I also traced the actual reader's requested row IDs on those 16 calls and added the largest read-excess case from each workload. On all 18 calls, independently reconstructed physical addresses agreed with every loaded-line mask. All four masks agreed with the exact-data ledger, and the signed BF16 prefixes matched the source at each paid row's achieved precision. The pivot lower and upper endpoints, censored first-entry events, exact heavy flags and shared sample union matched the references. See `check_geometry.py` and `geometry.json`.

The ledger uses full exact keys to compute its reference weights and pivot. The paid reader only receives serialized key storage, a query and the exact window. It recovers each pivot from known exact rows and upper bounds on unopened keys, then resolves the frozen stop's events and heavy flags from paid bands. Tests use captured exact keys after the decisions to verify these results. Frozen per-head stop levels are inputs. These are fixed-stop computations and do not exercise online stop discovery or an ordinary-mass certificate.

Each 128-row seal stores a line-padded head of exact exponents and signs, followed by 16, 16, 16 and 64 mantissa bytes per row. Head lengths include the per-channel exponent centers, sign predictors, codec tag, stream lengths and padding. The directory charges two header words, one 8-byte entry per page, a terminal entry and alignment. A record whose packed head plus 14,336 mantissa bytes would reach the 32,768-byte raw record threshold stores the raw page. I verified three independently resealed fixture prefixes of 128, 256 and 384 rows. Their previous stream bytes and sealed directory entries stayed fixed, the previous terminal stream offset became the next page's start, and the middle page was verbatim. The fixture includes signed zero, subnormals and the largest finite magnitude. On the first page, one paid line in each short band can supply eight adjacent row prefixes. One paid final-band line completes two exact rows. A tied-pivot fixture opened all necessary packed lines and charged the entire exact scan, including the raw page and window.

For the first PG-19 call, 2,176 directory bytes, 1,645,952 exponent and sign bytes, 16,640 exact-window bytes and 15,797 distinct refinement lines give 3,686,784 key bytes. The shared sample and exact-window BF16 key floor is 1,047,552 bytes. The difference is 2,639,232 bytes, or 80.8588 B/pool row, at 32,640 pooled rows. Full packed keys use 5,320,448 bytes. The accounting uses all distinct verified 128-byte line addresses.

| Workload | Key-read excess p95 / max, B/pool row | Calls below 84 | Calls below 84 with Li's 8 B allowance | Calls below 84 with verbatim 16 B staging | Paid keys p95, % dense | Full packed keys p95, % dense |
|---|---:|---:|---:|---:|---:|---:|
| PG-19 | 81.8039 / 83.7529 | 128/128 | 74/128 | 1/128 | 46.3772 | 65.2931 |
| RULER | 80.8996 / 82.2892 | 128/128 | 92/128 | 0/128 | 44.8939 | 64.7777 |

The excess metric is paid key traffic less the sampled-row and exact-window key floor. The resident packed footprint includes every mantissa band. Keys, exact sample/window values, and one 128-byte norm line amount to p95 32.0256% and 30.1167% of dense BF16 K+V. Li's four-byte write and read model adds 8 B per pooled row, giving p95 excess of 89.8039 and 88.8996 B per pooled row. Staging verbatim Float64 marks adds 16 B per pooled row, giving 97.8039 and 96.8996 B per pooled row. Each cost is added to the same fixed decisions in the signed receipt. The cold-line ledger excludes in-memory prefix and width arrays, interval scores, line masks, buffer initialization, temporary copies, compressor work, RNG computation, and hardware transactions. The seal has one 32 KiB BF16 page of input and uses per-page profiling/compression. The evidence measures compressed bytes and append locality. Allocator peak space, append latency and query latency remain unmeasured.

## Page-local regeneration

The PR review identified the separate staging prices and checked rounding on the first pinned seed. Regenerating seed `[7, 0, 0, 0, 32704]` with NumPy 2.5.5 confirms that all 32,640 marks change after a Float32 round trip. [PR review](https://github.com/robbiemu/sufficient-work/pull/15#issuecomment-7481711626)

A fresh PCG64 `SeedSequence` state has consumed no words. Float64 `Generator.random` in the pinned NumPy 2.5.5 uses one 64-bit output word per draw, maps its top 53 bits to `(raw >> 11) * 2**-53`, and the replay takes the Float64 complement. A `jumped(0)` copy followed by `advance(page*128)` reaches the exact state for the first row of that page. An independent raw-word calculation matched all six repeated and out-of-order page requests for each of the 256 seeds and left the retained machine unchanged. The batch has at most 128 uniforms and never requires materializing all pool draws. The reported batch size measures generated marks per invocation. Temporary arrays and full query scratch still apply. The 16 active frozen-stop calls regenerate 548–1,275 page batches, about 2.16–5.00 times the unique page count. See `check_raw_marks.py`.

## Ordinary mass on the b8-derived format

The underlying mass reader and pinned exponent book are byte-identical to the files at `b8cfa9896a969b7dba3adb365ce7827de0de1aee`. The first-seal variant picks the first page's most common exponents, stores that 16-byte dictionary in the charged header and leaves it fixed. DEFLATE independently compresses each already-lossless exact-exponent and high-sign/mantissa prefix with its escape table, retains the 8,192-byte page suffix of 64 physical 128-byte pair lines, and uses a tagged verbatim page for high-entropy input. Exponent reconstruction determines the same prefix widths. Every baseline frozen prefix and full reconstruction matched for each of the 40 layouts in the full 256-call rerun, and the entire format receipt matched field for field. The source fixture exercises both compressed and verbatim paths. I additionally counted bits from all stored masks and verified five arms and three format byte balances across the full panel. On eight calls I directly fetched the retained pair lines from DEFLATE storage, checked bit-exact keys and identical first-seal suffix bytes, and recomputed the outward 2.5% joint and 5% pure mass bounds from paid data. See `check_geometry.py`.

| Workload | Pure 2.5% p95, % dense keys | Joint 2.5% p95, % dense keys | Joint 2.5% p95, % same full pack | Full pack p95, % dense keys |
|---|---:|---:|---:|---:|
| PG-19 | 63.7436 | 63.8153 | 91.0182 | 71.5708 |
| RULER | 63.2544 | 63.3478 | 89.9830 | 71.5283 |

Each unopened pair is disjoint. Let `U` upper-bound the ordinary unnormalized weight of the unopened pairs and `D` lower-bound that of read pairs and the exact window, after a common per-head score shift. Directed arithmetic rounds `U/(U+D)` upward before comparing to the outward threshold. The exact-completion fallback gives zero omitted mass. This result addresses the local K3 missed-mass versus BF16 read comparison with all prefixes scanned and index footprint priced. The compressed format replays the same pair selections. Prefix scan traffic grows with the number of sealed rows, so the finite-panel fractions do not establish a sublinear method. The sampled signed reader above uses a different prefix layout and has no verified ordinary-mass composition with these pair masks.

## Reproduction

The [package reproduction driver](README.md#reproduce) regenerates the format, paid signed and page-mark receipts. The commands below record the original compression audit with its capture bundle and scratch trees. Source and receipt SHA-256 values match the revisions under review. Outputs were written under `review-compressed`. The physical receipt rerun differs in its output argument and the paid receipt rerun references the same rows in the 256-call panel. Results and source hashes agree.

```sh
audit=/private/tmp/k3-key-discovery.jmMsgM
workspace=/Users/Shared/Public/Github/sufficient-work
published=/private/tmp/k3-hierarchy.nWAE5t
captures=/private/tmp/sufficient-work-rekv-engineering.1Fs0sTnw/seventh-bf16
manifest="$published/seventh-manifest.json"
archive="$workspace/artifacts/kv-lazy-tree/seventh-leaf-width.json.gz"
stops="$workspace/artifacts/kv-bridge/stops_first_entry.json.gz"
control="$workspace/artifacts/kv-bridge/progressive_first_entry.json.gz"
readpath="/private/tmp/rekv-mlx-pinned:$published/documented-repro/scripts:$published/documented-repro/artifacts/kv-summary-sprint:$workspace/artifacts/kv-bridge:$workspace/artifacts/kv-lazy-tree"
auditpython=/private/tmp/sufficient-work-kv-round/capture/venv/bin/python

cd "$audit/mass"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$readpath" "$auditpython" -B \
  "$audit/mass/check_mass_formats.py" "$captures" "$manifest" "$audit/mass/paired.json.gz" \
  "$audit/review-compressed/formats-rerun.json.gz"

cd "$audit/prefix"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$readpath" "$auditpython" -B \
  replay_signed_prefix.py "$captures" "$manifest" "$archive" "$stops" "$control" \
  "$audit/review-compressed/signed-physical-rerun.json.gz" \
  --arm row/signed/0-1-2-3-7 row/signed/1-3-7 row/signed/2-3-7 row/signed/0-2-4-7 \
        row/signed/2-7 row/centered/0-1-2-3-7 page/pinned/3-7 \
  --physical row/signed/0-1-2-3-7 row/signed/2-3-7 \
  --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-36-32768 --offset 0 63
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$readpath" "$auditpython" -B \
  audit_paid_signed.py "$captures" "$manifest" "$archive" "$stops" signed-panel.json.gz \
  "$audit/review-compressed/paid-rerun.json.gz" \
  --prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-36-32768 --offset 0 63

auditpath="$audit:$audit/prefix:$audit/mass:$readpath"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$auditpath" "$auditpython" -B \
  "$audit/review-compressed/check_geometry.py" "$captures" "$manifest" "$archive" "$stops"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$auditpath" "$auditpython" -B \
  "$audit/review-compressed/check_raw_marks.py" "$manifest" "$audit/page-marks.json.gz"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$auditpath" "$auditpython" -B \
  "$audit/page_marks.py" "$captures" "$manifest" "$archive" "$audit/prefix/stops_first_entry.json" \
  "$audit/prefix/signed-panel.json.gz" "$audit/review-compressed/page-marks-rerun.json.gz"
```


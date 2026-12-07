# Certified ordinary mass and sampled output on the same decoder queries

The packed reader meets K3's pinned-trace criterion at 2.5% ordinary missed mass. A refinement of the same reader also certifies 5% weighted value-RMS error for its deterministic retained output. A separate signed-prefix format cuts the reads needed to recover the exact randomized first-entry samples. The ordinary arm can use the same suffix reads as the first-entry sampler. [K3 criterion](../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [First-entry certificate](../kv-bridge/README.md) · [Li, §7](https://arxiv.org/html/2610.24991v1#S7)

## What the packed reader certifies

The query loads each aligned packed prefix and the exact tail. Each unopened 128-byte suffix line represents a disjoint two-row region. Upper bounds on its two scores give an upper bound on its ordinary mass. For each head the reader certifies \(U/(D_-+U)\) with an outward unopened upper \(U\) and an outward retained lower \(D_-\). It adds exact two-row suffixes in a paid score-bound order until all six heads pass. If every suffix is opened the ordinary missing mass is zero. An empty sealed pool goes directly to the exact tail. The executable replay has a nonempty sealed pool and recent tail on every pinned call. [Earlier ordinary reader](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/records/af0191c4-68fa-4a57-9055-5d606456d1f3.md) · [Paired source](replay_paired_mass.py) · [Boundary controls](test_mass_boundaries.py)

The joint arm starts from the exact keys that the frozen first-entry schedule would already open, including its pivot, ambiguous hits and heavy rows. The ordinary check accepts none of those starting masks at 2.5%. It needs p95 additions of 7,104 and 6,665 suffix lines on PG-19 and RULER. The shared order saves p95 138 and 121 lines over separately choosing the two open sets and then taking their union. The plain ordinary certificate and the deterministic RMS calculation leave the first-entry estimator's required sampled values available. A sampled value whose exact key stayed unopened is charged if serving both outputs. [Per-call masks and head bounds](paired.json.gz)

For deterministic 5% weighted value RMS, apply the retained-value bound using outward score and numerator enclosures, a retained second-moment lower bound, and one value-norm metadata read. A 2.5% mass certificate alone yields a 5% maximum-value-norm bound. Its worst-case weighted-RMS guarantee is about 16.01%. With the measured value terms, the first 2.5% cut passes 27 PG-19 and 31 RULER groups. Reuse the opened rows, tighten the mass budget to 1% if the test fails, and to 0.5% if needed. The 2.5%, 1% and 0.5% stages suffice for 27, 99 and 2 PG-19 calls and 31, 97 and 0 RULER calls. The finite-arithmetic pressure certifies the emitted Float64 retained output. The fallback reads the complete cache and verifies the dense output. No pinned call uses it. Additional fixtures check zero values, very large common score offsets and an underflowed RMS. [Mass versus RMS proof](scope.md) · [Continuation](refine_rms.py) · [RMS numerical controls](check_rms_boundaries.py) · [Continuation receipt](refined-rms.json.gz)

## What the reader pays

The paired study uses 256 fixed six-head BF16 calls across two near-32K workloads. P95 is rank 122 of 128 within each workload. The first-seal exponent dictionary and per-seal lossless DEFLATE shrink the always-read prefix while preserving all decoded prefix cells, exact 128-byte suffix lines and charged line IDs. The verifier checks word-for-word reconstruction on every one of the 40 sealed layouts. This permits the exact measured prefix byte difference to be applied to any charged line set on those layouts. [Format code](check_mass_formats.py) · [Format and byte receipts](formats.json.gz) · [Combined arithmetic](combined-summary.json)

| P95 share | PG-19 | RULER |
| --- | ---: | ---: |
| First-entry and ordinary 2.5% mass, share of dense BF16 K | 63.82% | 63.35% |
| First-entry and ordinary 2.5% mass, share of same exact packed K | 91.02% | 89.98% |
| First-entry and deterministic 5% RMS, share of dense BF16 K | 66.56% | 66.12% |
| First-entry and deterministic 5% RMS, total share of dense BF16 K+V | 74.22% | 73.67% |
| First-entry and deterministic 5% RMS, total share of exact packed K plus dense BF16 V | 88.28% | 87.11% |
| Both outputs' share of dense BF16 K+V with Li's modeled draw staging | 75.78% | 75.23% |
| Both outputs' share of dense BF16 K+V with verbatim Float64 draw staging | 77.33% | 76.78% |

Li's model charges 8 B per pooled row for a four-byte write and read. Staging the replay's verbatim Float64 marks costs 16 B per pooled row for an eight-byte write and read. The two comparisons add their respective staging costs to each call before ranking. The byte model deduplicates lines within a query and assumes scratch retains already processed data. All timing and device-memory effects remain separate. The full first-seal DEFLATE key representation takes p95 71.57% and 71.53% of raw BF16 K, inclusive of headers, padding and the exact tail. A seal reads 32,768 BF16 input bytes, computes channel bit widths, packs both key planes and an exponent trailer, compresses the high block independently, and writes a padded record and eight-byte directory entry. Compressed seals replace prior raw key rows. Append may select raw storage if compression grows a seal. A running outward value-norm maximum adds an eight-byte scalar per completed tile, with the exact recent values supplying the current tail adjustment. [Original packed format](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/scripts/replay_kv_progressive_key_mass.py)

## A narrower pass for exact sampled discovery

A separate layout starts with lossless exponents and signs and fetches one mantissa bit per coordinate on demand through the first three bands, followed by the remaining four bits when required. The first exponent stream uses Huffman coding of per-channel mode-relative exponents. The sign stream stores a per-channel predictor and the smallest measured raw, zlib or LZMA residual-column encoding for each seal. The mantissa layout is determined from the paid exponents. It requires no stored query-specific geometry.

On the same frozen first-entry schedule, this reaches p95 46.38% and 44.89% of dense BF16 K, 71.62% and 70.51% of its own complete packed scan, and 32.03% and 30.12% of dense BF16 K+V. Every pinned call is below 84 bytes per pool row above the raw sampled-key floor, with p95 81.80 and 80.90. With Li's modeled 8 B per pool row, p95 excess is 89.80 and 88.90 B per pool row. With verbatim Float64 staging at 16 B per pool row, it is 97.80 and 96.90 B per pool row. A separate paid replay regenerates one page of frozen PCG64 marks at a time with exact page-offset advancement. The regenerated marks match the frozen vectors on all 256 calls, and independent paid-line tests match all the sampled, heavy and first-entry events on audited calls. This removes a full persistent mark stream in that replay. Prefixes, event metadata, arithmetic and other working buffers still incur work, and the probability theorem uses fresh ideal marks. [Signed replay](signed-panel.json.gz) · [Paid retrieval](audit_paid_signed.py) · [Page-mark validation](page-marks.json.gz) · [Signed codec controls](check_signed_codec.py) · [Li's traffic model](https://arxiv.org/html/2610.24991v1#S4.SS5)

Each signed seal encodes 32,768 BF16 input bytes. The exact packed representation stores its aligned exponent/sign header, 14,336 mantissa bytes and the eight-byte directory record or uses raw backing for that seal. For example, opening row 5 from the initial plane needs three 128-byte lines containing rows 0–7 and a fourth containing rows 4–5. That pays 512 bytes and makes two keys exact. A whole-page band read drives the p95 traffic back near the complete packed scan. [Signed boundary receipt](signed-codec-boundaries.json)

## The boundary on sublinear work

For the 2.5% ordinary limit, even exact score knowledge cannot avoid p95 exact retention of 58.11% and 54.03% of rows when rows can be individually opened on PG-19 and RULER. The lower bounds rise to 64.82% and 63.13% when sealed rows are opened in two-row units and to 85.55% and 81.56% with 128-row units. Each percentage divides retained rows, including the mandatory exact tail, by all visible rows. A mixture of heads sharpens the oracle, since the same retained set must account for every head. With a fixed score span, explicit retention for a constant ordinary mass guarantee can require a linear number of exact keys. Value summaries and reweighted sampling have different requirements. [Proof and example](scope.md) · [New exact-retention receipts](ordinary-floor-32k.json.gz) · [Earlier 16K control](../../records/ddb1f54f-727b-45f8-b067-38d6df3c8813.md)

Every reader here touches a prefix per tile. The ordinary joint candidate order sorts over the whole pool. The empirical byte wins satisfy the finite-panel question. The published sublinear question still needs a way to bypass regions. The existing lazy-clock theorem gives such a traversal under an explicit pointwise inflation condition and sublinear sample load. The measured formats above leave that condition open. [Lazy retrieval proof](../kv-lazy-tree/proof.md)

## Reproduce

Run the independent DEFLATE accounting check with the Python standard library and the committed receipts. The verifier checks their input hashes and all p95 fields. It accepts overrides with `--masks`, `--formats`, `--refined` and `--summary`. [Combined verifier](verify_combined.py)

~~~sh
rtk proxy python3 -B artifacts/kv-key-discovery/verify_combined.py
~~~

With the pinned seventh BF16 capture, independently check the ordinary masks and RMS continuation against dense operands. Use Python 3.12 with NumPy 2.5.5. The verifier requires the same 256 distinct call identities in the manifest and each of the five receipts, then checks that all 256 operand audits complete before reporting success. By default it uses the committed manifest, receipts and packed-reader dependencies. Use `--help` for the explicit input paths. [Continuation verifier](verify_continuation.py) · [Capture recipe](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/artifacts/rekv-engineering/README.md#reproduce)

~~~sh
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$replay_python" -B artifacts/kv-key-discovery/verify_continuation.py --captures "$seventh_bf16"
~~~

The coverage regression uses only the Python standard library and committed inputs. It tests empty and partial manifests, duplicate manifest and receipt identities, and a same-size receipt with a substituted call. [Coverage regression](test_continuation_coverage.py)

~~~sh
rtk proxy python3 -B artifacts/kv-key-discovery/test_continuation_coverage.py
~~~

To regenerate the full packet, run the companion script from the checkout root with the absolute paths to the pinned seventh and middle captures and Python interpreter. It runs the coverage regression and both independent checks on the regenerated receipts, then prints the scratch directory. Compare per-call rows and summaries when invocation paths differ.

~~~sh
rtk proxy bash artifacts/kv-key-discovery/reproduce.sh "$seventh_bf16" "$middle_bf16" "$replay_python"
~~~

The signed 256-call receipt uses archived stopping levels to compare candidates with exact BF16 data. The separate paid signed reader controls for prefix, pivot and selective line decisions. The archived ordinary receipt uses a read of each actual paid encoded line to fund its deterministic mass bound. The proof still assumes ideal arithmetic for the earlier randomized stopping schedule. The deterministic RMS continuation does its own outward binary64 test. [Independent RMS and ordinary audit](joint-audit.md) · [Independent compression audit](compression-audit.md)

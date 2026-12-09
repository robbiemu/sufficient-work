# Slack in the live-max grant on the two development endpoints

The fixed inputs are SmolLM3-3B PG-19 65,536, layer 17, group 0, book 37702, offsets 0 and 383. The exact-reader replay uses the native-bucket memberships and first-entry Bennett ladder. It adds the same nonnegative Δ to each outward live seal and bucket maximum in logit units and rounds the result upward. The corresponding weight inflation before clipping at one is approximately exp(Δ). At Δ=0 the outward maxima are unchanged. The pivot is bought by best-first search in every trial. The clock tape and value policy stay fixed. Every execution reproduces the adaptive transcript and the 512 archived FP32 words for its offset. The group stops are 39/39/31/38 and 32/36/32/43.

## Strict paid-byte breakpoints

The table gives the passing and failing adjacent tested grid points that bracket break-even. The two backing ledgers use the same purchased row addresses. They charge the exact suffix, deduplicated pivot and proposal reads, every seal line, both lines at each reached block, and tie rereads when present. The signed backing ledger enumerates the actual signed layout line incidences. The physical signed selective reader and paid split-prefix reader have separate published read paths. Both hold the value policy fixed.

| Offset | Candidate backing | Versus signed selective | Versus split prefix |
| --- | --- | --- | --- |
| 0 | Direct BF16 | 3.828125–3.8291015625 | 3.1728515625–3.173828125 |
| 0 | Signed addresses | 2.2265625–2.2275390625 | 1.0849609375–1.0859375 |
| 383 | Direct BF16 | 5.0732421875–5.07421875 | 4.314453125–4.3154296875 |
| 383 | Signed addresses | 3.80859375–3.8095703125 | 2.662109375–2.6630859375 |

At Δ=0 the proposal counts are 1,741 and 784. Direct BF16 buys 978,176 and 474,240 B, including 515,840 and 257,152 B of summary lines. The same addresses on signed backing cost 2,600,320 and 1,271,808 B including the same summary. The incremental budget for more bound acquisition is the comparator bill less the entire candidate bill. Strict wins require spending less than this amount, or at most the amount less 128 B for whole lines.

| Offset | Direct vs signed | Direct vs split | Signed addresses vs signed | Signed addresses vs split |
| --- | ---: | ---: | ---: | ---: |
| 0 | 3,633,664 B | 2,631,808 B | 2,011,520 B | 1,009,664 B |
| 383 | 4,060,032 B | 2,944,000 B | 3,262,464 B | 2,146,432 B |

At Δ=1 the signed address ledger has only 77,824 B of incremental room against split at offset 0. This tests uniform logit inflation. A real bound with nonuniform errors can have different effects on the addresses.

Zero slack misses zero sampled rows and zero sampled Horvitz–Thompson mass on the fixed tape. Across the four heads it leaves up to 6.4033% and 2.7193% of dense ordinary mass on unread keys. The dense ordinary fractions are post-run observations. Values and norm cost 148,224/97,536 B and 128 B per call, common to both comparators.

## Scope and reproduction

Exact live maxima are current-query grants. Summary publication bills describe the existing stored-radius layout, and the grant assumes its answers are available in that footprint. The original three seals each publish 2,176 B of that metadata. The probe bills do not include computing or sending the granted maxima. The receipt separates scratch, retained capacity, publication and common raw value traffic. A 128-B line for every seal is compulsory. The nominal first-entry chronology is the existing replay. The archived separate directed issuer supplies the matched word checks under its ideal-mark assumptions. Device latency, p95 and the 16K two-workload settlement tests lie outside these two development calls.

Run from the linked research worktree at 2e303809e9fbe9b1aa55c6bdba654558aacabc8d with the native-buckets, projection, directed-sampled-output and split-prefix evidence present. Use assertion-enabled Python 3.12.10 and NumPy 2.5.5, and the authenticated layer-17 NPZ with SHA-256 539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495. Set PYTHON, ARCHIVE, PACKET and OUT to local paths.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$PACKET/exact_slack.py" "$ARCHIVE" "$OUT/exact.json"
rtk proxy cmp "$OUT/exact.json" "$PACKET/exact.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$PACKET/check_exact.py" "$ARCHIVE" "$OUT/exact.json"
~~~

The offline check reconstructs every terminal paid set using the completed tape and the already-earned stops. A row that can pass its terminal cap/mark test has passed all ancestor tests because their caps are at least as large and their minima at most as large. The best-first pivot retains a node on a winning path until obtaining the witness, and afterward stops only once every queued cap is below its paid lower score. The two rules give an independent terminal reconstruction of 47 and 50 runs. It reproduces their row mask hashes, header counts, pivot rows and line bills.


The optional post-walk upper `exact_ordinary.py` multiplies each read bucket's cap by its unread membership count and uses the paid seal cap for every other unread row. It combines this with a lower sum over paid key rows and the suffix. At zero slack these inputs certify worst-head unread fractions of 32.2043% and 16.1362% for the two endpoints. This reconstruction adds no persistent summary lines, and its compute and scratch were unmeasured. The geometry of true ordinary mass across entire seals is recorded separately in `mass_profile.json`. It uses the dense audit and buys no decisions in either retrieval path.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$PACKET/exact_ordinary.py" "$ARCHIVE" "$OUT/exact.json" "$OUT/exact_ordinary.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$PACKET/mass_profile.py" "$ARCHIVE" "$OUT/mass_profile.json"
~~~


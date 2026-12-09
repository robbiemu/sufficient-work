# Independent review of rank-partitioned exact K

I reproduced all four packed receipts and the 12 signed and split comparator calls byte for byte. An independent evaluator rebuilt the per-row exponent lengths from the authenticated RULER BF16 training keys and computed every queried and written 128 B line from the frozen rank files, native keys, and published roots. It reconciled every packed ledger field, all append charges, each resident footprint, and both lifecycle horizons. [Independent evaluator](audit.py) · [Ledger](independent-ledger.json)

The development cold masks each select 7,768 of 65,024 keys. The arenas hold 4,890 shared rows, 2,878 exclusive rows per phase, and 54,378 rows absent from both masks. They store 256 zero padding rows in total. Two aligned 1,024 B bitmaps restore chronological order without reading the inactive rank on issuance. Each queried arena pays 384 B for its codebook plus the addressed directory, exponent and mantissa lines. The raw suffix and every sealed append participate in the existing exact dot and value routines. Reconstruction preserves the selected BF16 words, original chronology, integer-dot pivot tie rule, and original raw-issuer FP32 digests. The successful development calls leave all exact-key streams for the 57,256 omitted keys untouched in the paid path.

Dense completion pays for the other aligned 15,616 B rank at 64K and opens both remaining arenas. It restores every key in original order, keeps each earlier key and value only once in the query ledger, and charges every visible value row. The two natural development interior fallbacks and the forced cold fallback reproduce the original dense FP32 and directed RMS bounds. An overlapping 256-row fixture with tied winning scores in different arenas verifies first-row ties for both sparse phases and for dense completion. A reader taken before one 128-row append preserves its three original exact suffix rows. The new reader purchases the appended page from the backing. [Fixture](fixture.py) · [Fixture receipt](overlap-append-dense.json)

The development cold backing writes 11,195,392 B, the two Fourier roots write 1,638,144 B, and the two bitmaps add 2,048 B. The three sealed appends each write a 128 B root descriptor and together charge 67,072 B for descriptors and backing transfers, including 256 B of directory rereads. The common raw K arrivals add 114,688 B through the final seal. That yields 13,017,344 B in fused K publication transfers and 12,918,528 B of final resident K, including the raw suffix and root metadata.

| Calibration and nominal context | Issued offsets | Two-call fused saving vs signed / split | Four-call fused saving vs signed / split |
| --- | --- | ---: | ---: |
| All, 64K development | 0, 383 | 1,995,520 / 2,344,832 B | −45,978,368 / −47,583,744 B |
| RULER, 16K | 383 | −8,786,048 / −8,301,568 B | −21,639,552 / −21,515,904 B |
| RULER, 32K | 0 | −14,042,112 / −13,769,088 B | −38,405,632 / −38,973,056 B |
| RULER, 64K | 383 | −23,723,648 / −23,374,336 B | −71,696,000 / −73,301,376 B |

The table counts K and V publication and query traffic plus the common norm line. Both horizons include every seal through offset 383. The two development queries save 4,059,648 B against signed and 1,941,760 B against split before publication. The comparator receipt records 768 B signed and 640 B split in old directory reads beyond its fused write field. Including those improves the two-call packed margins to 1,996,288 B and 2,345,472 B. The three arms share the original native trace, marks and grid. The packed issuer may choose different stops and V unions from the exact-retrieval controls.

These are offline paid-path transfers. The Python process loads the native archives, the default successful path runs a separate dense shadow, and the arena handles and line alignment are modeled in memory. The standalone root builder stages one cold pass per phase before the separate codec replay. The fused table assumes shared incoming operands and leaves external fitting, cold staging, the cost of computing both frozen masks and roots, and kernel execution outside the transfer claim. A single additional cold K pass costs 16,646,144 B at 64K and makes the two-call comparison lose 14,650,624 B against signed and 14,301,312 B against split on the table convention.

All five issued calls have recorded per-head ordinary upper fractions below 1.858%. These depend on the root's probabilistic event. The result supplies a finite replay for conditional missed mass and lossless fallback. The fixed 65,536 coefficients per head have a paid full scan and require work proportional to cold complement size at root construction. The lookup retains every appended key since the cold seal, and a rejection performs linear dense completion. The serialized rank also has a uint16 address limit. The measurements leave a deterministic K3 certificate, robust growth, and Li's sublinear candidate-generation criterion open.

## Reproduction

Run from the evidence worktree with Python 3.12 and NumPy 2.5.5. Set PY to the interpreter, ROOT_PACKET to the sibling aggregate source directory, RAW to the authenticated raw/smollm3 directory, CONFIG to the pinned model config, PACKED to the sibling rank-backing directory, REVIEW to this review directory, and OUT to an empty scratch directory. The published root files and replays below all go into scratch.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export K_ROOT_REPO="$PWD" K_ROOT_RAW="$RAW" K_ROOT_CONFIG="$CONFIG" K_SMOLLM3_CONFIG="$CONFIG"
rtk proxy "$PY" -B "$ROOT_PACKET/matched_ladder.py" "$RAW/.." "$OUT/matched-seals.json" --workload pg19

for case in 65536-all 16384-ruler 32768-ruler 65536-ruler
do
  export K_ROOT_LENGTH="${case%%-*}" K_ROOT_CAL="${case#*-}"
  export K_ROOT_OUTPUT="$OUT/frozen-$case"
  rtk proxy "$PY" -B "$ROOT_PACKET/run.py" --length "$K_ROOT_LENGTH" --cal "$K_ROOT_CAL" --four-calls --out "$K_ROOT_OUTPUT"
  rtk proxy "$PY" -B "$PACKED/packed_root.py" "$ROOT_PACKET" "$OUT/matched-seals.json" "$OUT/$case-packed.json"
  rtk proxy cmp "$OUT/$case-packed.json" "$PACKED/$case-packed.json"
done

rtk proxy "$PY" -B "$REVIEW/audit.py" "$RAW" "$OUT" "$OUT" > "$OUT/independent-ledger.json"
rtk proxy "$PY" -B "$REVIEW/fixture.py" "$PACKED/packed_root.py" \
  "$PWD/artifacts/kv-cache-reuse/rolling-pilots/regional-hull/packed-backing/packed_backing.py" \
  > "$OUT/overlap-append-dense.json"
rtk proxy cmp "$OUT/independent-ledger.json" "$REVIEW/independent-ledger.json"
rtk proxy cmp "$OUT/overlap-append-dense.json" "$REVIEW/overlap-append-dense.json"
~~~

| Evidence | SHA-256 |
| --- | --- |
| packed_root.py | 24271c8440c0f12396660fa78a945b201ff49132336d2e96f5833796a1707de6 |
| 65536-all-packed.json | 4014913be4ad14291101053235e6ad4cee8984b0f70f296a54dbc6cdf5a389e4 |
| 16384-ruler-packed.json | efd442636c173c7360ca6df29ff08605753b0cb65782eeb8edaca523232ddfa5 |
| 32768-ruler-packed.json | 75231576de3b9524d141e0eb75811c9c4c2e623e006e2858547b5f352402a303 |
| 65536-ruler-packed.json | bb4a18b192abb6fedf3ed81cdef43cd3449c9361130cb32ce1e49ed45b3cf283 |
| matched-seals.json | e06e27cf16e32ebe9ea281e845b407536274c2635e4edfcdcc70df1aec8b9fd6 |
| independent-ledger.json | e1fc12c87aba26cf1737282e2f0b6b6c5d53c09b2d772c1bcdcb0313d8f1d169 |
| overlap-append-dense.json | 5b0f3fc3ea9285a2eb9a9ea5338863c62e75ce4aab1990dcbde9001315cafd61 |

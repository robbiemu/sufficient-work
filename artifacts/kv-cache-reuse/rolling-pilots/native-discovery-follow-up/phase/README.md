# Nearest public phase on 22 later-window calls

The reader chooses one regional bank using the public position and its single 128 B directory. The nine trained slots are at offsets 0, 48, 96, 144, 192, 240, 288, 336 and 383. Ties choose the earlier slot. The writer trains all of them on the same three external RULER archives and publishes their addressed summaries. Both arms retain the original two-endpoint fine basis, lossless backing, shared marks, and directed FP32 gate. The larger schedule was motivated by two slow calls in the earlier panel. The replay on that panel is exploratory for the new schedule. [Frozen directory and accounting plan](phase-plan.md)

| Held-out key traffic | Two witness banks | Nine witness banks | Matched signed | Matched split | Full BF16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Query p95 | 7,134,208 B | 7,132,672 B | 4,692,864 B | 3,772,928 B | 16,760,576 B |
| Query maximum | 8,117,632 B | 8,117,632 B | 4,714,112 B | 3,845,120 B | 16,760,832 B |
| Query sum | 117,303,680 B | 108,942,080 B | 100,381,440 B | 77,173,120 B | 367,660,544 B |
| Fused publication | 14,832,768 B | 18,730,368 B | 10,944,256 B | 13,409,280 B | 16,760,832 B |
| Query plus fused publication | 132,136,448 B | 127,672,448 B | 111,325,696 B | 90,582,400 B | 384,421,376 B |

All 88 actual FP32 vectors match between both phase arms and the original packed replay. All four emitted heads on each query reach the same stop, and all 3,033 adaptive checks agree on sample memberships and heavies. The largest directed word issuance bound is 4.981833%. An independent dense reconstruction of the original population gives at most 0.846434%. The separate 2.5% ordinary cap passes on zero of the 22 calls under either phase policy. The directed ordinary fraction observed using dense reference operands is under 2.5% on all 22. Both arms issue without a fallback on this panel. [Two-slot verification](phase-two/verification.json) · [Nine-slot verification](phase-nine/verification.json)

The nine-bank policy buys every fine row on eight calls compared with 17 under the two-bank witness policy. Its median fine-row count is 65,024. At offset 144, the full query uses 3,624,320 fewer key bytes. At offset 208, pivot fine rows decrease from 65,152 to 64,452 and both full queries read all 65,152 fine rows. Peak total resident K rises from 14,713,984 B to 18,608,896 B. The phase directory changes query geometry without changing the proof or actual values. [Query-by-query cost and append ledger](summary.json)

## Reproduce

Use the capture, configuration and interpreter from the [cohort recipe](../cohort/REPRODUCE.md). Set PACKET to this directory, WITNESS to a fresh scratch directory containing a generated witness reader, and OUT to an empty scratch directory. Generate WITNESS with the [witness derivation](../witness/PROTOCOL.md#reproduce). Use the cohort recipe to compile the same MPFR verifier to MPFR. Set COHORT to the checked sibling cohort directory. Both phase runs buy the actual candidate transfers before opening the matched comparator receipts.

~~~sh
for slots in 2 9; do
    rtk proxy "$PY" -B "$PACKET/replay.py" "$REPO" "$RULER" "$FRESH" "$CFG" \
        "$MPFR" "$COHORT/replay.py" "$WITNESS" "$COHORT/freeze.md" \
        "$OUT/phase-$slots" --slots "$slots"
    rtk proxy cmp "$OUT/phase-$slots/verification.json" "$PACKET/phase-$slots/verification.json"
done
rtk proxy "$PY" -B "$PACKET/compare_phases.py" "$COHORT" \
    "$OUT/phase-2" "$OUT/phase-9" "$OUT/summary.json"
~~~

The regenerated paid receipts retain the run's source paths as provenance. When relocated, compare the list of digest values in the source dictionary and all other paid fields directly. The regenerated summary's hashes of those paid receipts follow the relocated provenance. Every underlying row, construction record, and comparator byte count is part of the comparison.

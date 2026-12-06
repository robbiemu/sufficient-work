# Certifying a prefix of the last ranking

A reader can recover an exact next batch by reading a prefix of its last full ranking. This uses a bound from the observed denominators at the next checkpoint. It applies to the original Eq. 4 score with nonnegative fixed coefficients.

For each participating head, let `Z0,T0` be the denominators at the cached ranking and `Z,T` the current positive denominators. Put

\[
u=\max_h\max(T_{0h}/T_h,\ Z_{0h}/Z_h).
\]

Every surviving score is at most $u$ times its old shared score. Each term separately satisfies this inequality, and taking a maximum over the heads preserves it. This also works when a subset of the heads participates now and the cached shared score included those heads.

Store the cached ranking and round each cached score upward. Refresh the exact scores of pages in its prefix and keep the best requested count. Once the smallest score in that batch strictly exceeds (u) times the next unread cached score upper bound, every later page is below the cutoff. Sorting the retained candidates gives the exact order, breaking ties by page ID. When the bound fails, keep testing pages or perform a full rank. The screen tries at most a quarter of the live pages, with a minimum budget of one batch. The smaller control tries only the batch itself.

## Paired score replay

Every method reproduced the same ordered batches as full exact-rational ranking of the represented nominal score planes. The exhaustive comparison is a replay check outside the modeled selection path. The panel uses offset zero in both KV groups of layers 0 and 27 for eight prompts per panel, with a 32-round ranking schedule. We used the fifth panel for development. The rule using the block box in layer 0 and the certified prefix in layer 27 was then checked on the disjoint sixth panel.

| Panel and layer | Full scan | Existing 16-page box | Certified prefix |
| --- | ---: | ---: | ---: |
| Fifth, layer 0 | 25,714,944 B | 8,404,032 B | 29,977,140 B |
| Fifth, layer 27 | 25,714,944 B | 11,971,984 B | 9,009,516 B |
| Sixth, layer 0 | 25,767,552 B | 8,343,920 B | 30,582,924 B |
| Sixth, layer 27 | 25,767,552 B | 11,865,296 B | 9,212,856 B |

The layer-27 prefix selector beat the box on 16 of 16 fifth-panel groups and 15 of 16 sixth-panel groups. It certified 395 of 512 sixth-panel layer-27 batches without a full rank. Over the first eight rounds in that layer it cost 4,529,856 B versus 4,808,800 B for the box. Over the first 16 it cost 6,085,080 B versus 7,678,656 B. The layer rule reduces pooled selection bytes versus the box alone by 14.54% on the fifth panel and 13.12% on the sixth. The batch-only attempt cost more than a full scan in both layers and panels.

These are modeled logical selection bytes. Reads and writes of the cached rank are priced at 12 bytes per record, for a 32-bit page ID and one binary64 upper score. Both tested layer-27 comparisons still favor the prefix rule when those records cost 16 bytes. Refetches after a failed attempt are charged. Coefficient pairs use the same 16-byte rate as the archived box replay. Working masks, denominators, comparisons, sorting scratch, physical cache lines, and exponent storage beyond this model can affect execution. The replay stops on the ranking schedule and measures no output-certificate or KV-page savings.

## Reproduce

Run from the repository root. The BF16 captures follow the [fifth-panel instructions](../../rekv-solve/directional/resident/fifth/README.md) and the [fresh panel instructions](../opportunity/README.md).

```sh
python3 -B artifacts/rekv-followup/stability/replay_rank_prefix.py --captures "$FIFTH"
python3 -B artifacts/rekv-followup/stability/replay_rank_prefix.py --captures "$SIXTH" \
  --manifest 460f30a4c6c5bb6230a3010159fb5f980506dc77def9b96b7abc117530461a76
```

[Fifth receipt](fifth.json) · [Sixth receipt](sixth.json) · [Existing block index](../../rekv-solve/mixed-selection/README.md)

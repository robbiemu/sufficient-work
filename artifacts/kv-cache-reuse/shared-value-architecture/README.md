# Exact dictionaries for shared value heads

SkipV1Former routes half of each later layer's value heads directly from the first layer. An exact representation of a routed value tensor can serve every consumer. The consumer still computes its own logits from its own keys. If the decoded values agree word for word with the shared tensor and attention keeps the same evaluation order, its output is identical. The argument requires bit-identical value routing. [Wu et al., NeurIPS 2025](https://proceedings.nips.cc/paper_files/paper/2025/hash/cf326db238429dac58625977f6fb8265-Abstract-Conference.html)

We checked this interface on a two-consumer fixture. It uses the six pinned Qwen greedy histories at their last recorded positions. The fixture wires one layer-0 KV group's values into one group at each of layers 13 and 27. It keeps the captured keys, queries and other value group at each layer. With both full-table and bounded readers, all 12 resulting fixture outputs match the corresponding raw-operand computation bit for bit. The unchanged Qwen values produce different shared-group outputs in all 12 cases. The repository accompanying the SkipV1Former paper supplies training code. The Qwen routing fixture measures representation and reads under the stated interface. [Reference implementation](https://github.com/Zhoutong-Wu/SkipV1Former) · [Receipt](fixture.json)

The writer stores a shared dictionary of distinct BF16 value words and a 16-bit ID per sealed position. It keeps the exact suffix. The two readers pay the packed keys and exact BF16 values in the other group as common costs. The alternative aliased stream is the matched full 4/6/8-bit row-relative codec with its exact suffix. Its archived traffic follows from the layer-0 value operand, which both consumers share. [Complete coded reader](../projection/coded_value_stream.py)

| Replay schedule | Two-layer reads as a share of its coded-alias comparison |
| --- | ---: |
| Both consumers load the full exact prototype table cold | 87.28%–90.55% |
| Both consumers use an initially cold 256-entry cache | 95.13%–99.04% |
| One exact prototype table stays resident for the pair | 93.27%–95.11% |

For the resident comparison the full coded alias stream can also stay resident after one load. The exact prototype table occupies 0.69–1.24 MB, and the coded alias stream occupies 2.19–4.38 MB. The table reader pays a fresh index and exact tail scan in each consumer. Construction writes, cache misses and per-layer output hashes are in the receipt. The result supports reuse under exact routing and the stated memory schedules. Latency and trained-model quality are unmeasured. [Physical replay](replay.py)

## Reproduce

Use the pinned greedy operands and the Python imports in the parent replay driver. Include its layer0 directory on the import path. From the checkout root, pass the greedy manifest and matching baseline.

    python -B artifacts/kv-cache-reuse/shared-value-architecture/replay.py "$GREEDY_BF16" \
      artifacts/kv-cache-reuse/greedy-manifest.json artifacts/kv-cache-reuse/greedy-baselines.json.gz fixture.json

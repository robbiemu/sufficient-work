# Lazy candidate retrieval in a KV hierarchy

This packet pairs an exact-arithmetic retrieval proof with offline read ledgers. The reference is Li's perturbed sampler at v1. The pinned repository evidence is revision b8cfa9896a969b7dba3adb365ce7827de0de1aee. [K3 question](../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Li, §4.4 and Appendix A.9](https://arxiv.org/html/2610.24991v1#S4.SS4)

## Exact law and work

Run the two standalone fixtures with Python 3 from the repository root.

~~~sh
python3 -B artifacts/kv-lazy-tree/check.py
python3 -B artifacts/kv-lazy-tree/check_independent.py
~~~

The first checks 1,024 assignments, 279 outcomes, and 15 shadow identities. Its corrupted split has history total variation $431/16384$. The independent fixture checks 4,096 assignments and 10 identities. Under a deliberately false-probe-dependent schedule, the actual hit probability is $1/2$ and the invalid shadow prediction is $3/8$. [Main proof](proof.md) · [Weighted extension](anchor.md) · [Scope and profile obstruction](scope.md) · [Proof review](../../records/be847af1-7b86-4c4c-8609-4559e96440f6.md)

## Paired leaf and tile replay

The seventh engineering panel is eight near-32K Qwen2.5-1.5B-Instruct prompts, two layers, two KV groups and eight fixed offsets. Reconstruct the BF16 operands with the pinned engineering capture protocol. The original-panel subset consists of the four SHA-bound Spark exports produced by the earlier K3 sprint. These replays require NumPy 2.5.5 and those operands. [Engineering capture and pins](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/artifacts/rekv-engineering/README.md) · [Spark export protocol](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/artifacts/kv-summary-sprint/README.md)

Use a scratch directory so the imported helpers and evidence match the baseline. Set the seventh_bf16 and spark_exports shell variables to the respective captured input directories.

~~~sh
set -o pipefail
baseline=b8cfa9896a969b7dba3adb365ce7827de0de1aee
replay_root=$(mktemp -d)
git archive "$baseline" scripts \
  artifacts/rekv-engineering/panel/pins/manifest.json \
  artifacts/kv_decoder_fresh_continuation_manifest.json \
  artifacts/kv-summary-sprint/replay_li_levels.py \
  artifacts/kv-summary-sprint/li-spatial.json.gz \
  artifacts/kv-summary-sprint/spark-dense-reference.json.gz \
  | tar -x -C "$replay_root"
cp artifacts/kv-lazy-tree/replay_leaf_width.py \
  artifacts/kv-lazy-tree/check_spark_subset.py "$replay_root/"
replay_imports="$replay_root/scripts:$replay_root/artifacts/kv-summary-sprint"
PYTHONPATH="$replay_imports" python3 -B "$replay_root/replay_leaf_width.py" \
  "$seventh_bf16" "$replay_root/seventh.json.gz"
PYTHONPATH="$replay_imports" python3 -B "$replay_root/check_spark_subset.py" \
  "$spark_exports" "$replay_root/spark.json.gz"
python3 -B artifacts/kv-lazy-tree/audit_operands.py \
  "$seventh_bf16" "$replay_root/artifacts/rekv-engineering/panel/pins/manifest.json" \
  "$replay_root/seventh.json.gz"
~~~

The replay gives the same final levels and true sample set to every width and layout. A physical tile charges all its keys as soon as any row in it is required. Append byte ledgers count completed 1,024-row spatial seals. The incomplete chronological suffix and execution timing are outside that ledger. [Seventh-panel receipt](seventh-leaf-width.json.gz) · [Original-panel check](original-spark-leaf-width.json.gz) · [Independent replay review](../../records/51d6ceb3-dda2-4bde-ac41-bb186ca42df3.md)

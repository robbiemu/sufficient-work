# Portable reproduction of the frozen norm-sampling study

Run from the repository root with Python 3.12 and NumPy 2.3.5. The deposited native inputs have the same hashes as the original author's capture folder. No model download is needed to replay the sampling study.

```sh
N=artifacts/kv-cache-reuse/li-k-search/norm-sampling
R=artifacts/kv-cache-reuse/li-k-search/review/norm-sampling
sha256sum --check "$N/SHA256SUMS"
sha256sum --check "$R/inputs.sha256"
sha256sum --check "$R/SHA256SUMS"
python3 -B "$N/check.py" | diff -u "$N/check-receipt.json" -
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B "$N/native.py" \
  --capture artifacts/kv-cache-reuse/li-k-search/native-screen/capture \
  --output /tmp/li-k-native-norm-replay.json
cmp /tmp/li-k-native-norm-replay.json "$N/native-receipt.json"
```

The author's original input list and sample command retain the machine-specific path used at the time of the experiment. The independent review's input manifest above uses repository-relative paths. Both refer to identical capture bytes. The [independent review](../review/norm-sampling/review.md) supplies its separate check and observer commands.

The original design calls one comparator's output target “BF16.” The frozen theorem, count decisions and issued-word check use **FP32 output on BF16 operands**. This clarification preserves the original design record. The reported traffic is a floating-point expected source-occupancy calculation after a charged full-key scan, with scratch and arithmetic outside that byte table; it is not a latency measurement or an implementation of the general geometric theorem.

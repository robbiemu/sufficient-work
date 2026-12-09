# Independent sorted-rank-run check

I reran `rank_runs.py` in the pinned environment. The six-call receipt matched byte for byte, with SHA-256 `a45e2e29fcc3c96c4c9fc2cc72160cd57f254b78dbd96623a41569dd54ad9193`. The rank reader source and snapshot receipt hashes are `744a8e2f8a038bb63a47dd1ff766a5273e5ccf8bf984c16de71e864596563426` and `36120b1e318e17fb294d91064de1f810d73aeadc6e6faaf46dde866e186d8a53`, respectively.

The independent checker reconstructs every selected phase's four score vectors from the serialized runs and sorts their combined entries directly. The selected ID hashes, number of popped entries, and stream-line counts agree at all six endpoints. The combined log normalizers agree with a direct shifted exponential sum using `math.fsum` within $1.333\times10^{-15}$. The snapshot and the run-backed reader agree on the paid sparse reader's bytes, audit address hashes, guard decisions, and FP32 word hashes before adding rank-run charges.

Each rank query reads one 128-byte directory, one header per live run, and each touched stream line once. It also pays one 16,384-byte temporary ID-list write and one 16,384-byte read. The sparse reader already charged the latter. Joint K/V bytes before the common 128-byte norm are 3,667,456 / 3,525,248 at 16K, 4,099,968 / 4,158,336 at 32K, and 6,424,704 / 4,920,448 at 64K. All six exceed their matched split-reader bills.

For widths $w=128,256,\ldots$, there are $\lfloor m/w\rfloor$ completed run records over $m$ rows, each occupying $128+128w$ bytes. Each completed run with $w\ge256$ consumes $256+128w$ child bytes. Taking differences of the cumulative sums reproduces all twelve publication receipts. The live records take $128m+128\operatorname{popcount}(m/128)$ bytes. Per-seal raw rank input is 256 bytes per new row, and the directory costs a 128-byte write. The cold and three subsequent 128-row seals show one small sibling merge after cold build. The totals through $m$ rows are $O(m\log m)$ for immutable publication transfers and retained historical arenas under this model.

In exact arithmetic the first occurrence of an ID in the combined order realizes its maximum normalized head score. Each ID can consume at most four pops, so the query stops by $4(K-1)+1$ pops. An exact-tie test with four identical heads, two live runs, and equal highs at IDs 4095 and 4097 passed at that bound. A rounding boundary appears at 4,224 rows with all BF16 keys zero except row 4096's first coordinate equal to one, and all four anchors equal to $2^{-52}e_0$. FP64 log-normalizer subtraction erases this small lead and the run reader keeps ID 4095. The dense FP64 probability computation retains the lead and keeps ID 4096. Generalize the ordering argument in exact arithmetic and limit FP64 equivalence to the measured panel.

From the worktree, with the original protocol's paths and `CHECK` pointing at the independent script, use the following commands.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rtk proxy "$PY" -B "$PACKET/rank_runs.py" "$REPO" "$RAW" "$CFG" "$HULL" "$GROWTH" "$OUT/rank-runs.json" "$PACKET/fractional-final.json"
rtk proxy cmp "$OUT/rank-runs.json" "$PACKET/rank-runs.json"
rtk proxy "$PY" -B "$CHECK" "$PACKET" "$RAW" "$CFG"
~~~

# Row-zero inventory on an unselected origin probe

The frozen grant replay always reads row zero before it chooses the best reference from row zero and the exact suffix. When a rank excludes row zero, every head can choose a suffix origin and the subsequent sample can leave row zero unproposed. The original accounting in this case misses one 256 B K row. The four-head 1,040-row synthetic reproduction sees 1,026 original K rows and the old inventory reports 1,025. Every measured rank includes row zero. [Independent boundary receipt](../review/grants/origin_accounting_fixture.json)

The derived repair adds row zero to the initial read inventory, plus the separate slack, spot-check and paired-cap price calculations. Its independent raw and slack checks count all 1,026 K rows with no proposals. The selected 64K and ladder receipts, rerun with the repaired raw accounting, agree on all entries after omitting the source-code hash. [Repair script](repair_origin_accounting.py) · [Integrated independent recheck](../review/grants/repair-recheck.json)

~~~sh
rtk proxy "$PY" -B "$PACK/repair_origin_accounting.py" "$PACK" "$FIXED"
rtk proxy "$PY" -B "$REVIEW/repair_recheck.py" "$REPO" "$PACK" "$FIXED" > "$OUT/repair-recheck.json"
rtk proxy cmp "$OUT/repair-recheck.json" "$REVIEW/repair-recheck.json"
~~~

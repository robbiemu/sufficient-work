# Independent regional replay

The independent reviewer reran the 48-invocation transfer and the three selective-value receipts. The gzip results matched the recorded parent receipts byte for byte. The audit rebuilds native key and value classes, the exact packed and synopsis records, group bytes, shared position-line identities and the summed layer bill. [Regional audit](audit.json) · [Parent receipts](../README.md)

In the frozen all-value reader, group 1 closes 45–143 entire two-position exact-key records per invocation. Both positions have distinct post-RoPE keys and identical values. Group 1 reads the pair synopsis and group 0 opens those classes. The shared posting lines and both value banks are paid. The independent score audit checks 1,511,616 singleton and 33,360 pair head intervals and independently encloses the largest realized error at 2.202% of weighted value RMS. The maximum ordinary unopened mass is 7.166%, above K3's 2.5% target. [Directed witness](dense.json) · [K3 criterion](../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

With selective values on both sides, the independent audit reproduced every mask, group bill and pairwise total across all 122 calls. On held-out 16K RULER seed 41 at offset 3, regional keys save 11,648 bytes outside the values. The mass enclosure opens 200 additional value prototypes in group 0 and 72 in group 1. The 69,632 additional value bytes bring the layer total to 1,521,920 bytes against 1,463,936 with full keys. [Development masks](audit-sparse-values.json) · [Near-32K masks](audit-sparse-transfer.json) · [Fresh masks](audit-sparse-fresh.json)

The construction audit reproduces the all-value cold transcode economics under the assumed local workspace. An extra native post-RoPE read turns all six warm-plus-publication comparisons into losses. The query selector uses local decision arrays and the line model excludes their internal traffic. [Construction accounting](../README.md#construction-scratch-and-scope)

Run with Python 3.12.10 and NumPy 2.5.5. Use the native capture roots and exact dictionary roots identified in the parent reproduction instructions. The optional oracle control is retained as a separate receipt. [Inputs and commands](../README.md#reproduction) · [Checked subset](oracle-two.json.gz)

```sh
repo=/path/to/sufficient-work
policy=$repo/artifacts/kv-cache-reuse/prototype-regions
python_bin=/path/to/pinned/python
out=/path/to/scratch

rtk proxy bash "$policy/review/reproduce.sh" "$repo" "$policy" \
  "$GREEDY_BF16" "$GREEDY_JOINT" "$SEVENTH_BF16" "$SEVENTH_JOINT" \
  "$MIDDLE_BF16" "$MIDDLE_JOINT" "$python_bin" "$out"
rtk proxy cmp "$policy/review/oracle-two.json.gz" "$out/oracle-two.json.gz"
```

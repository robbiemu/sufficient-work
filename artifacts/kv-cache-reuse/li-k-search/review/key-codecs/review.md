# Independent review of the whole-key compression control

All 168 native frames reproduce byte for byte, and every frame decodes to its original BF16 key words. The stronger whole-key control removes five previously winning no-mark comparisons across three group calls. The strict win counts for both registered primary resolutions survive. The unit is one cold two-head group call with 128-dimensional keys. Each panel has three layers and four prefix lengths. [Independent receipt](receipt.json)

## Cold source and index bytes

The earlier comparison requires a strict win over raw full-K, the historical DEFLATE full-K, the frozen four-bit eager reader, and all four cap-only readers. The expanded comparison adds the smallest of the seven framed whole-key layouts. All three full-key controls buy exactly the value-row union and pool norm lines required by the complete historical full-key certificate. The mass criterion permits at most 1/40 omitted attention mass. The RMS criterion bounds the output error by 5% of the original attention-weighted RMS value norm. Each criterion is a separate cold call.

| Panel and policy | Mass, earlier | Mass, expanded | RMS, earlier | RMS, expanded | Mass vs new full-K alone | RMS vs new full-K alone |
|---|---:|---:|---:|---:|---:|---:|
| Alice, four-cell marked | 0 | 0 | 0 | 0 | 0 | 0 |
| Alice, sixteen-cell marked | 5 | 5 | 4 | 4 | 5 | 5 |
| Alice, sixteen-cell no-mark | 6 | 5 | 6 | 5 | 5 | 5 |
| CPython, four-cell marked | 0 | 0 | 0 | 0 | 0 | 0 |
| CPython, sixteen-cell marked | 4 | 4 | 1 | 1 | 4 | 2 |
| CPython, sixteen-cell no-mark | 5 | 4 | 4 | 2 | 4 | 2 |

The five changes are Alice layer 13 at 4,098 rows for both criteria, CPython layer 13 at 4,097 rows for both criteria, and CPython layer 27 at 4,098 rows for RMS. Every surviving strict win on CPython occurs in layer 27. The per-call ledger preserves losses, exact margins and all eight comparator totals. [Independent receipt](receipt.json)

For example, in the CPython layer-27 RMS call at 4,098 rows, the frozen full-key criterion retains 565 distinct value rows, costing 144,640 B, and reads 7,936 B of pool norms. The new key frame costs 745,216 B, yielding a complete bill of 897,792 B. The no-mark reader costs 971,136 B. Its previous 27,264 B saving against the 998,400 B historical minimum becomes a 73,344 B deficit. Both byte-plane layouts occupy 745,216 B after framing. The registered tie rule selects global byte planes, ID 2. [Independent receipt](receipt.json)

## Frames and exactness

The C encoder shifts unsigned words and writes individual bits into their specified octets. Its decoder visits the original rows in chronological order and calculates the byte or bit address for each requested word. In the coordinate bit layouts, bit plane boundaries can fall inside an octet. In the adjacent-row XOR layouts, the previously recovered original row determines the next row. These implementations share neither NumPy's transpose/pack/unpack path nor the author's codec functions. Both publishers use the registered zlib level 9 compressor, with runtime version 1.3.2. [Reference layouts](planes.c) · [Checker](check.py)

The checker builds each 128 B descriptor from its fields, independently parses a frame's magic, codec ID, level, dimension, row count and both lengths, validates the 96 zero descriptor bytes and the final alignment bytes, and requires a complete zlib stream. It compares the actual payload length, frame length, frame digest and restored input digest for every candidate. For each call it retains the current best frame in scratch, writes the winner to a temporary file, then rereads and decodes the bytes using only the frame. A distinct raw-K endpoint remains available as a separate complete comparator. [Checker](check.py)

Global byte planes win 6 Alice calls and 8 CPython calls. Coordinate byte planes win the other 6 and 4 calls. The two CPython layer-27 short prefixes tie on aligned frame size. The earlier plain serialized DEFLATE frame matches codec ID 1 in all 24 calls. The new frame saves 99,456 to 507,776 B per call against it. Eleven fixtures exercise each possible row-count residue modulo eight, the registered signed-zero example, a seven-way size tie, and all 65,536 possible word patterns. In the deterministic 17-row high-entropy fixture all seven real frames cost 4,608 B, and the raw words cost 4,352 B. The writer still chooses framed codec ID 1. [Independent receipt](receipt.json)

The frozen source comment attributes both signs of zero to the native arrays. Their six complete native key matrices contain 5,099 positive-zero words and zero negative-zero words. Signed negative zero is covered by the registered three-row fixture and the exhaustive word-pattern fixture. All seven layouts preserve the original bits in both. [Frozen source](../root-aggregate-controls/full_key_codecs.py) · [Independent receipt](receipt.json)

The replay also checks the six capture-file digests and every archived array digest, computes the original BF16 dot rankings on an exact integer lattice, and reconstructs both heads' ordered retained IDs using the frozen full-key stopping counts. All 96 head-level retained-ID hashes match. The checker independently charges each value union, the RMS pool-norm stream and the primary/secondary ledger including the tape where applicable, then checks all 144 strict method comparisons. The independent aggregate-reader review addresses how the original stopping counts and certificates were obtained. [Inputs](inputs.sha256) · [Aggregate-reader review](../aggregate-mass/review.md)

## Construction and four queries

Under the source/index accounting contract the writer can stage one complete original K prefix, test seven candidates in reusable working memory, and retain its best frame. The construction bill charges the original backing read and one selected-frame write. The query reads that frame in full. The author materialized and checked each candidate and published digests and byte counts. The review also wrote and reopened the actual winning bytes. Across 24 calls the original prefixes total 62,923,776 B, the seven compressor inputs total 440,466,432 B, and the selected frames total 42,422,912 B. The bit-plane reference decoder allocates a byte per bit, an array eight times the raw-key byte count. All selected native query frames use byte planes. The metric measures cold backing bytes with reusable working memory and leaves CPU time, total temporary traffic and device latency unmeasured.

Each layer has four distinct current K lengths, so there are four separate whole-key frames, even for adjacent prefix lengths. Their original-key construction reads total 10,487,296 B per layer. With one cold query at each length, the compressed full-key total exceeds the raw full-key total by exactly twice the sum of the four selected frame sizes. The two sums share the value reads, pool norm reads and applicable 4,194,048 B norm construction. The common original K/V append is omitted from both sides. The aggregate reader's earlier two-requested-pool-prefix publication schedule remains available in the receipt for comparison.

| Panel | Layer | Four selected frames, B | Raw mass, B | Framed mass, B | Raw RMS, B | Framed RMS, B |
|---|---:|---:|---:|---:|---:|---:|
| Alice | 0 | 6,658,432 | 12,911,872 | 26,228,736 | 17,519,872 | 30,836,736 |
| Alice | 13 | 7,409,920 | 11,804,928 | 26,624,768 | 16,075,520 | 30,895,360 |
| Alice | 27 | 7,216,384 | 10,625,024 | 25,057,792 | 14,990,592 | 29,423,360 |
| CPython | 0 | 6,336,128 | 12,912,384 | 25,584,640 | 17,381,376 | 30,053,632 |
| CPython | 13 | 7,443,456 | 13,013,504 | 27,900,416 | 17,419,520 | 32,306,432 |
| CPython | 27 | 7,358,592 | 10,675,200 | 25,392,384 | 15,364,352 | 30,081,536 |

Raw full-K costs fewer construction-plus-query bytes than every tested aggregate policy in all twelve panel/layer/criterion workloads. The stronger frame narrows the cold-reader comparison wherever the earlier compressed baseline had been generous. Repeating queries at a frozen checkpoint would change the number of reads per frame publication. [Independent receipt](receipt.json)

## Scope and replay

Alice is the development text. The CPython source and both attention policies were selected before the code-panel reader ran. Its execution completed at 08:23 UTC on 12 December 2026. The seven transforms were registered in-session at 08:40 UTC after the original attention outcomes and before this compressor sweep. The expanded comparison therefore stress-tests the recorded cold-byte result retrospectively on these two texts and this Qwen3-0.6B revision. Across these seven reversible representations, the cheapest frame depends only on the original key words and the current prefix length. [Reader registration](../../aggregate-native/reader-registration.json) · [Completed evaluation](../../aggregate-native/execution-complete.json) · [Codec registration](../root-aggregate-controls/codec-registration.json)

The complete author receipt has SHA-256 06e534cc6b677a2fced3fa4d3a968445cf9bc850a4a6ffcb2ff815e146435cb3. Its separately shared development extraction has SHA-256 bc4732d4a1cad7530cfc4b49d1856446d191b485f9f5c0e558cb169a7777afb7. The latter contains exactly the twelve Alice calls and their six summary cells. [Full codec receipt](../root-aggregate-controls/full-key-codecs.json) · [Alice extraction](../root-aggregate-controls/alice-only-codecs.json)

Both SHA-256 lists use paths relative to the repository root. From there, a C99 compiler named cc and Python with NumPy can reproduce the receipt.

~~~sh
audit_dir=artifacts/kv-cache-reuse/li-k-search/review/key-codecs
sha256sum --quiet -c "$audit_dir/inputs.sha256"
sha256sum --quiet -c "$audit_dir/SHA256SUMS"
replay_dir=$(mktemp -d)
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 python "$audit_dir/check.py" --output "$replay_dir/receipt.json"
cmp "$audit_dir/receipt.json" "$replay_dir/receipt.json"
~~~

# Root stress controls for aggregate native certificates

Two independent checks narrow the concrete reader claim: a valid BF16 input can exceed the frozen proxy exponent evaluator's width, and better reversible whole-key layouts remove several apparent cold-byte wins. All original policies and receipts remain unchanged.

## A supported native gap can overflow the proxy representation

`wide_gap.py` constructs the source directly from uint16 words. Keys alternate between -1 and +1 in coordinate zero; one key has `0x3200` in coordinate one, representing $2^{-27}$. Both query heads have 1 in coordinate zero and $2^{-27}$ in coordinate two. Other coordinates are zero. The physical dot products are just -1 and +1, but the paid common dot lattice has exponent -54.

The native gap is $2^{55}$ and evaluates successfully to floor ticket 7,547,734,707,282,599. The 16-cell proxy expands the common grid and creates gap $31\cdot2^{63}$, which needs 68 bits. The frozen eight-digit radix-256 evaluator raises `IndexError` before issuing a certificate. The independent aggregate reviewer found the same phenomenon with a separately constructed input. Both witnesses are retained. [Root source](wide_gap.py) · [Root receipt](wide-gap.json) · [Independent witness](../aggregate-mass/boundaries.json)

This limits the prototype's numeric success domain; it does not refute the real-arithmetic residual inequality. Every archived native call finishes within the domain. A future implementation can use a wider evaluator or an explicit paid fallback, with a newly frozen source and validation.

## A stronger lossless full-key comparator

The [registered stress plan](codec-plan.md) fixes seven reversible word layouts before compression: original little-endian, global byte planes, global bit planes, coordinate byte planes, coordinate bit planes, and the last two after adjacent-row XOR. Each is compressed with zlib level 9. Every candidate has a self-describing 128-byte header, codec ID, shape, lengths, and aligned payload. Choose the smallest complete frame, ties by increasing codec ID. The raw-K algorithm remains separately available.

The 24-call source receipt was frozen after the original aggregate outcome, so this is a retrospective baseline check. It preserves all seven actual payload sizes and digests for every call. A fresh reviewer implemented independent C bit shifts and address calculations, reproduced all 168 frames byte for byte, wrote and reopened each winning frame, and recovered every original word. The review also reconstructed all 96 retained-value ordering hashes and all 144 policy comparisons. [Author codec and receipt](full_key_codecs.py) · [Complete receipt](full-key-codecs.json) · [Independent audit](../key-codecs/review.md)

| Strict complete cold-call wins against all cap policies, historical controls and the new full-key frame | Alice ordinary | Alice RMS | CPython ordinary | CPython RMS |
| --- | ---: | ---: | ---: | ---: |
| Four-cell primary | 0/12 | 0/12 | 0/12 | 0/12 |
| Sixteen-cell primary | 5/12 | 4/12 | 4/12 | 1/12 |
| Sixteen-cell no-mark secondary | 5/12 | 5/12 | 4/12 | 2/12 |

The improved comparator removes five no-mark wins across three calls. It saves 99,456–507,776 key-frame bytes versus the historical losslessly compressed full-K control. All selected native frames use global or coordinate byte planes. The bit-plane reference's eight-times-expanded temporary array belongs to candidate construction and bit-plane decoding; it is not used by the selected native query frames.

The frozen source comment incorrectly attributes negative zero to the native key arrays. They contain 5,099 positive zeros and no negative zeros. Both zero signs are instead covered by the three-row fixture and the independent exhaustive-word fixture. Bit identity, including those signs, is preserved. The source remains frozen, and this correction accompanies it.

One original-K backing read plus one winning-frame write prices a publisher retaining the source and current best frame in working memory. It excludes the seven trial encodes, inversions and temporary buffer traversals. The reviewer separately counts 440,466,432 bytes fed to trial compressors and 42,422,912 bytes in winning native frames. This is cold source/index accounting, with no claim about CPU time, total memory traffic or device latency.

With one query at each of four distinct lengths per layer, construction and rereading make the framed full-key workload cost exactly twice the sum of its selected frames more than raw full K, with identical V and applicable norm costs. Raw full K also beats every aggregate policy in those twelve panel/layer/criterion workloads. An append-friendly block format or more queries per publication needs a separate accounting and experiment. [Independent lifecycle table](../key-codecs/review.md#construction-and-four-queries)

`alice-only-codecs.json` is an exact development-text extraction supplied to the later compact-bound author. It contains no CPython outcomes. Its source receipt and byte identity are pinned in the independent review. This maintains that author's isolation while making the stronger baseline available on Alice.

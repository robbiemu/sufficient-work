# Checked dithered complement reader

The revised sparse gate returns a dense-completion request when the published pool norm is zero, the exact suffix cannot establish a positive retained-energy lower bound, or the projected query is outside the checked domain. At each active head it also checks the purchased known mass and energy and handles ambiguous anchor eligibility. The dense path uses the existing exact-shift issuer in `projected-bounds/screen/range_completion.py`. It reassembles previously paid K and V from the query-local store, buys the remaining addresses, and certifies the emitted FP32 vector. A range-domain rejection reserves the full packed setup as a conservative charged upper even if it occurs before a cell decode.

The two frozen queries reproduce every original receipt field, including both sparse outputs, all gate stops, the missed-count and missed-HT receipts, and the earlier dense-control hashes. Cold and seal still read 3,038,848 and 3,137,280 K bytes, plus 497,920 and 117,760 V bytes. The paired joint margins are 221,440 and 260,736 B. Both queries consume 59,024 code records. [Paid receipts](paid-final.json) · [Recent-seal failure](recent-boundary-final.json) · [Archive comparison and boundary tests](boundaries.json)

## Randomness and publication

The measured implementation regenerates the public digit stream with a fixed Philox seed. The concentration theorem assumes independent public uniform 16-bit digits, independent of the fixed cache, query, selection and original Li marks. Each lemma applies to a fixed exogenous input under its stated law. The fixed-seed replay demonstrates the decisions on that tape. Supplying an actual independent tape from charged memory changes the result. The 7,555,072 digits used in each successful query require at least 15,110,144 additional bytes in a row-addressed tape. The current page-shaped generator produces 8,290,304 digits cold and 8,323,072 at seal before selecting the relevant rows. Fetching those complete page digits from memory would add 16,580,608 and 16,646,144 bytes. These separate tape accounts exceed the split margins. A public common source available without charged memory traffic, or a justified finite-generator distributional model, is consequential for an operational confidence claim.

The writer persists its eight row-zero anchor scores in a 64-byte payload on a 128-byte line, and charges an append read of that line. This makes cold metadata 2,687,104 bytes. An append writes 6,272 B of metadata, reads the 512-B previous native rail and 128-B anchor line, and can reuse the writer's 41,088 B of static basis, widths and anchors. The ledger includes the separate reload alternative. The common value-norm record has its own charges. A zero-span published coordinate decodes exactly. An equal but off-rail collection of projected coordinates can have nonzero outward rail span and positive variance proxy.

## Regression fixtures

| Fixture | Dense proposal or ceiling | K / V / norm |
| --- | --- | --- |
| All three original values zero | Exact zero vector and zero error | 896 / 768 / 128 B |
| Zero purchased energy and a nonzero omitted value | Directed relative RMS upper 4.114×10⁻¹² | 896 / 768 / 128 B |
| An original logit with common unscaled dot 2¹⁰⁰ | Exact-shift FP32 first coordinate 0.613714695, directed relative RMS upper 2.705×10⁻⁸ | 69,760 / 33,024 / 128 B |

The last fixture has 64 values −1 and 65 values +1. Its positive-valued keys differ by 16 in the unscaled two-coordinate dot. The old unshifted binary64 proposal loses that difference and returns 0.007751938. The checked query declines the out-of-domain projection and charges 36,736 B of packed setup. The exact-shift proposal agrees with the two-point softmax and reuses the already purchased raw operands.

Run from the pinned evidence worktree, with the same Python and single-thread environment as the initial packet. Set CHECKED to this directory and ORIGINAL to its earlier subdirectory. Export K_SMOLLM3_CONFIG with the authenticated model config and use fresh output paths. [Derivation of the mass bound](protocol.md)

~~~sh
rtk proxy "$PYTHON" -B "$CHECKED/dither_mass.py" "$PWD" "$RAW" "$OUT/paid-final.json"
rtk proxy "$PYTHON" -B "$CHECKED/dither_mass.py" "$PWD" "$RAW" "$OUT/recent-boundary-final.json" --recent-runs 0
rtk proxy cmp "$OUT/paid-final.json" "$CHECKED/paid-final.json"
rtk proxy cmp "$OUT/recent-boundary-final.json" "$CHECKED/recent-boundary-final.json"
rtk proxy "$PYTHON" -B "$CHECKED/check_boundaries.py" "$PWD" "$ORIGINAL" "$CHECKED" "$OUT/boundaries.json"
rtk proxy cmp "$OUT/boundaries.json" "$CHECKED/boundaries.json"
~~~

# Independent check of the pre-search size and work bounds

**Supports the [corrected result](../../serving/bound/README.md).** From the [supplied loss tables](../../plans/clipping.md), all 168 maps pass the logical search limits and certify strictly fewer bytes for the complete list of efficient prices with one witness each. The [inputs](inputs.sha256) pin manifest `ec5573580b5e` and README `bf5fc75221a6`. This internal Codex review assumes correct calibrated cells.

## Why the screen works

Each signed elimination replaces one bit without raising either loss anywhere in the current box. Composing the replacements preserves every efficient pair, including through ties. At fixed shared weights the two task minima are jointly feasible because their activation blocks are private. Thus $u$ free weight bits give at most $n=2^u$ efficient pairs. The contract allows any attaining mask. A common activation trading $(1,0)$ against $(0,1)$ would break that count.

A flip changes only the selected weights and their interactions with each block. Maximizing the **sum** of their changes per block respects the shared block bit. Nonpositive task maxima with one strict imply dominance at the same activation for every completion. Further exclusions of the improved mask cause no problem since the sum of losses strictly decreases along every move. The bitset divisor produces alternating runs of length $2^j$ by geometric summation. I checked their effect with explicit sets.

Every power of two dividing all offsets and signed terms divides all losses. Keeping positive increments bounds each nonnegative loss from above, including mixed terms. The all-zero stream takes one bit per field without a shift. Masks use at most $g+8$ bits. I counted separate stream padding, a sign bit throughout the signed stream when any term is nonzero, and 56 framing bytes.

With $m$ remaining activation assignments, each branch charges at most $\sum_{i=0}^u 2^i=2n-1$ admissions over binary levels. Merge $j\ge2$ charges at most $jn$. The old list plus three times the transition input takes at most $(j-1)n+3n/2\le2mn$ logical slots. Initial reservations and twice the combined list also fit. This assumes the [original solver](../../calibration/block_search.py) starts with an empty meter and no retained comparison list. It skips the pattern exclusions, so its work bound still uses $n$.

## Replay and challenges

[Independent code](replay.py) decoded both formats without solver imports, recomputed the screen from coefficients, evaluated 276,393 reduced assignments and rebuilt the meter by sorting partial sums. It verified every witness and matched the decisions, lengths, digests, admissions and peaks of [both passes](replay.txt). Weight counts suffice on 165 maps. Pairs certify two more and triples the last. The 375 nonempty trials produced 30 rules, passing 929 joint activation checks per pass.

The original README `80f2ba1fe9a6` reported one triple cut on map 131. Both records show 26 pair cuts followed by **two** triple cuts. The regression checks 232, 216 and 204 survivors, bounding storage at 8,872, 8,264 and 7,808 bytes against 8,052. Of the 7,988 removed masks, 1,138 moved to an already removed target. Every chain reached a survivor within seven steps.

[Small controls](controls.py) include all 256 binary one-tile tables with one active block per task. Take two tiles with base $(263,263)$ and switches $(-1,2)$ and $(-2,1)$. Choosing only the second improves both losses over choosing only the first. The four-mask bound ties the table at 70 bytes. Three survivors certify 67 bytes, yet search still charges seven admissions. [Other tests](controls.txt) attain both meter bounds, propagate resource stops and confirm abstention on the five-tile reversal.

Across 577 knots the lists cost 29,908 bytes against a 73,834-byte bound and 535,379 table bytes. Actual admissions sum to 31,480 with peak 311. The maximum respective bounds are 4,841,440 and 524,288. Archived comparison screen times sum to 0.063580 and 0.063386 seconds per pass, excluding preparation and the separately priced audits. These are retrospective receipts. For [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) this supports exact ceiling queries from given cells. Raw construction, arbitrary-mask service from the list, process memory and end-to-end savings remain outside this guarantee.

## Reproduce

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/serving-bound
d=artifacts/tc-followup/serving/bound
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/totals.txt"
python3.11 -B "$r/replay.py" | cmp - "$r/replay.txt"
python3.11 -B "$r/controls.py" | cmp - "$r/controls.txt"
~~~

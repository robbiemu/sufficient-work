# Restoring every W4 choice from three low bits and a finite side message

This is a **transfer** format for the [calibration study](../../reports/shared.md). The deployment still uses the original weights and scales once they have been unpacked. A distribution server could send that checkpoint once to an inference worker serving both populations. The residual mask can be sparse when row maxima exceed most entries by a factor of several. The [predeclared check](../../plans/low-bits.md) measures that condition instead of assuming sparsity.

## Base and side rule

For a common signed integer $z\in\{-7,\ldots,7\}$, send $r=z\bmod8$ on three bits. This is a coordinatewise nested uniform grid, with spacings $s$ and $8s$ at the row's positive scale $s$. The provisional representative $z_0$ is $r$ if $r<4$, otherwise $r-8$. It always lies in $[-4,3]$. At nonzero $r$ the other allowed representative is $z_0-8$ for $r<4$ or $z_0+8$ otherwise. At $r=0$ there is no alternative. The indicator $[z\ne z_0]$ is therefore a complete side description. Clipping to $[-7,7]$ happens in the original quantizer, before this split. There is no additional clipping or postselection of a different quantization rule.

Take 16 consecutive entries in a row. Tag the number of exceptions as zero, one, two, or at least three, on two bits. Store the exceptional positions using no bits, the one position, the unsigned rank of the two-bit mask in increasing numeric order, or the full mask respectively. Coordinate zero is least significant. For positions $i<j$ the rank is $\binom j2+i$. Distinct inputs round-trip exactly, including residue four for $-4,+4$.

| Tag | Possible masks before seeing the low bits | Additional bits | Total block bits |
|---|---:|---:|---:|
| 0 | 1 | 0 | 50 |
| 1 | 16 | 4 | 54 |
| 2 | 120 | 7 | 57 |
| 3 | 65,399 | 16 | 66 |

**Matching converse.** With this two-bit tag and a fixed payload length per tag, all four payload widths are individually minimal for decoding every integer word. Fix low bits equal to one on every coordinate. Both 1 and $-7$ give those bits, so every mask in the tag must have a distinct payload. Taking ceilings of logarithms gives exactly the listed lengths. This lower bound charges for exact reconstruction on the full alphabet, even when the receiver has the low bits. Particular low patterns with zeros, known sparsity or a decoder needing only the products can require fewer bits. A different tag scheme or joint coding across blocks also changes the comparison. The table is not a global entropy lower bound.

**Dropping the side channel changes both products.** For example $z=4$ decodes as $-4$ without the side bit. With unit scale and one input of value 1 and another of value 2, squared deviations from the intended products are 64 and 256. This is an ambiguous representative after low-bit transmission. For an error relative to the original floating target one must also include cross terms with the original quantization residual. Counting exceptions alone cannot determine that error.

## The precheck covers every budget at once

Let $m,k$ be the matrix dimensions, with $16\mid k$. Let $c_{ia}$ sum the block bits from the table in row $i$ for candidate recipe $a=0,1$. For any partition $\mathcal G$ of rows into groups sharing a recipe, define
$$
   L=\sum_{G\in\mathcal G}\max_{a\in\{0,1\}}\sum_{i\in G} c_{ia}.
$$
Use a one-byte format field, $2m$ bytes of row scales, and the shorter body, preferring direct W4 at a tie. The **least byte budget accommodating every recipe pattern under this rule** is
$$
                  1+2m+\min\{mk/2,\lceil L/8\rceil\}.
$$
All body fields are concatenated before padding. Maximization separates over the disjoint groups, so the maximizing choices attain $L$. Rounding up and truncating at the direct fallback are nondecreasing operations. This proves necessity as well as sufficiency. A worst-case policy may cost one byte more than unframed direct W4. The side message and fallback flag are included even if the decoder happens to know the calibration method.

With a budget meeting the test, every originally supported deterministic **and** randomized calibration is transferable, with exactly the same reconstructed products. A lower distortion in the new contract would give an original calibration with that distortion by taking the same masks. The old witnesses still attain every certified result, and the infeasibility proofs are unchanged. No new search is required. A smaller budget may still suffice for every *reported* optimum. Taking the maximum actual size over the stored tiled frontier gives such a sufficient check, without claiming it is necessary in the presence of ties. An unknown original row optimum remains unknown.

### A smaller check for these two recipes

In the registered quantizer it suffices to count **just the /8 recipe** for the all-mask upper bound. For each nonzero row the scale for /8 is at most the scale for /7. Positive-scale clipping and nearest-even binary16 rounding preserve this order. Zero rows use one for both. As the positive scale decreases, each fixed entry keeps its sign or quantizes to zero and its integer magnitude is nondecreasing, including at saturation and exact ties. For positive entries an exception starts at 4 and for negative entries at magnitude 5. Thus every /7 exception remains an exception under /8. The lengths $50,54,57,66$ are nondecreasing in the count. Consequently uniform /8 realizes $L$ for **every grouping**. Uniform /7 similarly gives the smallest weight payload. The measured study still charged for constructing both candidates, computing both profiles and checking selected masks.

### A small boundary

In one 16-entry row put $7,3.25,3.25$ and thirteen zeros. The /7 scale is one, giving codes $7,3,3$ and one exception. The /8 scale is $7/8$, giving $7,4,4$ and three exceptions. Before padding these bodies cost 54 and 66 bits. The former uses seven packed bytes and the latter switches to eight direct bytes. With a format byte and one scale the totals are 10 and 11 bytes. Direct unframed storage needs 10. A ten-byte budget therefore admits one mask and excludes the other.

## Work and replay

The [codec](../low_bits.py) stores 65,536 one-byte tags, 65,536 two-byte ranks or masks, and 137 two-byte inverse entries. The table is public and generated in 196,882 array bytes. It is not transmitted per projection. Packing and unpacking each take linear work and the vectorized code allocates temporary arrays linear in the number of weight entries. The wire length excludes these arrays and the target deployment buffer. There is no random-access index in the stream. A direct W4 comparator packs two signed nibbles per byte, with no selector. Both approaches transmit the identical binary16 scales. The two A8 activation streams are unchanged.

Run `python3.11 -B test_low_bits.py` in the parent directory. The [controls](../test_low_bits.py) check the complete mask table, an independent scalar packing rule, both fallbacks and malformed fields against the [transcript](../test_low_bits.txt). The [measurement](../measure_low_bits.py) reconstructs the original candidate codes, checks their recorded hashes and tests the packet on both uniform and both midpoint masks. The [offline verifier](../transfer_report.py) recomputes the charges from the saved row counts. Only the original weight source can independently reproduce the mask counts. The [coarse-shift law](side-index.md) instead optimizes the possible side choices with a worst-state product objective.

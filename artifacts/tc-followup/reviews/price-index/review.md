# Ranking the 15,928-bit packet

The fixed-bank encoder and decoder attain 15,928 bits with polynomial work for ranking and unranking. An oracle reporting infeasibility or one optimal mask with its exact first loss at every rational second-loss ceiling determines both losses of every labelled mask, even under arbitrary tie choices. The lower construction needs one inclusive endpoint at prefix length 511. Its correction fits the available range. This internal Codex review used project base `8e0069e1566e73d77940a5c363b619a09b0ceaa7` and the [pinned inputs](inputs.sha256).

## Addresses and padding

Write $S$ for the cumulative rational mass before a gain vector and $b$ for its mass. Its block contains $\lfloor S+b\rfloor-\lfloor S\rfloor\ge\lfloor b\rfloor$ addresses. The frozen affine bounds enclose the tighter baseline interval at the individual vector. An interval of width $w$ has at most $1+\lfloor w/(256\cdot32^2)\rfloor$ aligned sites in the scaled units. This fits the block, including either endpoint. The continuous rectangle argument gives $b\ge1$ throughout the enclosing cubes. [Upper proof](../price/upper.md) · [Codec](../../codec/codec.py)

At a positive shift, subtracting words that miss the top digit gives the tail count $J=(n-a)^g-(n-a-1)^g$. Summing higher tail counts gives the sum of minima $aJ+(n-a-1)^g$. Within a fixed minimum, inclusion-exclusion removes completions missing either endpoint and treats equal endpoints once. These counts and digit sums give the exact mass of each prefix. For address $j$, an integer prefix mass $M$ begins at or before $j$ exactly when $M\le(j+1)256\cdot32^2-1$. Choosing the last qualifying start passes over prefixes with no completions.

An independent enumeration of 88 two-tile vectors recovered all 838 aligned baselines. Fractional mass carried into the next integer at 19 leaves and the decoder rejected all 25 spare addresses. In a one-tile example with a singleton private alphabet the continuous target ranges from 0 to 16, with decoded products 3 and 0. The four shifts have gain $-9+32s$. At the two interior shifts the baseline residues are 233 and 201, while the squared loss lies between 0 and 169. Every address in those two blocks was rejected. The case where both ranges are singletons also passed. [Check](check.py) · [Output](check.txt)

For task radices $R_1,R_2$ the wire stores one unsigned big-endian integer $aR_2+b$ padded to 1,991 bytes. Addresses zero, $R_2$ and $2^{15927}$ round-tripped, including leading zero bytes and a set top bit. $R_2-1$ and $R_1R_2-1$ reached unused baseline ordinals. The decoder rejected $R_1R_2$, the all-ones string and three incorrect lengths. An aligned address can describe an enclosing tuple without a BF16 preimage. The original replay round-tripped 10,826 toy sites and three full-size source pairs. Its transcript matched byte for byte. [Original checks](../../codec/check.txt)

## Recovering tied prices

The public extrema give minimum first gain above 80,192,465, within-source spread below 1,277,318 and positive second prices. After cancelling shared tiles, a $j$-switch set has one more gain than a $(j-1)$-switch set and at most 37 opposing gains. Its advantage is at least the minimum gain minus 37 spreads, which is positive. Every optimum has the largest affordable count. Infeasibility handles the empty-mask threshold. Each integer threshold lies in $[0,2^{138}-1]$ in units of $2^{-88}$, so 138 binary comparisons and a threshold read suffice per count. Each comparison assumes an exact oracle answer. [Tie proof](../price-challenge/ties.md)

At the least ceiling for count $j$, the selected prices must be the $j$ cheapest. Within the final equal-price group the largest first gains win. Consecutive threshold and first-loss differences therefore give the pairs in price order, then descending first gain. The mask at the end of each run of identical pairs contains every label in that run and all earlier runs. Subtracting the previous run's final mask assigns the labels even when intermediate witnesses are nonnested. The small-oracle replay passed all 4,218 transcripts, including 810 nonnested ones. A separate six-tile oracle recovered the labels at both ends of the 138-bit threshold range. With prices $(3,1,2)$ and first gains $(2,1,1)$, ceiling 3 admits optimal counts one and two. Strict count preference matters.

## Prefix correction and cost

The alternating special-row weights are $129/128$ and $-1$. From an even pair boundary the sum for $2m$ entries is $m/128$ and the sum for $2m+1$ entries is $(m+129)/128$. At lengths 511 and 512 the sums are exactly 3 and 2. The claimed strict bound below 3 fails at 511. The maximum required displacement is $3/16<1/4$. Two 76-tile BF16 sources with opposite displacements retained their complete public A8 banks and their original special-row target in column 15. The archived lower count exceeds $1.013822\cdot2^{15927}$ and the verified radix product is at most $0.957120\cdot2^{15928}$. Together these give the minimum worst-case length for fixed-length or prefix-free packets. This review used the archived lower count for the full construction. [Lower construction](../price/lower.md) · [Lower count](../price-challenge/output.txt)

Let $g$ be the number of listed tiles, $n$ the private alphabet size and $C$ the last shift. Given the public bounds, encoding uses $O(g)$ prefix evaluations and decoding uses $O(\log(1+C)+g\log(1+n))$ with fixed menus and bins. Integer powers through degree $g$ take $O(\log(1+g))$ multiplications by repeated squaring. Intermediate bit lengths are $O(p+g\log(1+n)+\log(1+C)+\log(1+g))$ for $p$ bits of public bound data. Computing the public bounds and the encoder's exact loss tables has a separate cost.

This result gives zero error for the summed squared projection losses with fixed weights, both W4 encodings, two complete public A8 banks of 32 columns, width 896 and 76 tiles of 64 rows. A specified mask costs at most $2g$ additions after decoding. Question C still needs an accounting of total work. The open comparison is setup plus repeated arbitrary-ceiling optimization against full-data calibration when both methods can cache their products. [Calibration criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [Registered objective](../../../tc-overnight/plans/shared.md)

## Reproduction

From the repository root with Python 3.11.15, run the following on one CPU.

```sh
set -eo pipefail
q=artifacts/tc-followup/codec
r=artifacts/tc-followup/reviews/price-index
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(cd artifacts/tc-followup/reviews/price-challenge && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | cmp - "$q/check.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
python3.11 -B -c 'import sys
sys.path.insert(0, "artifacts/tc-followup/reviews/price-challenge")
from ties import small_oracles
small_oracles()'
```

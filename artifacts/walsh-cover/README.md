# The small Walsh examples

[Illustrated guide](../../drafts/walsh-circuit-covers-guide.md) · [Paper](../../drafts/walsh-circuit-covers.pdf) · [Lean proof](../../lean/WalshCover/README.md)

## Keep the dots fixed

On page 2 the dots watch rows 0 and 2 of the first two columns, and rows 1 and 3 of the last two. The original table stays the same. For each input $f$, the change at row $i$ and column $j$ is $(Hf)_i f_j$. We inspect only the eight dotted cells of the changed copy.

| Input | Output | Changes caught |
|---|---|---|
| $(1,1,0,0)$ | $(2,0,2,0)$ | 4 of 4 |
| $(1,-1,0,0)$ | $(0,2,0,2)$ | 0 of 4 |
| $(1,2,0,0)$ | $(3,-1,3,-1)$ | 4 of 8 |

One change is enough to detect a difference. The second input defeats this placement. The paths on page 5 test different placements.

## Try the two paths

Put the columns of the order-four Walsh matrix on the left and the four unit columns on the right. Add the first two Walsh columns to get $(2,0,2,0)$. Hence $L_0+L_1=2R_0+2R_2$. The four labels form a circuit. Cancelling coordinates 1 and 3 forces equal left coefficients, which in turn fix both right coefficients.

| Path in the guide | Consecutive pairs inside these four labels | Circuits covered |
| --- | --- | ---: |
| L0 R1 L1 R3 L2 R0 L3 R2 | None | 19 of 20 |
| L0 R0 L1 R1 L2 R2 L3 R3 | L0 R0 and R0 L1 | 20 of 20 |

Here is a limit of the two-column test. For columns 0, 1, 2, 3 watch rows $\{0\},\{1\},\{0,2\},\{1,2\}$ respectively. These lists pass all four single-column tests and all twelve sums and differences. But input $(1,-1,-1,1)$ gives output $(0,0,0,4)$ and nobody watches row 3. The proof uses the tests only as necessary conditions.

## Build the table before placing any dots

On page 8, start with the two rows $(1,1)$ and $(1,-1)$. Double the table by making four copies and reversing every sign in the bottom right copy. The new leading bits of a row and column are both 1 precisely in this copy. The [replay](check_examples.py) checks all $2{,}048^2$ signs against the binary rule. Keep rows and columns 0 through 1,608. The blue arrows are these shortened columns. The brown arrows are the unit vectors for the retained coordinates.

Page 15 returns to this same cut. A path starting L0 R0 L1 R1 gives one dot in L0 and two in L1. Reading both signs in each watched row gives the list $0$ for L0 and $0,1$ for L1. The replay checks these lists and the signs shown in both figures. The list for L1 already contains both a match and a difference. This checks that pair alone.

## Compare the two cuts of size two

On page 9 use the same labels for rows and columns. Keeping 0 and 3 gives two copies of $(1,1)$, so the determinant is zero. Keeping 0 and 1 gives $(1,1)$ and $(1,-1)$, with determinant $-2$. Two arrows already suffice for a basis in two dimensions.

One reliable way to preserve a basis is to keep the first $k$ labels on both axes. Turning off a bit can only lower a label, so all the labels we need for the inclusion table stay in the list. This works for any $k$ from 1 through the size of the table.

## Why the three-column example still has a path

The third cut on page 9 keeps the first three rows and columns. Its determinant is 4, so the three blue arrows form a basis. The replay checks all 64 subsets of the six arrows and finds nine circuits. The path L0 R0 L1 R1 L2 R2 covers all nine.

The three smallest circuits come from the equations below. In each case the path puts two of the labels next to each other.

| Equation | Neighbors |
|---|---|
| L0 − L1 = 2R1 | L1 R1 |
| L0 − L2 = 2R2 | L2 R2 |
| L1 + L2 = 2R0 | R0 L1 |

Each of the other six circuits has four labels. Group the path into three pairs of consecutive labels. Any four labels include both members of at least one pair.

Keeping the first rows and columns preserves independence at both sizes. The separate counting argument for eleven-bit labels rules out a covering path at 1,609. The smallest counterexample is unknown to us.

## Work backward through the cut

On page 7 we add or subtract two blue columns to see which brown coordinates survive. On page 10 we combine two brown outputs to recover the blue amounts. In the three-column cut, the input $(4,1,2)$ gives $(7,5,3)$. Adding a fourth amount of 3 in the full table gives $(10,2,0,4)$. In this comparison each label stands for its amount.

| Combine outputs | Three arrows | Four arrows |
|---|---|---|
| $(R_0-R_1)/2$ | $L_1=1$ | $L_1+L_3=4$ |
| $(R_0-R_2)/2$ | $L_2=2$ | $L_2+L_3=5$ |
| $(R_1+R_2)/2$ | $L_0=4$ | $L_0-L_3=1$ |

Why does averaging give the same answer as subtracting both half-differences from the total? For any three outputs, $(R_1+R_2)/2=R_0-(R_0-R_1)/2-(R_0-R_2)/2$. At size three, this gives $(5+3)/2=7-1-2=4$. At size four, both calculations give $10-4-5=1$. Each subtotal now includes $L_3$. Once we know all the other individual amounts, subtracting each once from $R_0$ recovers $L_0$ at every size.

To find the overlap, subtract twice each subtotal from 10. This gives $-8$. The fourth output is 4. The gap, $4-(-8)=12$, restores four copies of the amount of $L_3$, which we subtracted twice in each group.

### Read the signs from the label

In the paper’s notation let $L=f$ and $R=Hf$. Identify each label with the positions of its 1s. For any label $k$ in the leading square cut, the calculation on page 12 gives

$$
2^{-|k|}\sum_{y\subseteq k}(-1)^{|y|} R_y
=\sum_{x\supseteq k}L_x=(Z^{\mathsf{T}}L)_k.
$$

All the row labels on the left are present because clearing bits can only decrease a label. For a column $x$ containing $k$, the sign $(-1)^{|y|}$ matches the entry in that column for every chosen row $y$. Each product is $+1$. If $x$ lacks a bit of $k$, pair rows by switching that bit. Their entries in column $x$ agree and their weights are opposite. The column cancels.

For $k=3$ the left side is $(R_0-R_1-R_2+R_3)/4$. It returns $L_3$ at size four and $L_3+L_7$ at size eight. For $k=1608=1024+512+64+8$, the four bits specify 16 rows. The only surviving column at size 1,609 is 1,608. In descending order, subtract the amounts for the strict supersets of each label. All have larger labels, so we already know them.

The [replay](check_examples.py) checks the coefficient of each column in these three examples. It then applies the 1,609-row cut directly to a signed integer input and recovers every input amount by the rule above.

### Record the groups in Z

The labels fix the membership table $Z$. Read down each column to see which amounts to add. Group 00 includes everyone, 01 includes $L_1,L_3$, 10 includes $L_2,L_3$ and 11 includes just $L_3$. To recover the inputs, begin at the bottom of the following table and work up.

| Operation | Result | How to undo it |
|---|---|---|
| Start | $(4,1,2,3)$ | |
| Read $Z$ by columns | $(10,4,5,3)$ | Start with 3. Subtract it from 4 and 5. The total leaves 4. |
| Multiply by $1,-2,-2,4$ respectively | $(10,-8,-10,12)$ | Divide each entry by its multiplier. |
| Read $Z$ by rows | $(10,2,0,4)$ | Keep 10. Subtract 10 from 2 and 0. The last missing term is $4-(10-8-10)=12$. |

The [replay](check_examples.py) checks the examples against direct Walsh multiplication and recovers the inputs. It also recovers $(8,-1,-2)$ from $(5,7,9)$ and tests all 320 inputs of length three or four with entries from $\{-1,0,1/2,2\}$.

For one step along $L_7$, the group contributions to $R_7$ are $1,-2,-2,4,-2,4,4,-8$. The first one, two, four and eight terms give the contributions to $R_0,R_1,R_3,R_7$ respectively. The replay checks each sum and the recovery of the original step.

To see why the two ways agree, take one row label and one column label. Each position where both have a 1 contributes a factor of $1-2=-1$ to the Walsh sign. Expand the product by choosing 1 or $-2$ at each of those positions. The positions where we chose $-2$ form a label we can reach from both starting labels. Every such label is present because we kept the first labels in order. The two copies of $Z$ select these labels and the middle step supplies their factors. The replay checks all 1,609 possible patterns of shared bits. The [paper](../../drafts/walsh-circuit-covers.pdf) proves the identity at every size.

## Why eleven bits come first

Page 19 compares a full Walsh table of $2^b$ columns with the bound from the two products. At $b$ bits, E uses at most $1+b$ building blocks. B and C can also use the $b(b-1)/2$ pairs of bits. The [replay](check_examples.py) checks the values of

$$
2(1+b)\left(1+b+\frac{b(b-1)}2\right)
$$

for $b=1$ through $12$. The table doubles with each bit while this bound grows cubically. At ten bits, $1024<1232$. At eleven, $2048>1608$ for the first time. The first 1,609 columns already exceed the bound, as do the first 1,610. Both leading square cuts preserve the two bases. The count alone leaves open whether a smaller counterexample exists.

## Repeat the finite checks

From the repository root run `python3 -B artifacts/walsh-cover/check_examples.py`. The [script](check_examples.py) needs Python 3.12 or later and no third-party packages. It enumerates all 256 subsets of eight columns. Integer determinants test independence, and single deletions test minimality. No rank estimate from the paper is assumed.

- There are 12 circuits of size four and 8 of size five. Of the 576 spanning alternating orders starting on the left, 384 cover them all.
- Each of four left vertices has ten choices of one or two neighbors. Of the 10,000 resulting graphs, 3,172 pass the 16 tests and 2,716 cover every circuit. The binary identities are checked on all 3,172.
- The leading blocks of sizes 2, 3 and 4 have determinants $-2,4,16$. Keeping just labels 0 and 3 instead gives two identical columns.
- On columns 0 through 1,608, rows 0 and 2,048 agree. They remain distinct possible neighbors. The bound $2\cdot12\cdot67=1608$ allows equality at 1,608. It supplies no converse.

## Rebuild the pages

The [TeX](../../drafts/walsh-circuit-covers.tex) stands alone. The [guide renderer](render_guide.py) reads the Markdown and draws vector figures in the PDF. It exports those same figures for the Markdown guide. Run these commands from the repository root with Tectonic, Python with ReportLab, Poppler’s `pdftoppm` and the Liberation Serif Bold TrueType font available. Set `LIBERATION_SERIF` to the font file if it is outside the font search path.

```sh
export SOURCE_DATE_EPOCH=1798807545
tectonic -X compile drafts/walsh-circuit-covers.tex
python3 -B artifacts/walsh-cover/render_guide.py
```

The epoch is the timestamp of the [source commit](https://github.com/robbiemu/sufficient-work/commit/985a3f6e10c536024d4550189197dc79f29ee925). This edition used Tectonic 0.17.0 with cached packages, Python 3.12.16, ReportLab 4.4.10, Poppler 26.11.0 and `LiberationSerif-Bold.ttf` (SHA-256 `d754ba427cfe0bca54ae052384baa8f842da5bd6550ad4da024ac441e7a7d5ce`). A separate render with those inputs reproduced both PDFs and all twelve figures of the original edition byte for byte. The current guide has twenty figures. Font and renderer versions can affect those bytes.

The [manifest](../../lean/WALSH-COVER-SHA256SUMS) pins the manuscript, illustrated guide, examples, proof sources, check files and configuration. The general theorem is checked in Lean. These small examples explain why it works.

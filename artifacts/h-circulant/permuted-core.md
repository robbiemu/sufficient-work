# A hidden permutation on one side

The [noisy cyclic difference method](recover.md) knows the order on both axes and tolerates arbitrary row and column signs. Here the column order is completely hidden. The hypothesis about signs is different. A marked row and column allow dephasing. The main tool is a **single degree-two block query** from the [third draft](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) for each row we choose. It computes an optimal next split of the columns without expanding the table.

## The promise

Let $A$ be the supplied raw sign Hadamard of order $d$. Suppose, after cheap sign normalization if necessary, we have a sign template $T$ in the given row order. It has a supplied or constructible $\widetilde O(d)$ linear circuit. For some unknown column permutation, the permuted $T$ differs from $A$ at at most $t$ positions **in each row**, where a given upper bound $t$ is polylogarithmic in $2d$. The template need not be orthogonal. Neither the permutation nor the discrepancies need be supplied.

Then [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) holds under this promise for all real banks, including setup and probes. No separate random access to template entries is needed.

For example, read a marked row and column of the actual table. Multiply each entry by its row's marked-column sign, its column's marked-row sign and the corner sign. This makes that row and column all positive. Each query to the normalized table costs one further probe and constant work. Any mask found for this table converts back by absorbing the column multipliers into the mask. The row multipliers preserve peaks.

Suppose the remaining core in this normalization has the form $f(\pi(j)-p)$, in known row order and completely unknown column order, apart from at most $u$ differences per row. Suppose one specified core column has at most $v$ differences down the column. Read it. Its reversal gives the word up to translation and $v$ changes. Form the template by cyclic shifts of this estimate and the all-positive border. The shift is absorbed into the hidden permutation. Each row has at most $t=u+v$ errors because every changed word position occurs once in that row. Thus polylogarithmic $u,v$ suffice. In particular an **exact** bordered circulant in dephased coordinates requires no generator or column labels at all.

At each dyadic order the [finite-field example](recover.md#promise-and-result) furnishes such a dephased core. The column permutation can now be arbitrary. In the exact case, swapping the roles of rows and columns also permits one unknown row order by applying the recovery to the transpose, then transposing the recovered circuit. With errors this transposition argument alone would give a bound on errors per column instead of per row.

## Halving collisions without knowing the correspondence

Maintain a partition of the template columns by their signatures on the rows selected so far. Initially it has one part. Write $P=\sum_B\binom{|B|}{2}$ for the number of unresolved pairs. For each possible row $p$, the number remaining after splitting by that row is
$$
 P_p=\frac14\sum_B\left(|B|^2-2|B|+
             \left(\sum_{j\in B}T_{pj}\right)^2\right).
$$
One block query with all positive signs and degree two returns the sums of squares for **all** $p$ in $\widetilde O(d)$ exact-real work. Pack one residue per row via a transposed template application, sum the codes within each part, square, sum over parts and decode. The decoded values are in $[0,d^2]$, so use the [product-tree bounds](balance.md#the-direction-operation) with denominator one. Reading a chosen template row is one transposed application to a basis vector.

In the unknown true column order, use the same partition on the corresponding columns of $A$. Each pair agrees on exactly half the rows by orthogonality, so the mean true survivor count is $P/2$. Even for an adversarial row, changing $t$ entries changes the count by at most $t(\max_B |B|-1)\le t\sqrt{2P}$. Thus the row minimizing the **template** count leaves at most
$$
 P/2+t\sqrt{2P} \le 3P/4\qquad(P>32t^2).
$$
Choose the first minimizer, refine the partition and continue until $P\le32t^2$. The number $k$ of chosen rows is $O(\log(2d))$, including the case $t=0$ when the process reaches singletons. All these rows can be chosen before probing their actual counterparts.

## Match the signatures

Read the $k$ rows of $A$. At most $kt$ physical columns have a signature differing from that of their true template partner. At most $2P$ template columns lie in nonsingleton classes. Match each singleton template signature with a physical column of that signature, if any, using the least index. Complete unmatched positions in order. A wrong physical signature can steal at most one singleton. Hence at most $2kt+2P$ columns are misplaced. Sorting and matching take $\widetilde O(d)$.

This gives a sign circuit with at most $R=t+2kt+2P$ errors in each row. Apply [the heavy-column argument](recover.md#use-the-actual-heavy-columns) with this $R$. For a patched column obtain all template entries by one circuit application to a unit vector. Even doing this separately for every heavy coordinate of every input takes $\widetilde O(md)$ because $R$ is polylogarithmic. Recovering a certificate of the promise from arbitrary tables is outside the claim.

For a small example take the order-eight Walsh table, whose columns have three-bit labels. With the standard row order, choose rows 1, 2 and 4. The number of colliding pairs drops from 28 to 12, then four, then zero. Any permutation is decoded from those three rows. If the rows themselves are permuted without a corresponding template, one can no longer use the computed row numbers. The unknown ordering on **both** axes remains the main limitation here.

## A failure with both orders hidden

The template circuit above must be available with all preparation and wire incidences charged in $\widetilde O(d)$. When both orders are hidden, knowing the word alone does not locate the chosen rows. Here is a failure of using triple pattern counts to infer their relative labels even up to symmetry of the core.

Take the 15 nonzero squares $D$ modulo 31. Row $r$ has plus signs on $D+r$ and minus elsewhere. Distinct rows have seven common plus positions and sum to $-1$ each, so adding a positive border gives an order-32 Hadamard. For an ordered row triple, encode the plus indicators of each core column as bits with the first bit least significant. The triples $(0,1,3)$ and $(0,1,4)$ give the same histogram in codes zero through seven,
$$
 (3,5,5,3,5,3,3,4).
$$
Thus a permutation can identify the three observed rows exactly. But row 5 extends the first triple with plus counts $(2,2,2,2,3,1,1,2)$ in those eight classes. No unused row extends the second that way. Any full relabeling between these ordered triples would preserve these counts. There are 22 distinct extension types for the first and 19 for the second. [The exact replay](panels.py) checks the counts and the order-eight survivor formula. This rules out inferring the labels from those three rows alone. It does not rule out additional adaptive probes.

There is a sharper finite distinction for these two candidate triples with an adversarial ordering of the remaining rows. Their multisets of fourth-row histograms overlap on 14 types with total common multiplicity 16. A procedure retaining only those individual histograms can remain ambiguous for 16 further distinct rows. The 17th must distinguish the candidates.

Keeping the **full joint histogram** of every row seen so far reduces this worst case to four ambiguous extra rows. One equal-histogram pair is $(0,1,3,6,16,19,23)$ and $(0,1,4,6,21,13,23)$. To exhaust the possibilities, add unused rows in increasing order on the left and try every unused partner on the right with the same fourth-row counts. Prune at unequal joint histograms. Every extension has to satisfy these necessary conditions. Equal histograms suffice for a common column bijection on the rows read so far, and ordering the left indices loses nothing since one may reorder the corresponding pairs together. The numbers of compatible matchings at depths zero through four are $1,30,23,5,1$, with none at depth five. Thus five further distinct whole rows suffice against **this pair** when retaining full information. This does not give an efficient algorithm for distinguishing all possible templates.

## Eight rows determine the observed labels at order 32

For this same 31-by-31 core **any eight distinct observed rows determine their ordered row labels up to a common affine map with nonzero square multiplier**, even under a completely unknown column permutation. Seven need not. This is a finite identifiability statement. It concerns the labels of those rows only, with the core known and dephased.

Simultaneous maps $x\mapsto ax+b$ of the two axes preserve the table for any nonzero square $a$. Every ordered triple of distinct row labels has a unique representative under these maps with first entry zero and second entry $1$ or $-1$. Indeed the squares and their negatives partition the nonzero residues. This gives $2\cdot29=58$ representatives. For each unordered pair with equal initial histograms the last check in [panels.py](panels.py) finds the maximum number of further matched rows by exhaustive refinement.

| Maximum additional matches | Number of pairs |
| ---: | ---: |
| 2 | 357 |
| 3 | 138 |
| 4 | 86 |

For this check each current pattern class is stored as a bit set. A new pair of row labels is allowed exactly when it splits **every** corresponding class into equal counts on the two sides. Equal child sizes are preserved on recursion. The left labels are tried in increasing order and every unused right partner with compatible counts is considered. The calculation is entirely integral.

Now take two labelings of the same eight observed rows. Fix the first two positions. If any third position gives distinct standardized triples, they have five further matched rows, impossible by the table. Hence standardizing the first two labels on each side also identifies all the others. The displayed seven-row example has distinct standardized triples and equal full histograms, proving sharpness. This calculation supplies no near-linear method to recover both orders at unbounded widths.

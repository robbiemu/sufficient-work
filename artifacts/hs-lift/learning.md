# Which entry does a signing policy read next?

We trained two small policies on the **same hidden tables**. One imitates optimal identification decisions. The other imitates optimal [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) decisions for a given bank. When both use the same exact signing stop, changing the policy reduces the sum of worst-case depths from **362 to 302** on 96 test games. The exact optimum sums to 255.

Two cases clarify the difference.

* On [paired Walsh columns](#transfer-to-paired-columns) the learned signing order completes affine flats. At width 32 with one active member per pair, it attains the optimum eight reads for every labeling. A switched template breaks optimality.
* On [128 tables](#the-only-optimal-read-has-zero-input-weight) the only optimal signing read has **zero input weight** and is strictly suboptimal for identification. Both learners miss it. A short calculation with cosets explains which read works.

These are deterministic probe games with public promises. All hidden-table access consists of the counted scalar reads. We give the policies the template, the possible sign words and the bank for free. Training, feature extraction and exhaustive mask certification use unrestricted computation. The $2^{16}$-bit mask sets alone illustrate why these probe counts give no near-linear time algorithm for unrestricted HS.

## Evaluation

Run in the checkout root with standard-library Python (tested on 3.15.2, one process, about 25 seconds).

~~~sh
python3 -B artifacts/hs-lift/learn.py
~~~

Each entry sums the **maximum over all answer paths** separately for 24 games. ID and HS denote the two learned probe orders. The first three numeric columns use identification stopping. All remaining columns use the same sharp signing stop. The replay also prints the separate bank rows.

| Template and code | ID optimum | ID | HS | HS optimum | ID | HS | HS retrained without fourth | Balance | Own mass | Fourth alone |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Walsh, random | 256 | 256 | 256 | 64 | 98 | 76 | 80 | 95 | 118 | 111 |
| Switched, random | 256 | 256 | 256 | 60 | 91 | 70 | 73 | 88 | 110 | 106 |
| Switched, complements | 264 | 267 | 266 | 71 | 99 | 82 | 84 | 98 | 111 | 116 |
| Switched, star | 384 | 384 | 384 | 60 | 74 | 74 | 74 | 87 | 153 | 133 |
| **Total** | **1160** | **1163** | **1162** | **255** | **362** | **302** | **311** | **368** | **492** | **466** |

The largest saving comes from changing the stop. With signing stopping fixed, the learned orders differ on the first read in 64 games. HS beats ID in 43 games, ties in 50 and loses in three. The counts for ID versus HS with this same stop are 107 versus 99 on flat banks, 76 versus 69 on weighted inputs, 109 versus 80 on sparse inputs and 70 versus 54 on two-row banks. Fourth-order information helps the aggregate slightly after retraining. Used alone it trails even the simple balance baseline. Both trained orders come close to exact identification. The test set reuses tables across banks and is exploratory. No population accuracy or learned optimality claim follows.

### Promises and exact labels

Write $A$ for a public raw sign Hadamard of order 16 and encode $-1$ by a set bit, least significant bit first. The hidden table is $A\operatorname{diag}((-1)^h)$. Any entry in column $j$ reveals exactly $h_j$. We train on column-permuted Walsh templates. The switched test template negates entries in Walsh rows $0,1,2,3$ and columns $0,4,8,12$ before the permutation. The replay verifies row orthogonality.

The first seven low bits of $h$ vary independently. The remaining nine form one word from a public code. For random codes, sample 8, 10 or 12 distinct words according to the seed modulo three. The complement code has six words sampled from $0,\ldots,255$ and their nine-bit complements. The star contains zero and the nine unit words. Each game includes every permitted table. A bank is one all-ones vector, one vector of independent uniform integers in $1,2,3$, one vector of twelve ones and four zeros shuffled uniformly, or the flat vector together with a random sign vector.

[The replay](learn.py) uses `Random(seed)` for the column permutation, code and bank. Train on seeds 0 through 23 with random codes and the four bank types cycled in the order above. Test each combination in the table on seeds 100 through 105 with all four banks. Break score ties by the same shuffled column order for every policy, seeded by $9000+\mathrm{seed}$.

A state $(F,S)$ records unresolved free bits and surviving code indices. The observed free bits can be absorbed by XOR into the output mask. Thus the two branches of a free probe have equivalent residual problems. A code probe partitions $S$. Skip constant columns. Stop identification exactly at $F=\varnothing,\ |S|=1$.

For signing, first compute the bitset $G$ of masks passing on $A$. For each input $x$, the raw integer test is
$$
 |A_r(x\odot s)|\le\left\lfloor\sqrt{2\ln(4md)\sum_j x_j^2}\right\rfloor
$$
on every row $r$. The code encloses $\ln 2$ by the first twelve terms of $2\operatorname{atanh}(1/3)$ and a geometric tail, checking that both endpoints yield the same floor. A signed subset-sum recursion builds the violating bitset for one row and XOR translations give the other rows. Let $T_v$ translate mask indices by XOR with $v$. Starting from $T_cG$ for each codeword $c$ in physical positions, intersect successively with the current set translated by each unit bit in $F$. This enforces every choice on those bits. Intersect the results over $S$. A nonempty result is exactly the [common-mask criterion](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md). Any set bit, XORed with the observed free signs, gives an output.

For either stop the exact label of a possible read is one plus the larger child optimum. The state optimum is zero at a stop and otherwise the minimum label. The learners see these labels only in training. At test time their scores choose the probe and the replay follows **both** children to the relevant exact stop.

### What was learned

Use the following features for both tasks. The first measures branch balance by twice the smaller fraction. The second indicates a free bit. The third is the probed column's mass $w_j=\sum_i|x_{ij}|$. On each answer total the mass of all previously variable columns made constant. Take the minimum and sum of those two totals as features four and five.

The last feature asks which **four-column products become predictable**. In $\sum_{r,i}(A_r(x_i\odot s\odot(-1)^h))^4$, the degree-two terms in $s$ vanish by orthogonality. Up to a common factor of 24, the remaining nonconstant coefficients are
$$
 C_Q\chi_Q(h),\qquad C_Q=
 \left(\sum_r\prod_{j\in Q} A_{rj}\right)
 \left(\sum_i\prod_{j\in Q}x_{ij}\right),\quad
 \chi_Q(h)=(-1)^{\sum_{j\in Q}h_j},\quad |Q|=4.
$$
Use a uniform prior on the current survivors solely to score a read $b$. The score is
$$
 \sum_Q C_Q^2\,\operatorname{Var}\big(\mathbb E[\chi_Q(h)\mid h_b]\big).
$$
For a free read only $Q\cap F=\{b\}$ contributes. For a code read only $Q\cap F=\varnothing$ contributes. The replay floors the score after scaling by $1024|S|^2$, and expresses balance in integer percent. Each of the six features is then divided by its maximum among available actions and floored to percent, keeping a zero column zero.

For each goal sample up to 400 distinct nonterminal states per training game (one random stream seeded 111). Where labels differ, draw one optimal and one suboptimal action uniformly within each class. This gives 2,389 ID and 7,188 HS comparisons. Fit a sum of decision stumps to score the optimal action eight points above its alternative. Take at most 32 unit steps, each giving the greatest positive decrease in squared error. The table gives the learned weights added when a feature reaches each threshold. A dash denotes all zeros.

| Feature | ID at 25, 50, 75, 100 | HS at 25, 50, 75, 100 |
|---|---|---|
| Balance | 0, 3, 4, 3 | 0, 2, 2, 3 |
| Free | — | 2, 0, 0, 0 |
| Own mass | — | 2, 0, 0, 0 |
| Minimum fixed mass | 0, 0, 0, 1 | 3, 0, 0, 0 |
| Sum of fixed masses | 0, 0, −1, 0 | 0, 0, −1, 0 |
| Fourth | — | 2, 1, 0, 0 |

The geometric feature was designed by hand. The fitted signing policy learned to use it alongside balance and mass. Certification is separate and never learned.

## Transfer to paired columns

Use the [paired-column game](../hs-transcripts/pairs.md) at width 32. There are 16 independent swaps of pairs of columns in
$$
 \begin{pmatrix} W&W\\ A&-A\end{pmatrix},
$$
where $W$ is Walsh and $A$ is either Walsh or switched as above. The public labeling permutes both sets of columns together. Orthogonality follows within each half of the rows and by cancellation between halves. A lower-half read learns one orientation. Identification needs all 16.

For a constant input, repeat the signs $(-1)^{j_0j_1+j_2j_3}$ in each pair, indexing by Walsh label. Each two-bit factor has Walsh peak two, giving peak eight after doubling. The lower half vanishes. The exact signing stop takes zero reads, regardless of policy.

For one active unit per pair the raw budget is between 12 and 13. Write $R$ for the $k$ known pairs. After absorbing the observed orientations into their active signs $z$, the worst lower-half peak is exactly
$$
 16-k+\|A_R z\|_\infty.
$$
The unknown orientations can all reinforce a maximizing row. Thus the lower test requires $\|A_R z\|_\infty\le k-4$. No $k\le6$ works since the peak is at least $\sqrt{k}$ by orthogonality.

For $7\le k\le 10$ any such partial signing extends to pass the upper half for **every** observed orientation assignment. Undo the known orientations on $R$. In the upper half a failure requires distance at most one from a signed Walsh row. Of the 32 signed rows at most two agree exactly on $R$, since $k\ge7$ forces affine dimension at least three. Each signed row excludes at most one extension plus $16-k$ extras for an exact match. Thus at most $32+2(16-k)<2^{16-k}$ extensions fail.

### Exact Walsh optimum and trajectory

Seven positions never suffice for $A=W$. Otherwise the Walsh transform of a ternary word of weight seven would have all magnitudes one or three. Its residues modulo four are a constant plus twice a binary linear form, by expanding each character modulo four. Negating and translating the word makes every coefficient $-1\bmod 4$. Now the only values are $-1,3$. Parseval requires mean square seven, hence three quarters of the values are three. Their mean two contradicts Walsh inversion at zero.

With eight reads, a precise failure condition is **seven labels in one affine hyperplane and the eighth outside**. Indeed a pass requires the signs on $R$ to have distance at least two from the code of restricted affine functions (signed Walsh rows). The code dimension is four or five. In dimension four the radius-one balls cover at most $16\cdot9<256$ words. In dimension five the quotient has eight elements. Covering requires the images of the eight unit words to include all seven nonzero elements. Since their sum is zero (the all-ones word is affine) and the seven nonzero elements also sum to zero, the last image must vanish. Thus a unit word is affine on $R$, precisely the seven-plus-one case. Conversely such a unit word lets the code match the eighth bit at will. Covering on the other seven follows from the seven-position impossibility.

Apply the trained rankers to the independent lower-half signs using the active bank and the public template $A$. All features tie except the fourth. For Walsh it counts newly completed zero-XOR quartets up to scaling. When any completion exists, the learned HS weights strictly prefer some positive count to zero. The first three reads therefore force the fourth to complete their affine plane $P$. The next point $v$ is arbitrary outside $P$. Every remaining point of the three-dimensional affine span of $P$ and $v$ is $v+p+p'$ for distinct $p,p'\in P$. No point outside the span can complete a quartet. Thus the policy fills this eight-point flat, attaining the optimum **for every labeling**. This argument uses the actual fitted weights.

### Changing the odd template

For switched $A$, the partial word with value $-1$ at label zero, $+1$ at $1,2,3,4,8,12$ and zero elsewhere has peak three by direct summation. Hence seven reads are optimal. The replay checks all possible observed orientations by intersecting the upper and translated lower mask bitsets at each policy's first feasible lower prefix. All earlier lower tests are empty independently of the answers. The test uses 64 permutations from seeds 300 through 363 and physical column order for ties.

| One active per pair | Optimum | ID order with HS stop, min / sum / max | HS order, min / sum / max | Fourth alone, min / sum / max |
|---|---:|---:|---:|---:|
| Walsh | 8 | 8 / 522 / 9 | 8 / 512 / 8 | 8 / 512 / 8 |
| Switched | 7 | 7 / 510 / 9 | 8 / 512 / 8 | 8 / 512 / 8 |

The switched case shows a cost to completing quartets. The zero-read constant case tests the certificate only. Neither result shows learned stopping or scaling to width 1,024.

## The only optimal read has zero input weight

Here is a searched counterexample, outside the 96 games. Map the physical columns in order to Walsh labels

~~~text
11 2 7 10 0 4 15 14 6 5 13 8 12 3 1 9
~~~

Take $h=16c+t$, with $0\le t<16$ and
$c\in\{1698,1444,3575,3253,3670,3041,3815,4093\}$. Put $x_j=1$ except at indices $0,5,10,13$ where it is zero. A read of the hidden bit at index **10** splits the eight codewords three to five. On answer zero return the mask encoded by 16. On answer one return 80. The two children have 16,384 and 4,096 common masks respectively. Every other first read has a child with none.

The ID optimum is seven by the exact recurrence and the 128-leaf lower bound. Starting at index 10 leaves an 80-table child so costs at least eight, attained by the recurrence. The ID learner chooses index 8 and the HS learner chooses 2 (physical order for ties). Both moves cost two signing probes even under optimal continuation. The strongest fourth score selects 12, also a failure. The replay prints both child counts and both exact costs for each first move.

**Coset check.** The raw threshold rounds down to nine on twelve active signs. Failure means distance at most one from a signed row. Forget the still-free active positions since they can always be aligned by a completion. On the remaining active positions $R$ let $C$ be the code of affine evaluations. For every surviving codeword in physical positions, mark its restriction modulo $C$ and its translates by each unit vector modulo $C$. The unmarked cosets are exactly the common choices up to affine symmetry. Each gives $|C|2^{16-|R|}$ full masks, with observed free signs absorbed as before. The replay checks this independent count against the bitsets on every state of the example.

For the index-10 split there are nine remaining positions and 16 cosets. The two branches leave four and one unmarked. At the root they leave no common coset. Here the useful information is **which forbidden sets overlap**, even though the measured coordinate itself contributes zero to the peak. Can one estimate this overlap cheaply for nonuniform banks and templates without an affine group?

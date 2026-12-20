# Half-table deterministic reconstruction with all arithmetic charged

This step concerns actual raw signs. There is no structural promise beyond $AA^T=dI$ for a sign matrix $A$. A deterministic algorithm reconstructs the exact table from at most $d(d+1)/2$ signs using $O(d^2\operatorname{polylog}(2d))$ arithmetic operations under the exact-real convention of the H1 scan. Then run that scan in memory to select the mask in $\widetilde O(d^2+md)$ total time. This saves a constant in raw entry access over a complete scan. It gives no improvement in the time exponent. With uncharged computation the catalogue argument can give much lower access bounds.

Choose the first prime $p$ strictly above $\max(2,d)$ by trial division. Bertrand's bound suffices, and trial division is within budget. Work modulo $p$. Both $A$ and $AA^T$ are invertible over this field. Throughout, distinguish row indices from their pivot column indices.

After the first $r$ rows are reconstructed maintain a basis $B$ of their row span and distinct pivot columns $J=(j_1,\ldots,j_r)$ such that the square $T=B_{:,J}$ is upper triangular with unit diagonal. Also maintain $T^{-1}$. At the next physical row read its $d-r$ entries $y$ on the complement $C$ of $J$. By orthogonality its pivot entries $x$ solve
$$
 x=-T^{-1}B_{:,C}y .
$$
This is the true $x$ modulo $p$, so every sign is recovered exactly since $1\ne-1$ in the field. Write $a$ for the reconstructed row as a column vector. Form
$$
 z^T=a^T-x^T T^{-1} B .
$$
This row vanishes on $J$ and is nonzero by independence. Choose any nonzero coordinate $j$ as next pivot, normalize $z^T$ by its value there, and append this row to $B$. With $u=B_{:,j}$ taken before the append, the new pivot matrix and inverse are
$$
 \begin{pmatrix}T&u\\0&1\end{pmatrix},\qquad
 \begin{pmatrix}T^{-1}&-T^{-1}u\\0&1\end{pmatrix}.
$$
This proves the induction including the empty initial basis. The read count is $d+(d-1)+\cdots+1$.

All products with previously maintained matrices cost $O(d\operatorname{polylog}(2d))$ exact-real operations per row including decoding. Store ordinary entries and, for each matrix and its transpose, the integer code of each column $b$ given by $\sum_{k=1}^d b_k Z^{k-1}$, padding by zeros, using field representatives in $[0,p)$ and $Z=2dp^2+1$. Only appends occur, so each new entry is inserted in both orientations by one weighted addition, precomputing powers once. A matrix-vector product is a weighted sum of codes, with every coefficient below $dp^2$. Decode from highest position down by comparisons to integer multiples of the corresponding power and subtract the decoded term. Each binary search and reduction modulo $p$ costs $O(\log(2d))$ operations by doubling and subtraction. To use $B_{:,C}$ just put zeroes on pivot entries in the input. Field inverses use the extended Euclidean algorithm or exponentiation by $p-2$. The register bit bound for this reconstruction is $O(d\log(2d))$ per code, with no unit-cost floor, digit extraction, or advice. An ordinary word-RAM bit-cost bound is not asserted.

At order four, read the first Walsh row entirely and take pivot zero. On the next row read $(-1,1,-1)$, obtaining the missing sign as $-(-1+1-1)=1$. At $p=5$ subtracting the first row gives $(0,3,0,3)$, normalized to $(0,1,0,1)$. Thus on the third physical row, reading the last two signs $(-1,-1)$ fixes the sign at column one to $1$ and at column zero to $1$. The final row needs one sign. Arbitrarily skipping a prescribed diagonal without the pivot condition could fail if a leading minor vanishes. Orthogonality is needed for the equation recovering $x$.

A fixed-position selector need not identify the table. The argument only applies linear reconstruction followed by sign selection and leaves the unrestricted small-bank near-linear question open.

Run `python3 -B half_check.py` here. On 28 recursive signed Hadamards through order 64 with seed 9083 and prime 131, it checks triangular recovery, decoding and probe counts. The script constructs the packed columns from scratch and checks each row against the full fixture. Those validation reads and repeated encodings are outside the access simulation. The append argument above is needed for the time bound. The [selection proof](scan.md) uses a separate packing step to process a whole bank after recovery.

# An all-loss packet for every source with the same public banks

For the weights, banks, envelope and $g=76$ of the [priced construction](lower.md), 15,928 fixed-length bits suffice to recover both exact losses of every mask. This includes every admissible BF16 source consistent with the public scales and codes. We give the encoder and decoder after the count. The public arithmetic in this proof uses units $2^{-22}$ for inputs and weight scales, $2^{-44}$ for products and $2^{-88}$ for losses. A variable gain tick is 32 loss units, and a baseline tick at fixed gain is 256 loss units.

## Conditioning on the tile gains

Consider one task. Let $E_7$ be the total all-/7 loss and $G_i$ the change from /7 to /8 on tile $i$. Then $E_7+\sum_{i\in S}G_i$ is the exact loss for the mask that uses /8 on $S$. Write $G=\sum_i G_i$. On the present envelope, $Y$ is a multiple of $2^{-40}$ and $Q_8$ a multiple of $2^{-41}$ in physical units. Hence $E_7\equiv\sum Q_8^2-G\bmod 256$ in integer loss units. Each vector of tile gains therefore determines the residue of the remaining baseline.

For each encoded activation level enumerate every BF16 value in the envelope that rounds to that level at its public scale. The normal A8 scale uniquely identifies the BF16 column maximum, since two distinct positive normal BF16 values have ratio at least $256/255$ and relative binary16 scale error is at most $2^{-11}$. Enforce the revealed maximum in the enumeration. The activation anchor has zero weight and can attain the required maximum.

The exact product on each row and column has a common part $c$ from addresses below 584 and a private part $p$ from the four addresses of its tile. Obtain $c\in[c_a,c_b]$ and $p\in[p_a,p_b]$ from signed sums of the independent cell extrema. The special row of tile zero has both decoded products zero. Its contribution to the baseline is included once. The 63 regular rows repeat on each tile up to translation of private addresses. All private codes are zero. With $D=Q_7-Q_8$ and $\kappa=Q_8^2-Q_7^2$, each tile gain can be written

$$
G_i=K+z+h_i,\qquad
K=\sum_{\rm tile}\kappa,\quad z=\sum_{\rm tile}2Dc,\quad
h_i=\sum_{\rm tile}2Dp .
$$

Combine the signed coefficients on each input coordinate before using its cell endpoints to bound $z$ and $h_i$. The same common value $z$ occurs in every tile. Write their public ranges as $[z_0,z_0+32C]$ and $[h_0,h_0+32(n-1)]$. In both tasks

$$
C=95{,}457{,}234{,}448{,}929{,}085{,}294{,}630{,}646{,}160{,}896,\qquad
n-1=12{,}353{,}460{,}929{,}649{,}064{,}460{,}021{,}830{,}041{,}020.
$$

The normalized gain vector $v_i=(G_i-K-z_0-h_0)/32$ lies in the union of integer cubes $[s,s+n-1]^g$ for $s=0,\ldots,C$. Assign it to its first containing cube, with $s=\max(0,\max_i v_i-n+1)$, and put $r_i=v_i-s$. The first cube has $n^g$ vectors. Each later cube has $J=n^g-(n-1)^g$ new vectors, corresponding to words $r$ that contain at least one $n-1$. The actual normalized common shift lies in $[s,s+\min_i r_i]$. Thus for $H=\sum_i h_i$ one may use the public interval

$$
H_+=gh_0+32\sum_i r_i,\qquad H_-=H_+-32g\min_i r_i .
$$

In the first cube we use the wider unconditional private range $[gh_0,g(h_0+32(n-1))]$. The [geometry replay](packet.py) independently obtains the public capacities from the actual weighted coordinates and cell endpoints.

## Bounds on one public rectangle

Let $d=32$. Use coefficients $i/d,j/d$ with integer $i,j$. A row's contribution to $d^2[E_7+(i/d)G+((j-i)/d)H]$ equals

$$
[d(c+p-Q_7)+iD]^2+i(d-i)D^2+2(j-i)dDp .
$$

This is convex in $(c,p)$. Its maximum on the public rectangle is at a corner. On the two constant-$p$ edges the minimum is the squared distance of zero to the interval of $d(c+p-Q_7)+iD$, plus the last two terms. On the two constant-$c$ edges use the equal expression

$$
[d(c+p-Q_7)+jD]^2+j(d-j)D^2+(i-j)d(2Dc+\kappa).
$$

These four edge minima include a global minimum. Along any line of fixed $c+p$ the objective is affine, so moving to one of its bounding edges can attain a value at least as small. This also covers equal coefficients and degenerate rectangles. Sum the row minima and maxima with their public multiplicities to obtain $L_{ij}$ and $U_{ij}$.

For a known vector, $d^2E_7$ is bounded above by

$$
U_{ij}-d\,[iG+\min((j-i)H_-,(j-i)H_+)]
$$

and bounded below by the analogous expression with $L_{ij}$ and a maximum. Take the least of the upper bounds and the greatest of the lower bounds. Call the resulting span $w(G,H_-,H_+)$. For fixed coefficients the selected endpoint in each expression depends only on the sign of $j-i$. Thus the span is a minimum of affine functions in its three arguments, and is concave. Use all 98 pairs $9\le i\le22$, $11\le j\le17$ on task one, and the reflected pairs $(32-i,32-j)$ on task two.

Every vector in the enclosing cubes has nonnegative span, even when its exact gain tuple is absent from the BF16 sources. To see this, allow the raw coordinates to range continuously between their public cell endpoints. The common linear form $z$ fills its whole interval, and each private form $h_i$ independently fills its own interval on disjoint coordinates. For a vector in cube $s$ choose $z=z_0+32s$ and $h_i=h_0+32r_i$. This gives a simultaneous real product on all rows. Its baseline obeys every rectangle inequality and its $H$ lies in the bounds just used. This argument permits summing the concave upper bound over the full enclosing set.

## Counting the possible pairs of a baseline and a vector

The number of compatible baseline indices for a gain vector is at most $1+w/(256d^2)$. We can bound their sum over a group by its cardinality times that expression evaluated at the group's arithmetic means. This is Jensen's inequality for a concave function. Equivalently, choose one upper affine expression and one lower affine expression at the group mean. Their difference bounds the span at every member and sums exactly to the value at the mean times the cardinality.

In the first cube, the mean of each normalized private coordinate $r_i$ is $(n-1)/2$. In any later cube, the new vectors are the difference of two cubes on $\{0,\ldots,n-1\}$ and $\{0,\ldots,n-2\}$. Consequently

$$
\mu=\mathbb E[r_i]=\frac{(n-1)n^g-(n-2)(n-1)^g}{2J},\qquad
\nu=\mathbb E[\min_i r_i]=\frac{(n-1)^g}{J}.
$$

For the latter identity, sum the counts $(n-a)^g-(n-a-1)^g$ over $1\le a<n$. They telescope. Divide shifts $1$ through $C$ into 24 contiguous bins with endpoints $1+\lfloor bC/24\rfloor$ and $\lfloor(b+1)C/24\rfloor$ for $0\le b<24$. For a nonempty bin let $\bar s$ be the midpoint of its integer endpoints. The three means in this bin are

$$
\bar G=g(K+z_0+h_0+32(\bar s+\mu)),\qquad
\bar H_+=g(h_0+32\mu),\qquad
\bar H_-=\bar H_+-32g\nu .
$$

Sum the bounds on the initial cube and the 24 bins. Taking the integer part gives a sufficient cardinality for one task because the actual count is integral. The baseline capacities averaged over the enclosing gain vectors, expressed in physical loss units and rounded upward, are $36{,}767{,}911$ and $36{,}766{,}238$. The product of the two exact task capacities is at most $0.957120\cdot2^{15928}$. All decisions and the final comparison use integer or rational arithmetic. [Calculation](packet.py) · [Output](output.txt)

## Encoding, decoding and cost

Order the gain vectors by their first containing cube, then lexicographically within its new points. For each vector compute its lower and upper baseline bounds and the known residue $\sum Q_8^2-G$. Allocate one consecutive index per aligned lattice point in that interval. An interval with no aligned point uses zero indices. The sum of these allocations is at most the cardinality just proved. A task packet is the start of the vector's block plus the ordinal of the measured $E_7$. At decoding, locate that block, restore $E_7$ from its first lattice point and ordinal, and apply the decoded tile gains. Combine the two task packets in mixed radix. The radix sizes and all cell information depend solely on the fixed public data. A reader can answer a ceiling by enumerating feasible masks and selecting the minimum exact first loss.

This gives a finite encoder and decoder. A direct implementation evaluates the true and decoded products at setup and may enumerate as many as $n^g+CJ$ gain vectors per task to assign or locate an index. That quantity has 7,859 bits at this shape. The 25-group count takes far fewer operations than exhaustive ranking. Once the tables are decoded, pricing a particular mask costs at most $2g$ additions. The proof supplies a storage minimum and gives no measured speed advantage. The [small exhaustive replay](small.py) implements the full block allocation and recovers every mask on 3,240 small sources, including a three-tile case with 9,939 allocated indices under a proved cap of 10,327.

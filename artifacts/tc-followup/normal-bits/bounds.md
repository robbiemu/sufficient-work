# Uniform and fixed-bank upper bounds

Assume the magnitude and scale envelope in the [main result](README.md). Write $E=D_7$ for the total all-/7 loss and $\delta_i$ for the increase in that loss on switching tile $i$ to /8. Each tile changes disjoint output entries, so $E+\sum_{i\in S}\delta_i$ recovers every mask loss, including ties. We encode one vector per task. The declared shape, format and coding conventions are public. All upper counts below include both vectors and exclude file framing.

## A packet throughout the envelope

Let $\varepsilon=2^{-11}$ be the binary16 relative rounding bound for the normal scales in use, and $P=32k$. For nonzero weight row and activation column maxima $M,N$ we have $M<2,N<16$. The /8 weight scale is exactly $M/8$, because normal power-of-two division preserves its BF16 significand in binary16. The other proposed scales have relative errors at most $\varepsilon$. The all-zero rows and columns obey the same absolute error bounds with zero entries. The integer A8 and /7 levels cannot overrun the level endpoint following nearest rounding, since $127/(1-\varepsilon)<127.5$ and $7/(1-\varepsilon)<7.5$.

For one entry let $Y=WX$, $Y^*=W\widehat X$ and $Q_j=\widehat W_j\widehat X$. The encoded activation obeys $|\widehat X|\le N(1+\varepsilon)$ and $|X-\widehat X|\le N(1+\varepsilon)/254$. The /7 absolute weight error is at most $M(1+\varepsilon)/14$, and the /8 error is at most $M/8$, including its last cell. Hence
$$
|Y-Y^*|\le r=P(1+\varepsilon)/254,\qquad
|Y^*-Q_7|\le v_7=P(1+\varepsilon)^2/14,\qquad
|Y^*-Q_8|\le v_8=P(1+\varepsilon)/8 .
$$

The signed weight decodes differ in magnitude by at most $M(1/8+\varepsilon)$. To see this, write $a,b$ for the nonnegative /7 and /8 codes on $|w|$ and write $s_7=M(1+\eta)/7$. Monotonicity gives $a\le b$. If $b\ge a+2$, then $a\le5$ and the necessary rounding inequalities imply $7(a+3/2)\le8(1+\varepsilon)(a+1/2)$, impossible for these $a$. Thus $b$ equals $a$ or $a+1$ and $|a/7-b/8|\le1/8$. The relative error in $s_7$ adds at most $M\varepsilon$. This gives
$$
|Q_7-Q_8|\le h=P(1+\varepsilon)(1/8+\varepsilon).
$$

Every BF16 source weight is a multiple of $2^{-19}$ and every BF16 activation of $2^{-21}$. Every scale in the envelope is a multiple of $2^{-22}$. Consequently $Y\in2^{-40}\mathbb Z$ and $Q_j\in2^{-44}\mathbb Z$. With the bank public one can subtract $\sum Q_7^2$ from $E$ and $\sum(Q_8^2-Q_7^2)$ from each $\delta_i$. The remaining scalars $Z_0=\sum(Y^2-2YQ_7)$ and $Z_i=2\sum_{i}Y(Q_7-Q_8)$ all live on the grid $t=2^{-83}$. Here $\sum_i$ in $Z_i$ ranges over entries in tile $i$. Center their intervals using $Y^*$ in place of $Y$. The offset radius is at most $32m(2rv_7+r^2)$ and a tile radius at most $2\cdot2048\,r h$, since a tile contains at most 2,048 output entries.

In a closed interval of span $s$ a grid of step $t$ has at most $C(s,t)=1+\lfloor s/t\rfloor$ sites. Store the zero-based index above the first possible grid point. Thus for each task use one field of cardinality $A=C(2\cdot32m(2rv_7+r^2),t)$ and $g$ fields of cardinality $H=C(4\cdot2048\,rh,t)$. Their joint mixed-radix index across both tasks costs at most $\lceil\log_2[(A H^g)^2]\rceil$ bits.

For a standalone loss packet the total $E$ and each $\delta_i$ live on $t'=2^{-88}\mathbb Z$. The offset lies between 0 and $32m(r+v_7)^2$. A change lies between $-2048(r+v_7)^2$ and $2048(r+v_8)^2$. Use interval sizes $C(32m(r+v_7)^2,t')$ and $C(2048[(r+v_7)^2+(r+v_8)^2],t')$ in the same mixed-radix formula. The packet reproduces all mask losses without requiring the original weights, activations or encoded bank at query time. The weaker allowance of only known weights is included. At $m=4864,k=896$ the public-bank and standalone caps are 17,665 and 18,971 bits. The [integer replay](check.py) also reports the separately rounded field caps.

## A packet on the entire fixed public fiber

Fix the exact constructed weights and encoded banks, including all scales. Now allow **any** raw BF16 activations in the envelope consistent with those banks, with arbitrary variations of originally zero padding or drive entries. Only coordinates with nonzero weights affect the answers. This extension beyond the counting family makes it possible to compare the lower bound with a packet for all sources indistinguishable to the public reader.

The normal scale $s$ of a nonzero activation column uniquely identifies its BF16 maximum $N$. Any two distinct positive BF16 magnitudes have ratio at least $256/255$, whereas two positive values that round to the same normal scale have ratio at most $(1+\varepsilon)/(1-\varepsilon)<256/255$. For each encoded level $q$ enumerate zero and the positive and negative BF16 values within the permitted magnitude range, keep those of magnitude at most $N$ that encode to $q$, and retain their two extrema. The exact nearest-even endpoints are included by this enumeration. Considering these cells independently can enlarge the source set because all extrema together need not attain $N$. Such enlargement gives a valid upper bound.

All product entries and coefficients below are publicly computable except the indicated raw $X$. In a tile,
$$
Z_i=2\sum_{r,c\text{ in tile }i}(Q_7-Q_8)_{rc}\sum_j W_{rj}X_{jc}.
$$
In both banks the encoded private activations on all tiles are zero. The 63 regular rows of each tile repeat the same weight pattern after translating its four private addresses. They therefore have identical $Q_7-Q_8$. The final row of the first tile has $Q_7=Q_8=0$ in every column; the other final rows are zero. Splitting the linear sum over common and private addresses gives $Z_i=z+h_i$. The same $z$ applies on every tile, and $h_i$ uses just four private addresses across the columns of tile $i$. Both parts, separately, are multiples of $t$ because each summand is $2(Q_7-Q_8)WX$.

For each coordinate and column first sum its signed coefficient over rows. Multiply by the two cell extrema, reversing them when the coefficient is negative. Sum the lower and upper limits separately to bound each of $z,h_i$. In $t$ units the private span on both tasks is
$$
S=12{,}353{,}460{,}929{,}649{,}064{,}460{,}021{,}830{,}041{,}020,
$$
and the common span is
$$
C=95{,}457{,}234{,}448{,}929{,}085{,}294{,}630{,}646{,}160{,}896.
$$
The intervals depend only on public values. With $n=S+1$, subtract their public lower endpoints. The possible gain vectors belong to $\bigcup_{s=0}^{C} (\{0,\ldots,n-1\}^g+s\mathbf1)$. Its exact lattice cardinality is
$$
T_g=n^g+C\,[n^g-(n-1)^g].
$$
The initial cube contributes $n^g$. Each next cube meets the preceding union precisely in its overlap with the preceding cube, of size $(n-1)^g$. This counts the enclosing union exactly. The source may fill a proper subset.

The index is constructive. For a normalized integer vector $v$ its first containing cube has shift $s=\max(0,\max_j v_j-n+1)$. In the first cube use ordinary base $n$. For a later cube the translated vector has at least one coordinate $n-1$. Group the new points by the first occurrence of $n-1$. With $p$ earlier coordinates there are $(n-1)^p n^{g-p-1}$ possibilities. The prefix and suffix give an ordinary mixed-radix index within this block. The inverse locates the block and decodes the two parts. This costs $O(g)$ scalar digit steps after the required integer powers or running block sizes are available. The integers can have thousands of bits.

For the baseline, each row and column obtains public bounds $l\le Y\le u$ by summing the interval products $W_{rj}X_{jc}$. The local squared loss then lies in
$$
[\max(0,l-Q_7,Q_7-u)^2,\ \max\{|l-Q_7|,|u-Q_7|\}^2].
$$
Sum these intervals, using $g$ copies of the regular-row bounds and one offset-row bound. The translated scalar $Z_0=E-\sum Q_7^2$ lives on $t\mathbb Z$. Let $A_j$ be one plus the integer part of the interval span divided by $t$ on task $j$. An index of cardinality $A_1 A_2 T_g^2$ suffices for the whole two-task packet. For $g=76$ the two offset capacities are $3{,}604{,}794{,}338{,}165{,}752{,}060{,}821{,}832{,}899{,}046{,}765$ and $4{,}819{,}158{,}048{,}770{,}254{,}552{,}082{,}079{,}894{,}023{,}533$. Each gain-vector index uses at most 7,859 bits separately. Combining all four radices gives **15,942 bits**. All interval arithmetic, the cube encoder and its inverse are in the [fixed-bank replay](fiber.py).

Constructing the intervals can scan the output rows, input coordinates and 32 columns of each task, accumulating signed coefficients and interval endpoints as well as the reference and decoded products. The special repeated rows need be counted only once per type in the public calculation. The setup takes $O(64mk)$ scalar operations plus the finite-format cell enumeration, public indexing and packing, with big-integer widths charged separately. Decoding recovers both full loss tables. The result concerns retained information and introduces no time advantage over computing the tables directly.

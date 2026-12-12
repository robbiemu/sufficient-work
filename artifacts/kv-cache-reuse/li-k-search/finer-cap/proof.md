# Integer support, issuance and accounting

The input to one call is a native two-head query, a causal prefix of original BF16 keys and values in one KV group, and the index published for its eligible blocks. A row has 128 coordinates and occupies 256 bytes per original K or V. For a query at zero-based position $p$, write $n=p+1$, $g=\max(0,\lfloor(n-64)/128\rfloor)$ and $P=128g$. Rows $P,\ldots,n-1$ form the compulsory chronological tail. Each of the two criteria uses a separate cold reader and pays separately.

## Enclosing each original score

All finite BF16 numbers in a block are exact integers in a common power-of-two unit. A zero contributes no restriction to the unit. On each coordinate let $m$ and $M$ be the exact minimum and maximum and $s=M-m$. Store both original BF16 endpoint words, choosing the first row in chronological order at each numerical tie. This convention retains a first negative-zero word when the entire coordinate is numerically zero. When $s=0$, store code zero. Otherwise the stored byte is

$$c=\min\left(255,\left\lfloor\frac{256(k-m)}{s}\right\rfloor\right).$$

For $k<M$, the floor inequalities yield $cs\le256(k-m)<(c+1)s$. At $k=M$ the capped code is 255 and the right endpoint is attained. For a constant coordinate both endpoints equal $m$. Thus every original coordinate is in the closed interval

$$m+cs/256\;\le\;k\;\le\;m+(c+1)s/256.$$

For the complete prefix the K unit is the finer of the paid descriptor's cumulative block unit and the paid original tail's unit. Conversion to finer units preserves every cell inequality. Decode the original query in its own exact native unit. A positive $q_j$ takes the upper coordinate endpoint and a negative $q_j$ takes the lower. The resulting outward integer support in raw dot units is

$$u_i=q^\top m+
\left\lceil\frac{\sum_j q_js_j c_{ij}+\sum_{j:q_j>0}q_js_j}{256}\right\rceil
\;\ge\;q^\top k_i.$$

The ceiling applies once to the signed sum, including a negative numerator. For example, the fixture has changing coordinates $(0,2),(1,1),(2,0),(3,-1),(4,-2)$ and a third coordinate fixed at 3. For $q=(3,-2,1)$ the original dots are $-1,4,9,14,19$ and the supports are $0,5,10,15,19$. Reversing $q$ gives supports $1,-3,-8,-13,-18$ for original dots $1,-4,-9,-14,-19$. Both endpoint saturation and outward rounding affect these numbers. [Executable fixture](fixtures.py) · [Exact outputs](fixtures.json)

The source conversion accepts exactly represented native-grid integers with magnitude below $2^{53}$. Each seal product $256(k-m)$ therefore fits the checked 64-bit numerator. In the reader, if $Q=\max_h\sum_j|q_{hj}|$ and $S=Q\max_j s_j$, the absolute sum of the code products plus the positive correction is bounded by $256S$. The fast path guards that bound and the final endpoint-plus-ceiling magnitude. Otherwise Python integers evaluate the same expression and the result must fit the signed dot table. Original paid dots, tickets and final numerical guards retain their frozen restrictions. A finite block mixing the smallest subnormal and the largest normal is a reproducible refusal of the original conversion. Another fixture promotes a wide 256-cell numerator while preserving its representable $2^{59}$ result. All native calls used the guarded machine-integer support path. [Seal](archive8.py) · [Support and opening](reader8.py)

For a common original block the four-bit code equals $\lfloor c/16\rfloor$, including the top endpoint. Each eight-bit closed interval is a subinterval of its corresponding four-bit closed interval. This gives a rowwise raw support comparison with four-bit caps. Storage and the two criteria's purchased output rows still enter the complete lifecycle bill.

## Paid maximum and first passing gate

The reader opens every eligible frame and the original tail K. For each head the current best score is the largest original dot among the already purchased rows. The frozen heap opens the highest remaining upper support while it strictly exceeds that incumbent. Ties use ascending row ID. A purchased row supplies both native dots. At termination every remaining candidate is bounded by a purchased maximum for that head. The exact maximum is never an input from the observer.

With $d_i$ the exact original dot, $m_h$ its paid maximum, and $e$ the sum of the K and query grid exponents, the unnormalized weight in ticket units is $2^{53}\exp((d_i-m_h)2^e/\sqrt{128})$. Monotonicity makes the directed ticket upper at $\min(u_i,m_h)$ valid for each unknown row. Add them for an upper on all unopened mass. In RMS mode also add the ticket upper times each row's paid outward norm. A new original K buy replaces both head estimates with exact original-dot ticket intervals. The probe order is fixed after the max search by descending largest ticket upper across heads, chronological ID on ties. It uses neither marks nor a spectrum.

At each checkpoint the frozen loop checks the seed alone, then all purchased rows. Bought rows omitted from the seed contribute their exact-score upper tickets. When either gate opens, retain the first passing prefix of extra purchased rows in descending exact head score, chronological ID on ties, after the seed. A head freezes at its own first successful checkpoint. The other head can continue buying shared K. Their retained union pays each original V row once, with the required tail V purchased at initialization. Issuance normalizes the retained lower tickets and rounds the exact original-value sum to FP32 with ties to even. [Frozen cap loop](../small-scratch/screen.py) · [Gate and final prefix](../aggregate-mass/run.py)

For ordinary mass, $39U\le A$ certifies $U/(A+U)\le1/40$, where $U$ bounds omitted ticket mass and $A$ is retained lower mass. For RMS, the frozen integer test uses retained lower mass, retained ticket uncertainty, the three retained norm moments and both omitted bounds. It certifies $\|\widehat y-y\|_2\le0.05 R$, where $R^2=\sum_i w_i\|v_i\|_2^2/\sum_i w_i$ uses the original dense attention and original values. The whole norm wire for sealed V is read anew and the tail norm codes come from the already purchased original V. [Original-word RMS argument](../local-envelope/proof.md) · [Numerical gate](../local-envelope/adaptive_closure.py)

The generic compact entry point passes its legacy full-read selector to an adapter. The adapter supplies its own 256-cell opening and named-buffer counter. The four-bit reader, spectral projection and low-plane refinement do not interpret any eight-bit metadata. The remainder of the reviewed cap loop runs with its original sources, including its first-gate and FP32 issuance code. Only the two bindings are temporarily installed, in a process executing one serial decision at a time. The original K/V ports return actual file slices at requested row IDs. The numerical observer sees the complete capture arrays only after both cold requests at that position have returned. [Adapter](reader8.py) · [Ports](../append-fine/experiment.py) · [Harness](run_native.py)

## Append representation and transfer formulas

The canonical block holds 512 endpoint bytes then 16,384 row-major uint8 codes. Its alternative layout transposes the code matrix, with endpoints first in both. Both layouts have literal and zlib-9 encodings. Each 128-byte frame header carries C8F1, version, layout, encoding, cell width, shape, chronological ordinal, block grid, payload length, canonical length, aligned frame size and canonical raw SHA-256. All unused header and payload bytes must be zero. The decoder inverts the transpose, requires exactly one complete compressed stream consuming the declared input and, for either codec, hashes the entire recovered canonical block. The writer round-trips all four choices before selecting the smallest aligned frame, with layout and encoding IDs resolving ties.

A separate 128-byte C8D1 descriptor records the pointer width, geometry, grid, count, frame-stream extent and directory extent. Per-frame uint64 ends occupy sixteen slots per 128-byte directory line. At every seal the serial writer appends only the winner, updates one directory line, then writes the new descriptor. On a partially occupied line it first reads that line. Original K and optional norm V come from actual one-block file reads. The immutable frames through any saved directory reconstruct the historical prefix. The experiments assume serial publication, and measure the file extents requested by this representation.

Write $L=128$, $F_g$ for total selected frame bytes and $D_g=L\lceil g/16\rceil$. The complete new cold index costs $L+D_g+F_g$. If $K_b,V_b$ count distinct purchased original rows, a decision costs

$$L+D_g+F_g+256(K_b+V_b)+\mathbf{1}_{\rm RMS}(256g).$$

Every header and all padding appear in $F_g$. The extra RMS term is 2 bytes for each of $128g$ sealed values. The full from-empty writer costs

$$32768g+F_g+L(1+4g-\lceil g/16\rceil)+\mathbf{1}_{\rm RMS}(32768+256)g.$$

The $L$ term counts one initial descriptor, $g$ descriptor reads and rewrites, $g$ directory writes and $g-\lceil g/16\rceil$ directory reads. At $n=2239$ only sixteen blocks qualify and 191 original tail rows remain. The next row makes the seventeenth block eligible, leaves a 64-row tail and starts a second directory line without reading its previous contents. Both complete issuers run across this transition in the synthetic fixture. In the sixteen native long calls $g=127$ throughout. The common original K/V ingress is $512n$ per layer through the phase's last row and each two-head call adds 512 Q bytes and 1,024 output bytes. [Append writer, reader and codec](archive8.py) · [Cost reconstruction](account8.py)

Temporary trial payloads, zlib work, decoded codes, original-row scratch caches, postdecision address transcripts and dense verification are accounted apart from these source/index transfers. Neither the acquisition counters nor the traced Python allocations measure hardware latency, cache misses or device DRAM traffic. Full-K controls retain their own exact-score selective-V issuer and the same original contracts. [Control accounting](../review/decode-workload/accounting.json) · [Four-bit append control](../append-fine/README.md)

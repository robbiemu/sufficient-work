# Weighted collision reservoirs at mixed seal 127

The fixed two-head sketch fits the query budget before values. Its paid confidence bounds fail at both difficult heads. Offset 127 is the sole query in this experiment. The fixed cold complement has 57,256 rows.

| Head | Tables | Seeded estimate | Paid second moment | Moment upper | Paid range | Product upper | Earned allowance |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1,536 | 0.216087 | 14,747,852.20 | 339.411738 | 10,618.69276 | 41.554850 | 0.416531896 |
| 3 | 384 | 0.024179 | 112,467.16 | 59.266048 | 794.73060 | 12.327570 | 0.052973099 |

The full-row diagnostic gives Gaussian means 0.2115929 and 0.0244118. Evaluating the rowwise majorant for the second moment with all original lattice vectors gives 0.711693 and 0.00485970. The corresponding rowwise range majorants are 36.8611 and 2.39942. These binary64 diagnostics locate much of the loss in the box proof. The paid query reads the retained original keys and the published sketch. Its confidence calculation uses 64 aggregate boxes and one bucket record per table. Heads 1 and 2 retain their purchased Fourier caps 0.0271532 and 0.00835975 against reference allowances 0.0311419 and 0.0232511.

## Estimator and certificate

Use integer weights B, total S, and probability alpha = B/S. Set x = 256z and use the query-grid vector u on the same 2^20-turn lattice. The Gaussian K is exp(-2 pi² ||x-u||² / 2^40). Each independently drawn table takes the constant hash with probability 1/4, or uniformly samples one coordinate and an integer shift from 0 through 65,535 to select a bin of width 65,536. Its row collision probability is p_i = 1/4 + (3/4) sum_j max(0, W - |x_ij-u_j|)/(128 W). Each nonempty bucket stores its exact integer mass A and one row sampled in proportion to B inside that bucket. The reader evaluates Z = C(A/S) K_i/p_i for the query bucket, with zero for an empty bucket. Conditional expectation over the representative cancels A. Averaging over the hash cancels p_i. Consequently E Z = C sum_i alpha_i K_i, which dominates the fixed-complement original mass. [Weighted hashing estimator, §3.2](https://proceedings.mlr.press/v97/siminelakis19a.html)

For example, take two equal-weight rows, C = 1, the first row at u and the second at least W away in every coordinate. Write its kernel as b. A nonconstant table returns 1/2. A constant table selects 1 or 4b with equal probability. The resulting mean is (1+b)/2.

The exact second moment is C² sum_i,j alpha_i alpha_j K_i² p_ij / p_i². For k = 1 the length of allowed shifts in a coordinate for two keys is max(0, W - span(u,x_i,x_j)). The publisher makes 64 equal-count leaves by repeatedly bisecting the widest coordinate, with stable sorting and no query input. Each 520-byte leaf stores its integer mass and coordinate minima and maxima. For each leaf g, its closest-box squared distance gives an upper K_g and largest coordinate differences give a lower p_g. The boxes give Q_gh >= p_ij by the minimum feasible joint span in each coordinate. With a_g the leaf probability, the paid second-moment upper V is C² sum_g a_g K_g² min(1/p_g, sum_h a_h Q_gh/p_g²). The first term uses p_ij <= p_i. A paid global range is R = max_g C K_g/p_g.

For fixed N and nonnegative independent observations, the inequality exp(-tZ) <= 1-tZ+t²Z²/2 gives the upper endpoint mean(Z) + sqrt(2V log(400)/N). The second option uses R[1-(product(1-Z/R)/400)^(1/N)]. Either is a single-head, fixed-query bound with delta = 1/400 under the declared independent table and reservoir randomness. Choose the smaller zero-observation floor before sampling, which selects the product bound for each head here. The two reported endpoints also show how each fixed method performed individually. PCG64 with seed sequence [2026120817, head, table, 0 or 1] replays idealized independent hash and representative streams. Deterministic seeds under a fixed query do not by themselves supply a frequentist coverage guarantee.

Products and squared distances on the lattice use exact integers. For a directed Gaussian upper the evaluator uses pi > 3.1415926535, rounds the exponent magnitude down, then takes the next Decimal above a 48-digit exponential. The query reconstructs u and the published directed C from its paid header, the actual query, and its retained-key pivot. Positive sums and quotients for the two envelope bounds round up. The script brackets the constant, powers, square roots and logarithms used by each confidence floor. It checks both adjacent horizons for the reported first all-zero horizon.

## Query and publication

The declared direct-address format reads a whole 384-byte, three-line bucket slot per independent table. It stores an eight-byte integer mass and the representative's 128 signed 16-bit coordinates. Its 16-byte table-directory entry stores the coordinate or constant tag, shift, first bin, bin count, and slot base. Out-of-range queries address a zero sentinel unique to that table. Each head also reads its 66,688-byte transform header, 128-byte descriptor, and 33,280-byte box summary. In this record layout the sample path pays for one whole bucket record per table, even with query-local retention.

The split joint query transfers 3,808,384 bytes. The common fixed charge is 2,455,296 bytes for 7,960 original keys, a rank stream, two descriptors, and two Fourier heads. This leaves 1,353,088 bytes before both hash heads and V, or 1,286,272 bytes after buying the first hash head's header and descriptor. Both matched readers buy the same additional 128-byte norm line. The two hash heads read 714,496 and 253,696 bytes, leaving 384,896 bytes for values if certification were to succeed. Gate failure occurs before any matched value replay.

Even when every observation is zero, the paid range endpoints reach 41.339582 and 12.303765 at these horizons. The moment endpoints have floors 339.195651 and 59.241869. Head zero's range proof needs at least 152,739 tables to fit the allowance even on all-zero observations. Its paid header, boxes, directory and records alone would then cost 61,195,776 bytes. Giving head zero the entire 1,353,088-byte remainder funds at most 3,132 tables in this format, even with free values and a free head three. The experiment establishes a rejection for the declared proof and wire. The dense majorants leave room for another paid certificate.

Both serialized hash banks write 4,586,240 bytes at cold publication. Including the existing rank, cold descriptor, and two Fourier roots brings the full single-phase cold index to 5,003,648 bytes. The original cold exact K backing adds 16,646,144 bytes, for 21,649,792 bytes of fused K/index publication versus 13,227,776 bytes for matched split. At the first append the positive design adds 32,768 bytes of exact K and a 128-byte descriptor. Split writes 26,112 bytes and reads 128 bytes of prior directory. Appended rows are retained exactly, so the fixed-complement hash and box bank needs no append rewrite at this call. A separate cold input pass, when required, reads another 16,646,144 bytes. Both hash banks represent 109,931,520 logical row-table memberships. The publisher uses coordinate sorts, prefix masses, and exact integer bucket ranks. Calibration, random generation, sorting, cache traffic and host staging have no measured timing here.

## Reproduction

The frozen input evidence is revision f9fbacdc0b0b5efdc3e5e2bb9d78c97e06682327. Use assertion-enabled Python 3.12.10 with NumPy 2.5.5, the authenticated captures and the aligned 64K banks. The [positive input recipe](../positive/METHOD.md#reproduction) documents the archive, model configuration and aligned input paths. Set REPO to the evidence checkout, PACK to this directory and OUT to empty writable scratch. Run from REPO.

~~~sh
export K_ROOT_REPO="$REPO"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy cp "$PACK/prepare.py" "$PACK/gate.py" "$OUT/"
rtk proxy "$PY" -B "$OUT/prepare.py"
rtk proxy "$PY" -B "$OUT/gate.py"
rtk proxy cmp "$PACK/receipt.json" "$OUT/receipt.json"
~~~

The replay writes cold and live operands, two wire directories and the receipt in scratch. The receipt pins every wire stream and the query address sequences. The confidence statement concerns a fixed exogenous head and call with independent ideal draws. [Seeded receipt](receipt.json)

[Independent proof and wire audit](review/README.md)

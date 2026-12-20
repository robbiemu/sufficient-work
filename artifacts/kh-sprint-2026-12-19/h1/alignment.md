# Aligning the signed Walsh coordinates with exceptions on both axes

Suppose d=2^k, s≥0 and a sign Hadamard in bits satisfies

    M_ij = a_i + c_j + x_i · y_j

off some ≤s rows and ≤s columns together, for unknown label permutations x,y of F₂^k. Neither the exceptional lines nor the signs nor the labels are given. Assume d>16(s+1)(k+1), since otherwise a full scan and dense signing fit O(md(s+1)(k+1)). Use first indices throughout.

The first stage of [the two-sided recovery algorithm](outliers.md) produces two explicit signed permutations giving an exact Walsh formula off at most 2s rows and 3s columns. These exceptional sets are not yet located. It takes O(d(s+1)²(k+1)) scalar probes and O(d(s+1)²(k+1)^3) elementary operations. There is no enumeration of choices of s bad lines.

## Generating panels

Take 2s+1 disjoint panels of k+1 physical rows. Start each at a fresh anchor row p. Read every panel row in full. For each column j use the label consisting of M_ij + M_pj for the other rows i added to this panel. While fewer than k label bits are present, at most d/2 buckets are occupied. Pair within buckets to get at least d/4 disjoint equal-label pairs. Pick 4s+1 such pairs and read their columns in full. For each pair, exactly half of all physical rows separate the pair by the new label bit, by column orthogonality. Fewer than d/4 rows are already used across all panels. Thus the average over unused rows of the number of selected pairs separated is greater than (4s+1)/3>s. Choose a fresh row separating more than s pairs. It separates at least one pair of good columns.

At least s+1 panels are clean, meaning all their rows are good. On any such panel all partial label bits on good columns are affine forms on y_j, with linear parts x_i+x_p. The new linear part is independent of the old ones because it separates two good columns with identical old labels. Thus at completion the k-bit label L^p_j is an invertible affine change of y_j on every good column. Keep also the bit t^p_j=M_pj. On good columns the signed labels satisfy

    (L^p_j,t^p_j) = (T_p(y_j), c_j + f_p(y_j))

for an invertible affine T_p and an affine binary form f_p. Such maps on pairs (y,c) form a group under composition. No physical column is assumed clean.

## Accepting one approximate coordinate system

Retain panels having at least d−s distinct k-bit labels, including every clean panel. For each retained panel p find 2s+1 disjoint sets of physical columns whose L^p labels are affine bases. Greedily extract one basis at a time. More than d/2 distinct labels remain, so the remaining labels still span affinely.

Check every ordered pair of retained panels p,q. On each precomputed basis of p, interpolate the unique affine map T from L^p to L^q there and the unique affine form f taking values t^p_j + t^q_j. Count a basis with singular T as an abstention. Keep a map (T,f) only with more than s votes. Call q compatible with p if this map exists and

    (L^q_j,t^q_j) = (T(L^p_j), t^p_j + f(L^p_j))

holds on at least d−s columns. A panel is compatible with itself. Two clean panels always pass, since at most s of the disjoint bases meet a bad column and the true relative map passes the check.

Choose any p with at least s+1 compatible panels. Such p exists and at least one compatible q is clean. Invert the verified relative map and compose with the true map of q. This proves that p has the asserted signed affine correspondence on all but at most 2s columns. We need not know which q was clean. Replace duplicate occurrences of L^p by unused labels, keeping one copy of every observed label and leaving the sign bits alone. At most s positions change, so the resulting permutation L and sign bits t agree with a single true signed affine change off at most 3s columns.

## Interpolating the other axis

For each original good row i the function M_ij + t_j on the remaining columns is of the form b_i + u_i · L_j. Its linear part u_i is an invertible affine change of x_i, so these labels are distinct among good rows. Take 6s+1 disjoint affine bases of L, again possible by the size bound. Read their columns and interpolate the affine row formula on each basis for every i. A strict majority recovers the correct coefficients on all good rows. Allow arbitrary defaults where no majority exists. At most s labels need to be replaced to complete the row permutation, at a loss of at most s additional correct rows. Thus

    M_ij = b_i + t_j + u_i · L_j

outside a union of at most 2s rows and at most 3s columns, and u,L are permutations. The good set in this new statement can be smaller than the original one. A later detection step should use the enlarged budgets.

## Work

Bucket formation and counting separators use O(d(s+1)²(k+1)) word operations with direct k-bit indexing, including the full line probes. Repeated greedy affine-basis extraction uses O(d(s+1)²(k+1)²) bit operations by ordinary incremental elimination. Each ordered pair takes O((s+1)(k+1)^3+d(k+1)²), using matrix inversion to interpolate maps, strict majority by a bit trie or a candidate-and-count pass, and just one full comparison over columns. There are O((s+1)²) pairs, and s<d. The last interpolation takes O(d(s+1)(k+1)^3). This proves the claimed costs in the ordinary word model with O(k+1)-bit indices.

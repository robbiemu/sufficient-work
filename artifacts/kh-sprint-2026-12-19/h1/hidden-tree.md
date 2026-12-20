# Counting nearby Hadamards with the whole binary tree hidden

This addresses H1 in the deterministic adaptive scalar probe model with unrestricted computation between probes. The ordinary T_d of hidden.md and tree.md has a supplied binary column hierarchy. Here *none* of the hierarchy is supplied. In particular arbitrary column permutations are allowed. A larger family permits the choice between a row and a column split separately at every internal node.

For d a power of two, let U_1 consist of the two signs. A member of U_{2n}, possibly after transposition and signed permutations of the two axes, has its rows in pairs of the form

    (X_a, Y_a),    (X_a, −Y_a)          for 1 ≤ a ≤ n,

where X,Y belong to U_n and X_a,Y_a denote rows. All these matrices are sign Hadamards by the inner products within and across pairs. The family is invariant under signed permutations and transpose. Choosing no transposes includes the ordinary T_d with arbitrary hidden column order.

For any labelled sign center C, not necessarily orthogonal, and any r>0,

    log₂ |{B in U_d : dist(B,C) ≤ rd}| ≤ O(r log²(2d))                      (1)

when this set is nonempty. A deterministic adaptive tree identifies every unknown member of U_d using O(d log³(2d)) raw sign probes, with all setup probes charged. Thus hiding the whole binary hierarchy still does not give a super-polylogarithmic overhead for adaptive identification or selection. The reconstruction and sign search after enumeration can be very expensive. This argument establishes neither the time bound of H1 nor a result for arbitrary supplied Hadamards.

## Encoding at one node

At width s the decoder knows a sign center C, the encoder also knows the desired submatrix B in U_s, and D=dist(B,C)=ρs. A child center will only be a restriction of the current center, so no Hadamard assumption on C is available.

Send one flag. If D<s/2, stop. The decoder chooses the unique sign Hadamard within this strict radius. For distinct sign Hadamards B,B' of order s, E=(B−B')/2 satisfies E=−B Eᵀ B'/s. A nonzero entry has magnitude one and is bounded by |supp E|/s, so the distance is at least s. This proves uniqueness. If D≥s/2 call the node active. At s=1 simply send the sign. At a larger active node, transmit one bit to place the paired axis on the rows, transposing both matrices if needed.

There is a perfect matching of the physical rows of B and a balanced sign vector b on its columns such that each matched pair i,j satisfies

    B_i times B_j = ε_ij b,     ε_ij in {±1},

with coordinatewise multiplication. The two parts where b is positive or negative give the hidden column split. Choosing either member of each pair as representative, in any common ordering of the pairs, and restricting the resulting rows to the two parts gives two members of U_{s/2}. Indeed the choice only changes child row signs and order. Column permutations and signs are absorbed by the children. Replacing b by −b simply interchanges them.

1. Send the indices of one matched pair with at most 2ρ total errors against C. Such a pair exists by averaging D errors over s/2 pairs. List the locations of those errors in the two rows. The decoder recovers their exact product, which is used as b.
2. Mark every pair in which some row has at least s/8 errors. There are at most 8ρ marked pairs. Send their row indices and the bit ε_ij of each pair relative to the chosen b.
3. The decoder can match every unmarked row i by finding the unique distinct unmarked j and sign ε for which

       dist(C_i times b, ε C_j) < s/4.

   For the true partner and sign the distance is strictly below s/4 by the two row error bounds. For a nonpartner the underlying distance for B is s/2 by orthogonality, and for the opposite sign of the true partner it is s. Both remain above s/4 after the allowed errors.
4. Order pairs by smaller index. Consider the two choices of representatives taking all smaller indices or all larger indices. Send one bit specifying the choice with fewer errors on the selected rows. Restrict B and C to these representatives and to the two column parts, in physical order within each part. These are the two child targets and centers. Encode them recursively. Once decoded, the missing row of each pair is recovered by multiplying its representative by ε_ij b. Undo the transpose when applicable.

The two options for the representatives partition all the errors. Thus the two child distances satisfy D_0+D_1 ≤ D/2, so their normalized radii satisfy

    ρ_0 + ρ_1 = (D_0+D_1)/(s/2) ≤ ρ.                                    (2)

This step prevents any multiplication of the error budget down the tree. A fixed rule to take all smaller indices without the choice bit could fail this inequality.

## Length and probes

At an active node the message excluding children costs O(ρ log(2s)) bits. Send error locations as row-within-pair and column indices, matched pairs as two row indices and one sign, using a continuation bit for each list entry and a terminating bit. All constant costs fit since ρ≥1/2. Counts need not be known to the decoder. The flag of each stopped child can also be charged to its active parent. If the root is stopped for every candidate then the set in (1) has at most one member. Otherwise the root flag costs one bit and r≥1/2. At each depth the sum of normalized radii is at most r by (2). Summing O(r log(2s)) over the log₂ d+1 depths proves (1), since each message decodes to at most one table from C. Neither a unique underlying tree nor its prior disclosure is required.

For a deterministic probe strategy enumerate all surviving candidates. With n≥2 candidates let u be the largest minority fraction of a single cell under the uniform distribution. The cellwise majority is a sign table and expected distance to it is at most u d². At least half the candidates lie in its 2u d²-ball. Moreover u≥1/(4d) because two independent uniform candidates have expected distance at least d/2 and at most 2u d². Using (1) gives

    log₂ n ≤ 1 + O(ud log²(2d)) = O(ud log²(2d)).

Reading a cell attaining u drops log₂ n by at least −log₂(1−u)≥u on either answer. Starting at log₂ n≤d², this multiplicative decrease takes O(d log³(2d)) steps to get below one. After identification, the usual random-sign union bound for any fixed bank ensures the existence of an H1 mask, available by exhaustive search. No other matrix entries are needed. The argument applies to any specified subfamily as well.

## Small example and boundary

Use order-eight Walsh in the natural binary order and split the columns by their high bit, pairing rows i,i+4 for i<4. Form C by flipping column zero in rows 0,1,2,3. Then D=4, exactly the active threshold. Every pair is marked and one pair with one error suffices to encode b. Taking the smaller representatives gives total child distance four, so that their normalized radii sum to one, twice the parent radius 1/2. Taking the larger representatives gives zero. The same C is at distance four from the Hadamard obtained by negating column zero everywhere, so the strict inequality in the stopping rule matters.

The proof uses the same product b on an entire perfect matching. A general sign Hadamard need not admit such a matching on either axis. A raw-table algorithm also cannot assume a candidate's split is the true one merely because it nearly matches many row products.

## Related observation for single equivalence classes

For any fixed sign Hadamard A, its full orbit under signed row and column permutations satisfies (1) too, even without a recursive structure. If r<1/2 use uniqueness. For r≥1/2 choose t=ceil(6 log₂(2d)) random physical rows independently with replacement from B in the ball. With probability at least 3/4 these positions distinguish all 2d signed columns of B. Distinct non-antipodal signed columns disagree on half the rows, antipodes on all rows, and a union bound suffices. The expected number of sampled errors against C is at most tr. With positive probability the signed columns are distinguished and there are at most 4tr errors by Markov. Send these physical row indices, the corresponding signed source row indices in A under one presentation of B, and the locations of the errors. This determines every signed source column because the source column signatures on those signed source rows coincide with the full set of distinct observed signed signatures. Analogously choose t physical columns distinguishing all signed rows, and send their indices and error list. With the column action known this recovers every signed source row. The total cost is O((1+r) log²(2d)) bits. Signs or labels in a presentation can be nonunique without affecting decoding of the actual table. The probe argument applies unchanged, and a known union of L such orbits contributes at most an additive log₂ L to the local log count.

## The order of the local bound is sharp

Take the [two lower examples](extensions.md#lower-examples) with K=d. Write

    A[(i,j),(u,v)] = W_q[i,u] M_u[j,v]

for Walsh W_q with q a power of two and all M_u in U_b. Splitting the high bit of u pairs the rows differing only in the corresponding bit of i. Recursing on q shows A belongs to U_{qb}. Applying this to transposed children and transposing the answer permits a different child on each outer row. This realizes the repeated-row construction. For the first example restrict the replacements to paired doubling starting from signs. The matching permutation is still recoverable from the labelled rows, retaining the factorial factor. For the second example each switched rectangle S × S^⊥ can be written in dual binary coordinates with S given by an inner row label zero and S^⊥ by an outer column label zero. The switch is a row sign of one inner Walsh factor, so the construction again belongs to U.

Thus for powers of two the Walsh-centered ball has log count Θ(r log²(2d)) in U_d throughout 1≤r≤d. The argument uses only the specified subfamilies of the lower examples. It gives no mask lower bound.

## Replay

Run `python3 -B hidden_tree_check.py`. The encoder searches for a split and emits a bit string. The decoder receives just this string and the sign center. For a stopped node it searches sign rows subject to the strict radius and pairwise orthogonality. It checks the nested radii and reconstructs all entries. The 862 cases comprise the 768 distinct signed and permuted order-four Walsh tables about a fixed center, both boundary matrices about C above, and 92 seeded examples of orders 8 through 64 with random signed permutations, transpositions and corruptions. The run includes 2,930 ordinary splits, 26 transposed splits, 2,988 stops, 5,417 marked pairs and 167 pairs inferred without transmitted labels. It tests the encoding of the hidden trees. The orbital observation is separate and the probe tree uses uncharged enumeration.

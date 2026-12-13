# Addressable supersets of rational halfspaces

Fix a rational exponent \(63/64<\beta<1\). Let \(k_i\in\mathbb Q^{128}\) be the physical key of row \(i\). A coordinate is a signed numerator and a positive denominator, each of magnitude bit length at most \(b_K\), with \(b_K\ge1\). The window, probabilities and values play no part in building this index.

**Superset theorem.** On each published nonempty prefix of \(n\) rows there is one permutation of original row identifiers. For every rational closed halfspace \(h\), let \(T(h)=\{i:k_i\in h\}\). The query returns disjoint spans of this permutation representing a set \(B(h)\) and, whenever \(T(h)\) is nonempty, an original identifier in \(T(h)\). For an effective constant \(r=r(\beta)\),
\[
       T(h)\subseteq B(h),\qquad |B(h)|\le 2r|T(h)|.
\]
The query uses \(O(n^\beta)\) spans and \(O(n^\beta\operatorname{poly}(b_K+b_h+\log(n+1)))\) worst-case bit work and aligned 128-byte backing-line accesses, where \(b_h\) bounds the rational query coefficients. Individual span slots are directly addressable. The published index takes \(O(n(b_K+\log(n+1)))\) bits in addition to the retained inputs. For every fixed append history, total expected writer bit work and accesses through row \(n\) are \(O(n\operatorname{poly}(b_K+\log(n+1)))\). Every construction tape terminates and every published index satisfies the bounds for every future rational query. All dimension- and exponent-dependent constants are finite and effective.

## The geometric premise

Use \(D=129\) and lift row \(i\) to \(z_i=(k_i,i)\). The \(z_i\) are distinct even when every physical key agrees. Assign the ID coordinate coefficient zero for each physical query. Child sizes and density now count original rows. In particular, \(\lfloor D/2\rfloor=64\).

Matoušek's *Reporting points in halfspaces*, Section 3, Theorem 3.1, applies to a finite point set in \(\mathbb R^D\). For \(L\) points and an integer \(1<r<L\) dividing \(L\), class sizes belong to \([L/r,2L/r)\). Each class lies in a relatively open simplex, possibly containing points assigned to other classes. For \(D\ge4\), a hyperplane with at most \(L/r\) points strictly on one side crosses \(O_D(r^{1-1/\lfloor D/2\rfloor})\) simplices. A hyperplane taking both strict signs on a simplex crosses it. The definition preceding Theorem 3.1 explicitly permits all affine dimensions for degenerate point sets, with full-dimensional simplices available in general position. The proof of Lemma 3.2 uses relatively open faces and also \(\mathbb R^D\) as a final cell. This covers distinct points even when they all lie on one line. Matoušek and Schwarzkopf restate the result in Section 2.1, Theorem 2.1. Their Section 2.2 imposes a general-position assumption for a different dual cutting theorem. Aronov and Sharir also state the primal partition theorem and use it for approximate counting. [Matoušek, Theorem 3.1, original author text pp. 8–10](https://kam.mff.cuni.cz/~matousek/hlf.ps) · [Journal publication](https://doi.org/10.1016/0925-7721(92)90006-E) · [Matoušek and Schwarzkopf, Theorem 2.1](https://courses.cs.duke.edu/cps296.2/spring07/papers/p16-matouscaronek.pdf) · [Aronov and Sharir, Theorem 2.1 and Algorithm 1](https://www.cs.tau.ac.il/~michas/apx-siam-final.pdf)

In the writer we only request this partition on a fixed size \(L\). Allow a label cell in \(\mathbb R^D\) to be described by \(D\) affine equations and \(D+1\) strict affine inequalities, with constant forms padding unused entries. This includes the relative simplices in the theorem, unbounded cells, point cells and the empty cell. Each nonempty cell is relatively open in the flat cut out by its equations.

Write \(\beta=p/q\) in positive integers. Try successive positive integers \(t\) with
\[
        r=3\cdot2^{qt},\qquad K=2^{pt-1}-1.
\]
For each trial choose the constant \(L=L(r)\) by the next section. Require a tuple of \(r\) cells for every ordered list \(S\) of \(L\) distinct points with these two properties.

1. Every sampled point can be assigned to a containing cell with at most \(2L/r\) assignments per cell.
2. Every affine form \(f\) with at most \(L/r\) sample points satisfying \(f>0\) takes both strict signs in at most \(K\) cells.

The partition theorem implies both for all sufficiently large \(t\). Its lower class size bounds the number of labels by \(r\), and \(K/r^{1-1/64}\) tends to infinity. Constant affine forms split no cell. The assertion about all \(S\) is a first-order sentence over the reals. The sample size, assignment enumeration, finite cardinality tests, and witnesses of positive and negative signs all have fixed finite arity for each trial. Decide the sentence by real quantifier elimination, and retain the first successful trial. This prices a one-time initialization depending only on the fixed parameters.

Use the definable selector from the reviewed partition construction to choose exactly one feasible tuple for each \(S\). Compile its cell membership, existence of a positive side, and existence of a negative side into fixed Boolean combinations of integer polynomial signs. The same choice of tuple occurs in all tests. For rational free inputs clear positive denominators using each variable's fixed maximum degree. Intermediate bit lengths are \(O_{D,\beta}(b_K+b_h+\log(n+1))\) and direct evaluation costs a polynomial in that quantity. The node can store sampled original rows and IDs. Every descendant again uses original coordinates. This use of the existence theorem requires neither an implementation of a full-size real-RAM partition nor storage of constructed algebraic coordinates. [Selector and compiler](../partition/proof.md#implementing-one-consistent-tuple-with-integer-predicates) · [Rational predicates](../rational-inputs/proof.md#rational-partition-predicates) · [Effective quantifier elimination](https://doi.org/10.1007/3-540-07407-4_17)

## A fixed sample certifying both density and coverage

At a node of \(m\) rows we need a list \(S\) of actual distinct rows representative simultaneously for halfspaces and for complements of unions of \(r\) allowed cells. The following construction provides it on every published tree.

Instantiate the reviewed fixed-dimensional ordinary partition construction in dimension \(D\) with exponent \(\beta_0=1-1/(2D)\). Its integer proof permits every fixed dimension. Apply the positive-denominator rational substitution above to its compiled predicates. Distinctness, the type capacities and the crossing invariant then concern the same physical points; the substitution uses no dimension-specific identity. Its constants include a maximum degree \(u\ge2\) and a raw leaf size bound \(v\ge1\). For every affine form \(f\), at any internal node of \(m'\) rows the uncertain ordinary children and the exceptional child obey
\[
     \sum_{\mathrm{uncertain}} (m_j/m')^{\beta_0}\le\tfrac12 .
\]
Here uncertainty for an ordinary cell means that \(f\) takes both strict signs on it. The published invariant holds for all real affine coefficients. The implementation only needs its rational predicates to build this auxiliary tree. The sum of the uncertain *population fractions* is also at most \(1/2\), since \(x\le x^{\beta_0}\) on \([0,1]\). [Ordinary partition invariant](../partition/proof.md#reading-and-maintaining-the-tree) · [Rational cell and width arguments](../rational-inputs/proof.md#rational-partition-predicates)

Cut this temporary ordinary tree after \(\ell\) levels. Refine every raw leaf reached up to that depth into individual rows. This yields at most \(M=v u^\ell\) nonempty disjoint groups. If two rows in a group have different ternary signs of \(f\), every ordinary ancestor cell on their common path takes both strict signs. To see the case of a zero and a nonzero, extend the line from the nonzero point a little beyond the zero point inside the relatively open cell. Exceptional edges were included in uncertainty whatever the signs. Thus groups with a nonconstant ternary sign of any fixed \(f\) have total mass at most \(2^{-\ell}\) as a fraction of the node, by induction on depth. Early raw singletons contribute zero mixed mass. The same statement holds simultaneously for all real \(f\) by the universal invariant. For any Boolean combination of ternary signs of at most \(a=r(2D+1)\) forms, the mass of groups on which its truth value varies is at most \(a2^{-\ell}\).

Choose \(\ell\) with \(a2^{-\ell}\le1/(8r)\), then take a multiple \(L\) of \(r\) with \(L\ge8rM\) and \(L>r\). All these choices are effective from the constants of the ordinary writer. A shallow node with \(m\le L\) is a raw leaf. Otherwise, for ordinary group \(j\) of size \(m_j\), choose an integer quota \(d_j\) equal to a floor or ceiling of \(Lm_j/m\) and summing to \(L\). For example, round all quotas down and round up the required number with positive fractional parts in deterministic order. Since \(L<m\), \(d_j\le m_j\). Choose \(d_j\) distinct original rows in each group. This gives \(L\) distinct sampled IDs without replicating a representative or perturbing a key.

For every such Boolean range \(F\), write \(\mu(F)\) for its fraction of all node rows and \(\nu(F)\) for its fraction of \(S\). Within a pure group its true and sample conditional frequencies agree, choosing the same frequency for an empty quota. In a mixed group this error is at most one. Reweighting all sample frequencies from \(m_j/m\) to \(d_j/L\) costs at most \(\sum_j|m_j/m-d_j/L|\le M/L\). Therefore
\[
       |\mu(F)-\nu(F)|\le a2^{-\ell}+M/L\le1/(4r).
       \tag{1}
\]
This argument includes equations, boundary hits, and predicates chosen after reading \(S\). A Boolean range can use real coefficients that are never numerically materialized. The bound holds for its actual incidence pattern on the data.

## Assigning every original row

Compute the chosen shallow cells from \(S\). For each original row evaluate its exact ordinary membership type \(U(z)=\{j:z\in C_j\}\). Give every row access also to exceptional label 0, with capacity \(\lceil m/r\rceil\). Each ordinary label has capacity \(\lceil2m/r\rceil\).

For any \(J\subseteq[r]\), the rows with \(U(z)\subseteq J\) lie in \(F_J=\mathbb R^D\setminus\bigcup_{j\notin J}C_j\). The sample's feasible assignment gives \(\nu(F_J)\le 2|J|/r\). The description of \(F_J\) uses at most \(a\) forms, so (1) gives
\[
      m\mu(F_J)\le m(2|J|/r+1/(4r))
        \le |J|\lceil2m/r\rceil+\lceil m/r\rceil.
\]
These are the capacitated Hall inequalities for sets of labels containing 0. No row is confined to a set of labels that omits 0. Assign all rows by integral max flow on at most \(2^r\) types and \(r+1\) labels, check its value \(m\), and assign actual IDs from each type in fixed order. The finite network has \(O(\log(m+1))\)-bit capacities and polynomial work in this width per fixed-size flow computation. Scanning, grouping, verifying memberships and writing child lists cost \(m\operatorname{poly}(b_K+\log(n+1))\). The construction of the auxiliary ordinary tree costs this bound in expectation for each fixed subset and terminates on every tape. It can be discarded after computing the quotas. The final node keeps the \(L\) sampled rows with their original IDs and its assigned children. [Capacity allocation and finite writer](../partition/proof.md#a-finite-sample-with-an-exact-allocation-test)

## Returning spans and a true witness

Concatenate assigned children in fixed depth-first order and store each occupied node's span offset and length. Store both original ID from permutation slot and reverse slot from ID. A query at a raw leaf compares its at most \(L\) original lifted rows with the closed condition \(f(z)\ge0\) and emits exactly the positive-or-zero rows.

At an internal node, count the \(s\) sampled rows satisfying \(f\ge0\) by exact rational arithmetic. If \(s>L/r\), emit the entire node span and take any one of these sampled IDs as a true witness there. By (1) applied to the closed halfspace, true membership is greater than \(3m/(4r)\), so the emitted span has at most \(2r\) times as many rows as its true contents.

When \(s\le L/r\), the strict positive side also contains at most \(L/r\) sample points. The shallow crossing bound now applies. Classify every occupied ordinary child by its two strict-side predicates. Accept its entire span if there is no negative side. Reject it if there is a negative side and no positive side. The latter cell cannot contain a zero, by relative openness. Recurse if both signs exist. Always recurse on a nonempty exceptional child. An accepted whole ordinary child has a true witness in its first slot. This also covers constant forms and cells contained in the query hyperplane.

Every true row is covered. Distinct terminal emissions contain disjoint original rows. Since each emission satisfies the local size bound, \(|B(h)|\le2r|T(h)|\) upon summing. Its cardinality and uniform slot selection are available from the span lengths and their prefix sums. A true witness from the search is distinct information from an arbitrary slot of an emitted dense span.

At most \(K+1\) children recurse at a shallow node. Each occupied child has at most \(\lceil 2m/r\rceil\le3m/r\) rows. Hence
\[
        \sum_{\mathrm{recursive}}m_j^\beta
        \le (K+1)(3/r)^\beta m^\beta=\tfrac12m^\beta.
\]
Dense nodes stop immediately. The sum of visited-node potentials over all depths is at most \(2m^\beta\), and each visit has constant fanout, sample size and raw cutoff. This proves the static worst-case query and span bounds. The reader only scans the sample or bounded raw leaves of visited nodes. It never materializes the IDs in a large emitted span.

Each nonleaf has at least two children, each of size at most \(3m/r<m\). There are \(O(m)\) permanent node records in a static block and \(O(\log(m+1))\) construction depths. At each depth the subsets are disjoint. Conditional on these subsets, their fixed-input expected auxiliary build costs sum to \(m\operatorname{poly}(b_K+\log(n+1))\). Building the output permutations, access tables, and all sampled-key copies and their source IDs has the same polynomial-width accounting. Use one static block per occupied bit of the prefix size and rebuild at binary carries. Each input enters \(O(\log(n+1))\) such builds, with paid rereads. Block \(\beta\)-powers sum to \(O(n^\beta)\). The header includes the current maximum key width. Pointers and variable-length source offsets have \(O(1+\log(n+1)+\log(b_K+1))\) bits. Every fetch or write pays for each aligned 128-byte line covering its fields, including raw source rows, samples, offsets, published directory, temporary writer work and emitted endpoints. The two permutations and all stored lifted keys satisfy the stated size bound. The writer uses fresh independent coins for each auxiliary build. No query bound is averaged over the published tree.

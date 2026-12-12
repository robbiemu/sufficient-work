# Independent review of the integer halfspace index

**Verdict.** I support the geometric result in [the proof](../../proof.md#a-paid-halfspace-query), SHA-256 `39517db063308e6bad58977c816927baf8311d1eb38080e87b0c5b3365f70004`. Under the stated random-access bit model, a checked index returns the exact count and signed integer value sum for every inclusive dot-product threshold of polylogarithmic bit length. I checked the worst-case query exponent, storage, writer randomness and expected amortized append work.

For [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md), this pays for the metadata needed to replace whole groups of original rows by aggregates. The [score and rounding argument](../../proof.md#replacing-score-enumeration-with-range-sums) has the separate job of bounding error against dense attention. This index returns no sample hits. Its counts alone give no guarantee about missing Horvitz–Thompson weight in [Li’s Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9).

## Why the partition holds

After dropping constant coordinates, the last coordinate of \((2Q,2T-1)\) is odd. Dividing by a positive infinity norm preserves strict signs, even for \(Q=0\) and equality in the original predicate. The writer samples positions with multiplicity. Fix two lists of defining labels before revealing the sample. At most \(2D\) draws determine their intersections. If the resulting pair has more than \(\epsilon m\) strict crossers, the independent remaining draws miss those rows with probability at most \((1-\epsilon)^{s-2D}\). Invalid intersections cause no event. Repeated indices, coincident planes and vertices with many defining sets are covered by the same union over labels. For \(s=2^{27}\), \(D\le129\), the rejection bound is below \(2^{7224}e^{-8000}<1/2\). The writer checks the pair condition on every accepted sample, making the guarantee uniform over future queries.

At an extreme point of the closed sample cell the active normals span the ambient space. Otherwise a small perturbation along their common null direction works in both directions. The vertex list therefore contains every extreme point needed for the convex combination. Restricting the witness to the **same closed cell** is essential. The chosen vertices have no sampled strict separation. A signature with only nonnegative entries on these vertices gives strict positivity at the query, since zero there is impossible. The analogous negative rule excludes a whole class. Mixed signatures can account for at most \(\binom{D+1}{2}\epsilon m=m/2\) rows by the pair check. This counts rows, including duplicates, before any recursion.

## Resource check

The arrangement bound counts ternary signs including the lower-dimensional faces. A relatively open sign class meeting a new zero plane either lies in it or has points on both sides. Each split contributes two more classes and induces a distinct old sign pattern on that plane. Thus \(F(v,d)\le F(v-1,d)+2F(v-1,d-1)\), with both bases one. The closed form gives \(F(v,d)\le(1+2v)^d\). Splitting oversized classes by index at most doubles this count. Since \(v<2^{3612}\), \(\log_2 B<1+128\cdot3614<463000\). At \(\alpha=1-1/500000\) the log base two of the recursion factor is less than \((463000-499999)/500000<0\). This leaves room for all local work in the induction.

The paid operations include the coordinate mask and common values, sample planes, vertices, feasibility checks, every child descriptor and sum, addressed leaves and the forest directory. A fixed-order determinant with \(b\)-bit entries is a sum of a fixed number of products, so its bit length is \(O_D(b+1)\). Clearing denominators in a constant-size system has the same bound up to dimension factors. This covers a polylogarithmic query length even when the original key words are fixed. Counts, addresses and signed BF16 sums need \(O(1+\log n)\) bits. Hence the number of aligned 128 B lines and total bit work are each \(O(n^\alpha\operatorname{polylog}(n+1))\), even charging repeated visits. The static trees have linear node count because all nonleaves have at least two children. Their depths are logarithmic by the mandatory size split.

I checked the finite retry cap separately. Each slot fails with probability at most \(1/(2s)\). Conditional on every slot completing, the \(s\) draws are independent and uniform. Each fresh round succeeds with probability at least \(1/4\), so after the stated cap the fallback probability is at most \(m^{-(s+1)}\). Streaming the \(m^s\) tuples costs at most \(O(m^{s+1}\operatorname{polylog}(n+1))\) including the pair tests. Its expectation fits the node bound. The polylogarithmic amortized append cost follows by summing over disjoint blocks at each depth and over binary carry scales. A single carry may rebuild the prefix. Large dimension constants preclude any inference about a finite-length speed or traffic win.

## Boundary cases and replay

I wrote [geometry.py](geometry.py) independently using exact rational arithmetic. The test restricts vertices further to one cube face containing the normalized query. On that face a convex combination of at most \(D\) points suffices, and affine independence implies linear independence since one coordinate is fixed to \(+1\) or \(-1\). Row IDs let the test compare the full recovered set with a direct scan.

* With keys \((-1,-1,0,1,1,1)\), sampled support \(\{-1,1\}\), \(Q=1,T=0\), the two compatible vertices \((1,-1),(1,1)\) have weights \(3/4,1/4\). Three rows qualify immediately. The one unresolved zero qualifies at equality, giving four. Replacing one positive by another zero forces sample rejection. With six zero keys the same containing pair straddles all six rows and fails the cell test. The test exercises the geometry directly even though the constant-key shortcut would suffice.
* For a two-level test take seven keys \((-5,3)\), then \((2,3),(3,3),(4,3)\), then eight copies of \((5,3)\). Use \(Q=(1,1)\), \(T=6\), and sample both endpoints at the root. The three interior rows share a mixed signature. Passing the original query to the child gives ten hits and signed sums \((135,-5,0)\) in integer units, including cancellation of extreme BF16 values. Passing the already reduced threshold and subtracting the constant again gives eleven hits. This tests why coordinate removal must start from the original predicate at each node.

The one-dimensional suite exhausts multiplicities from zero to two on the integers from \(-2\) through \(2\), every nonempty sample support, and every \(Q,T\) in that range. The two-dimensional suite uses three sample supports including collinear keys, four copies of each sampled key and one or two additional rows. The exhaustive and small-suite counts below exclude the separate boundary fixtures.

| Dimension | Accepted configurations | Rejected | Queries matching direct scan | Queries requiring refinement |
| --- | ---: | ---: | ---: | ---: |
| 1 | 442 | 2,440 | 11,050 | 1,598 |
| 2 | 35 | 19 | 1,575 | 175 |

Run from the repository root with assertions enabled. I used CPython 3.9.6 and the standard library. The script SHA-256 is `20a55d6ed07185afb543028394b981c25c4eea3666ca6ab1d548249b3504173d`.

```sh
rtk proxy timeout -k 5 30 python3 -B artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/review/geometry/geometry.py
```

The tests exercise individual partitions and the two-level fixture. The high-dimensional claim and the Las Vegas writer bound rest on the proof. I did not benchmark this construction or test a production FP32 implementation.

## Scope in fixed dimension

The range exponent is independent of integer precision within the polylogarithmic bit model. This distinction matters because fixed BF16 alone permits grouping by at most \(65279^{128}\) numerical key tuples, counting both zero encodings once. Such a bound is constant in the cache length and loses its force as precision grows. Classical [partition trees](https://experts.illinois.edu/en/publications/optimal-partition-trees-2/) and [hyperplane cuttings](https://www.cs.princeton.edu/research/techreps/39) give background. The verification here uses the explicit sample, acceptance and arithmetic arguments above.

# Independent review of the shared coarse correction

**Supports the finite result.** I checked [the note](../../shared/theory/side-index.md) at SHA-256 `288bcdfc50a348ac6d318618653d3d7bc30deba6d406885442950fcb473bbbd2`, the [solver](../../shared/theory/check_side_index.py) and its [saved output](../../shared/theory/check_side_index.txt). [Input digests](inputs.sha256) also pin the two project criteria. This is an OpenAI Codex agent review using Python 3.11.15 and its standard library.

## Claim and proof

Take a nonempty finite set of states with the same base information, a nonempty list of $q$ legal levels in increasing scalar order and a capacity $1\le M\le q$. Install one sublist before seeing the state. The encoder sees both requests and chooses a single reconstruction for both products. Loss limits apply to each state, with expectation over the encoder's choice in the randomized case. Private request words are fixed. A selector that could change the installed table with the state would change the problem.

* For a deterministic choice the two passing sets intersect in one interval or the empty set. For a random choice every nonnegative weighted average of the excess losses must pass somewhere in the sublist. Conversely, the convex hull of the sublist's loss pairs plus the nonnegative quadrant is closed. Strict separation of a missing budget pair requires a nonnegative normal because both positive coordinate rays lie in its recession cone. Normalizing that normal yields a missed test. This proves sufficiency state by state.
* The squared residual along a common affine correction is convex in the scalar level, even with a negative step or missing levels. Each weighted test selects consecutive positions. With $q$ affine functions of the price, at most $q$ isolated zeros, two endpoints and the intervening midpoints give at most $2q+3$ tests. An identically zero function always passes. Equality passes at simultaneous zeros and endpoints. Choosing the least right endpoint hits every interval starting at or before it. The surviving intervals lie strictly to its right. Thus the selected witness intervals are disjoint and force exactly the number of entries constructed, including when two witnesses concern one state.
* With one probability sum and one second-loss inequality a state optimum has a vertex with at most two positive masses. Strict straddling suffices for pairs since endpoint ties admit pure choices. Taking the worst state of a feasible sublist preserves membership in the finite candidate list. Feasibility is monotone in the first budget. Failure at the immediately lower candidate therefore certifies optimality. For a varying second budget each candidate is affine on its domain. Endpoints and isolated crossings suffice, with coincident portions tied throughout.

The stochastic test's stated arithmetic bound follows by evaluating $O(q)$ tests against $q$ entries per state and sorting the resulting intervals. The script searches candidates first and runs the second-only test on failure. A second-only witness uses `None` for the price and can be read as price one. The work bound excludes product construction and bit complexity. No execution speed was measured.

## Checks and limits

At $B=2$ the second task forces levels 2 and 4. With only these levels the second state's mass on level 2 is at most $1/8$, giving first loss at least 14, achieved by equality. Pure choices require 16. With level 3 available the second state's four pairs all satisfy $f+3s\ge16$. Equal mass on 3 and 4 attains 10. This remains optimal with four entries. For $M=1,2,3,4$ the example sends $1,2,3,3$ weight bits respectively, plus two private bits and any paid metadata. A direct installed table uses $2,4,6,8$ bits respectively given the public list and size. This is an achievable storage convention. The packing lower bound counts entries.

The curve optimizes a table for each specified budget. With $M=1$, at $B=4$ only level 3 works, while at $B=16$ level 2 uniquely minimizes worst first loss. A simultaneous guarantee using one unchanged table across budgets would require a different argument. Post-clipping gives the stated hole $0,4,0$. Outside the convex setting, separate consecutive task sublevels can leave a hole in the weighted test. The pairs $(0,4),(4,4),(4,0)$ pass only at the first and last positions at equal weights and budgets $(2,2)$.

The [replay](check.py) reruns the producer's 938 comparisons and matches the saved transcript byte for byte. For 274 further checks across capacities, budgets and modes it enumerates every nonempty sublist. For each feasible randomized state it maximizes $\min_j[f_j+\lambda(s_j-B)]$ over $\lambda\ge0$ by checking zero and line crossings. This is the dual of the one-budget problem. Feasibility makes the final slope nonpositive. The check compares optima and minimum table sizes, verifies the selected probabilities and checks predecessor and infeasibility witnesses. It covers signed nearest-even ties, sparse levels, constant losses, a singleton, price ties and both kinds of holes. See [stdout](check.txt).

The result supplies one restricted example for the [GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The full criterion remains open. The [C4 criterion](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md) concerns optimization over inner transforms. Here the decoder and requests are fixed. This review covers neither the separate lossless W4 format nor measured calibration outcomes.

## Replay from the project root

```sh
r=artifacts/tc-overnight/reviews/side-index
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```

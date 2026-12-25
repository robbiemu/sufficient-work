# A separate test for agreement across the whole order

Use the same two fixed total orders and independent stratified probe design as in `pilot_rank.md`. Score ties use the fixed ID priority. In [LESSER §6](https://arxiv.org/html/2610.03702v1#S6) the ranking and the update are separate targets. Within ranking, this test addresses Kendall τ over all N candidates. Recall of a particular top set and exact permutation recovery have other tests.

## The test for N=64

Choose ten of the head's first 16 rows and 22 of the other 48 uniformly, independently and without replacement in each group. Query only their full keys. Count discordant pairs within the sampled insiders, within the sampled outsiders, and between the two groups. Denote these counts by X,Y,Z respectively. Assure τ ≥ 1/2 if

    646 X + 905 Y + 764 Z ≤ 26000.

Otherwise abstain and fall back. In particular, at most 28 sampled inversions suffice. This criterion may also pass with more. No extra gradient probes are needed when sharing the same pilot with the recall test. Standalone counts are 32 full candidate probes on success and 64 on fallback with probe reuse, plus the head stage, the full validation direction and the comparison work. The two tests each have an individual risk guarantee. Issuing two separate answers does not provide the same simultaneous risk level without further adjustment.

For every fixed pair of orders with τ < 1/2, the probability of a wrong assurance over the pilot draw is at most 76660287934256023/1547629071667158480 < 0.04954. This is a sufficient bound. It does not guarantee an error fraction among assurances or a particular coverage.

## An upper bound on subgraphs with few inversions

Make a graph whose edges are pairs on which the orders disagree. With m edges the total-order Kendall coefficient is 1−2m/C(N,2). The bad case has at least 505 edges for N=64. For a set U write e(U) for its induced edge count.

Let B(i,m,j,r) bound the sum over j-subsets U of max(0,r−e(U)) in any graph on i vertices with m edges. Deleting edges can only increase this sum. The following integer recursion therefore gives an upper bound for all bad graphs by setting m=505. It is valid more generally and requires no permutation assumption.

For nonpositive r take zero. For m=0 or j<2 take C(i,j) r for positive r. For j=i take max(0,r−m). Otherwise take the larger of the feasible expressions

    B(i−1,m,j,r) + B(i−1,m,j−1,r)                   when m ≤ C(i−1,2)
    B(i−1,m−i+1,j,r) + B(i−1,m−i+1,j−1,r−j+1)       when m ≥ i−1.

**Proof.** Use a graph shift, a standard method in extremal graph theory [as in the discussion of compression in Zhao, Remark 5.1.6](https://ocw.mit.edu/courses/18-225-graph-theory-and-additive-combinatorics-fall-2023/mit18_225_f23_lec17-18.pdf#page=6). For two vertices a<b, move every edge bx to ax when x differs from a,b and ax is absent. For j-subsets containing both or neither of a,b the induced count is unchanged. Pair the subsets containing exactly one, keeping the other j−1 vertices fixed. Their edge counts have unchanged sum, with the larger now at least as large, since the two neighbor lists outside a,b have become their union and intersection. Convexity of max(0,r−z) in z proves the paired contribution cannot decrease.

A nontrivial shift decreases the sum of edge endpoint indices, so shifting terminates. In the final graph the last vertex is isolated or the first is universal. Indeed any edge at the last vertex forces an edge joining first to last, which forces an edge from first to every other vertex. Remove the isolated or universal vertex and separate subsets by whether they contained it. Inclusion adds zero or j−1 edges, respectively, giving the recursion. The two recursive upper bounds in a sum can use different maximizing graphs, which is why the bound is only sufficient.

For j=29 and r=40 the recursion gives B(64,505,29,40) = 613282303474048184. Its tabulation through a radius R, edge count m, sample size j and population i costs at most O(i m j R) integer operations with O(m j R) rolling storage for positive parameters. The constants for the stated decision can be precomputed once.

## Relating the uniform bound to stratified probes

A uniformly drawn 29-subset fits inside a 10+22 pilot when it contains h insiders for 7≤h≤10. There are

    W = ∑ₕ C(16,h) C(48,29−h) = 884359469524090560

such subsets. From the pilot, draw h with weights C(16,h) C(48,29−h) / W, then uniformly subsample h insiders and 29−h outsiders. Marginally this yields precisely a uniform fitting subset U. This subsampling is for the proof only.

Given the pilot, the conditional mean of e(U) is

    D = (28516/44205) X + (56002/61887) Y + (11248/14735) Z.

The coefficients are the weighted averages of C(h,2)/C(10,2), C(29−h,2)/C(22,2) and h(29−h)/(10·22). Each is bounded above by its corresponding integer coefficient in the test divided by 1000. A pass therefore implies D ≤ 26. By convexity the conditional mean of max(0,40−e(U)) on such a pilot is at least 14. On any bad panel the unconditional mean is at most B(64,505,29,40)/W, since the fitting subsets contribute at most the sum over all 29-subsets. Thus the probability of a pass is at most B/(14W), as claimed. Dependencies among pair indicators require no approximation.

## A passing bad panel and a stricter target

Give candidates zero-based IDs in head order. In the full ranking put 63 through 56 first in descending order, followed by 0 through 25, then 55, then 26 through 54 in ascending order. This order has 505 inversions. Any sample including one of 56 through 63 has Y≥21 and Z≥10, so fails. All other samples have X=Z=0 and Y≤21 and pass. The wrong assurance probability is C(40,22)/C(48,22) = 6175/1491498.

An exact-permutation test that passes if and only if the pilot agrees perfectly has sharp worst bad pass probability one minus the smallest pair inclusion probability, provided an adjacent head pair attains that minimum. Any inversion is detected when its two endpoints are sampled. Swapping just an adjacent pair witnesses equality. Here the minimum is 22·21/(48·47), attained within the outsider group, so the worst bad pass probability exceeds 79%. This distinguishes a quantitative Kendall target from exact permutation agreement.

Run `python3 -B pilot_kendall.py` and compare stdout against `pilot_kendall.txt`. It checks the recursion for every graph on five labeled vertices, all subsets and seven hinge radii. It reproduces the constants and the boundary example with integer and rational arithmetic. No model outcomes enter the construction.

# An obstruction to sampling a short interval list for each row type

Consider the [known binary column tree](hidden.md) with [root labels](tree.md). This tests one possible shortcut to constructing [sparse probe lists](tree_sparse.md). The restriction is on the set of intervals reached, with no limit on adaptivity.

Let n, M, D be powers of two with M≥8 and D≥1. Put G=4D² and q=n/(MG), and assume

    q > M log(4n).

Use scalar sign access to a matrix in T_n with a specified all-positive first row. The column tree is fixed and known. Partition the columns into M consecutive intervals of length Gq at one depth of this tree. Give the algorithm all the root anchors and fingerprints of tree.md for free. On the inputs below all root anchors are positive and the fingerprint of physical row x is the binary representation of x, read low bit first. The algorithm also knows a fixed zero-one bank of one row before making any choices.

After this initial information the deterministic algorithm assigns each physical row one of at most D types. It may choose types arbitrarily. From then on, all the rows in each type together may visit at most L≤M/16 intervals, apart from the free initial information. The lists may differ across types and be chosen adaptively. Within the visited intervals allow unlimited probes on the rows of that type, even reading the entire rectangles for free.

**Claim.** This model cannot guarantee H1. Moreover, two matrices agreeing on the actual transcript may have Hamming distance at least n²/8. In particular an attempted deterministic sparsification based on these lists cannot force small diameter. For M=D and n=M^5 the size hypothesis holds for sufficiently large M. Taking the type of each row to be an arbitrary fixed offset in M positions includes all schemes visiting an adaptively chosen common list of L shifts translated by that offset. The result also allows unrelated lists for the types. Assigning a new type after inspecting some noninitial entries lies outside the model.

## The matrices

Index physical rows by (u,e) with 0≤u<n/2 and e=0,1 the high bit. Let W_s denote the order-s Walsh sign matrix. The left half is W_{n/2}[u,:]. The right half is (−1)^e times row π(u) of a matrix R constructed below, where π is an arbitrary permutation taking zero to zero. Permuting the rows of R is an allowed decoration of the right child.

Index rows of R by (b,g,a) with ranges M/2, G, q. Right-half columns have local labels (c,j,v) in lexicographic order with ranges M/2, q, G, so c names a whole interval. Use

    R[(b,g,a),(c,j,v)] = W_{M/2}[b,c] W_q[a,j] W_G[g,v] ε_{c,g,j}.

The signs are free except ε_{c,0,j}=+1 and ε_{0,g,0}=+1. This lies in T_{n/2}. The outer Walsh factors split the high bits of c and then j and the innermost factor at (c,j) is a row-signed W_G. Splitting each outer Walsh factor one bit at a time gives the prescribed tree. The first column of R and row zero of R are all positive. The root first row is therefore all positive. All local powers of two below n/2 are in the left Walsh half. The one remaining root fingerprint coordinate is the first right column, which gives exactly the high bit e. None of these initial replies depends on π or the free signs.

The bank x activates exactly the right-half positions (c,j,0) with c≠0. Thus ‖x‖₂²=(M/2−1)q. This choice is fixed before the assignment of types.

## Assigning the row permutation

After receiving the type assignment, group the n/2 values of u by the ordered pair of types of (u,0) and (u,1). There are at most D² types of pairs. A fixed group g in R has size (M/2)q=n/(2G) in these u units. Split each pair type into as many whole groups of this size as possible. The total remainders occupy at most D² groups. This produces at least G−D² homogeneous groups. Assign them together with the remainders to the g labels, sending the group containing u=0 to g=0 and that u to (0,0,0). Fill b,a bijectively within each group. This fixes π. At least G−D²−1≥G/2 homogeneous groups have g≠0.

Use all positive ε to answer every later probe. For each homogeneous g≠0 the two row types represented there can jointly reach at most 2L intervals. At least M/2−1−2L≥M/4 right-half intervals c≠0 therefore have no probe at all on that group. Their signs ε_{c,g,j} remain completely free. The choices of later addresses are unchanged if those signs are now altered, by determinism.

## Two consequences

Flipping every free sign in all these untouched group-interval pairs changes at least (G/2)(M/4) disjoint rectangles of size (n/G) by (n/M), for a total of at least n²/8 changed cells. All matrices in the comparison belong to the same promised family.

For signing, choose just one untouched pair and a target physical row in that group. Each ε_{c,g,j} there controls exactly one active term at that row. After the algorithm returns its mask, align the q terms with the sign of the remaining active sum, breaking a zero tie arbitrarily. Their combined magnitude forces an unnormalized peak at least q. Since q>M log(4n),

    q² > (M−2) q log(4n) = 2 log(4n) ‖x‖₂².

This violates H1. The diameter assertion and the signing failure can use different alterations of the same initial transcript.

The limitation is on preassigning few row types and retaining short interval lists per type. General scalar probing allows a distinct list per row or refinement of the types after observing entries. No lower bound for that general model follows.

Run `python3 -B artifacts/kh-sprint-2026-12-19/h1/tree_sparse_check.py`. At n=512 the fixture checks only the diameter, with 83,968 different entries. The n=65,536 case meets the size hypothesis and forces a signed sum of magnitude 256.

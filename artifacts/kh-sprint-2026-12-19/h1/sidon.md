# What a successful sign mask forces on a Walsh transcript

Let G be the binary K-space of order d. Assume scalar sign-table access to a Hadamard whose dephased negative-entry matrix has binary rank at most K+1, and count all setup and adaptive probes. One explicit bank of one row forces a constant fraction of all paired quotient cells to be probed simultaneously for every row direction of size between 72 λ² and √d, where λ=√(2 ln(4d)). This gives a uniform reduction from selection to hitting every paired flat when the probes on this one transcript have an efficiently available cover by polynomially many affine flats of size at most d poly(K). No affine cover is needed for the density statement itself.

## A fixed test bank

Set b=⌊K/2⌋, T=2^b and use x=1_S where S consists of (z,z³) for z in the field of T elements in binary coordinates, padding the last bit by zero for odd K. Take K≥2, with smaller orders handled directly. Distinct unordered pairs of distinct elements of S have distinct binary sums. Indeed z+w=u≠0 and z³+w³=v imply zw=(v+u³)/u, fixing the unordered pair as the roots of a monic quadratic. See also [Jukna, cubic parabola](https://web.vu.lt/mif/s.jukna/boolean/minkowski.html). Enumerating degree-b monic binary polynomials and testing potential factors of degree at most b/2 costs 2^(3b/2) poly(K) at most. Building the bank and answering Walsh probes costs d poly(K) for the bank and poly(K) per probe.

Answer an algorithm with W[t,y]=(−1)^(t·y). Let P consist of all probes and add the two coordinate axes to preserve dephasing even if it is required on input. For any U≤G put h=|U|, V=U^⊥, a=d/h. The paired cells are all R×D for R∈G/U, D∈G/V. There are d cells, each of size d. Let p be the number met by P. For every successful output mask s and every U with h≤T,

    √(p/d) ≥ T/√((T+6a)h) − λ/√h
            ≥ 1/(3√2) − λ/√h.                                (1)

In particular if h≥72λ², then p≥d/72. The axes add at most h+a cells. With no dephasing requirement one may omit them throughout.

For fixed R choose t∈R and put X_RD=Σ_(y∈D∩S) s_y W[t,y]. Its absolute value is independent of the choice, since a row shift in U is constant on each D. Any subset of missed cells in a single R can be negated. For rows on opposite sides of R each changed column coset contributes zero to their inner product, since their difference lies outside U. Other row pairs retain their products. The change in bits has rank at most one, and preserving the axes keeps the table dephased. All changed tables therefore meet the rank promise. Every probe stays fixed, so an adaptive deterministic algorithm returns the same mask. Aligning the missed terms with the sum of the retained terms gives the necessary condition

    Σ_(missed D at R) |X_RD| ≤ λ√T.

For R containing zero the sum on the left is empty when axes were added. More exactly, for a fixed target t the maximum absolute row sum attainable by these switches is the displayed left side plus the absolute sum of the retained terms.

Let t_D=|S∩D|. Distinct pair sums within column cosets lie in V minus zero and never repeat. Hence Σ_D t_D²≤T+2(a−1). The second and fourth powers may be averaged over t∈G because their values are constant on row cosets. Character cancellation leaves just equal pairs in the second moment. In the fourth, no four distinct elements of S sum to zero. The surviving ordered repeated pairs contribute 3t_D²−2t_D for every mask. Thus

    Σ X²=aT,      Σ X⁴=a Σ_D(3t_D²−2t_D)≤a(T+6a).

Hölder gives Σ|X|≥(aT)^(3/2)/√(a(T+6a)). Cauchy bounds the p hit terms by √(p a T), and the missed terms together cost at most a λ√T. Dividing by √(d a T) gives (1), using T≤a and T²≥d/2. The second inequality uses the conservative upper bound T+6a≤9a.

The key difference from an average over directions is that (1) holds at *every* direction, for *any* choice of s after observing the transcript. It builds on the fourth moment and switching in artifacts/kh-sprint-2026-12-19/h1/{majority,robust,probes}.md.

## When density buys complete hitting

Suppose a deterministic rank-promised selector runs in d poly(K) time for m=1. Suppose also that on the specific test above its probe addresses have a cover, listable in d poly(K) time, by M=poly(K) affine binary flats in G×G, each of size ≤d poly(K). Include the two axes in that count. Full linear graphs with arbitrary translations are examples. No claim about other transcripts or the other banks is required.

Run the selector on the Walsh oracle and test bank. For each U let π_U be projection onto the K-dimensional quotient (G/U)×(G/U^⊥). When 72λ²≤h≤T, some covering flat maps to at least d/(72M) labels by (1), so this affine image has codimension at most log₂(72M). For h<72λ² the row axis G×{0} has image of codimension log₂ h. Put L=⌈log₂(72 max{M,λ²})⌉=O(log K). Each U with h≤T therefore has at least one image of deficiency at most L.

Use a list Z in 2K bits hitting every affine system of codimension at most L. Take q a power of two exceeding (2K−1)2^L, with q=poly(K), and list

    Z={ (⟨u,v^j⟩)_(0≤j<2K) : u,v∈F_q }

where brackets denote the binary dot product in a fixed basis. This is the [Alon–Goldreich–Håstad–Peralta powering construction](https://www.wisdom.weizmann.ac.il/~oded/p_aghp.html). For a system of ℓ≤L independent rows, regard each nonzero combination as coefficients of a polynomial of degree at most 2K−1. At most (2^ℓ−1)(2K−1) choices of v are roots of at least one polynomial. At a remaining v the ℓ evaluated rows are binary independent, and varying u reaches all right sides. Field setup by trial division and the q² terms cost poly(K).

Enumerate each covering flat translated by every element of Z. Given any target quotient point and the good covering flat, the set of successful translations is itself a nonempty affine flat of codimension at most L in G×G, so the enumeration hits it. Add the transpose of the entire list. This handles h>T by applying the result to U^⊥, whose size is then at most T even for odd K. Total charged work is d poly(K). Equivalently one may keep a polynomial-size list of affine generating descriptions. Enlarging smaller flats and splitting larger ones into parallel K-flats costs only a polynomial factor.

This reduction converts the assumed selector into a deterministic near-linear construction hitting **all** paired flats. Conversely, that list suffices for the last pivot in probes.md. The reduction does not prove that arbitrary near-linear selectors admit such covers. A positive density subset of the quotient alone can avoid any particular poly(K) translations of a single specified point. Nor does this prove a lower bound against arbitrary adaptive probes.

## Example and replay

At K=12 take F_64 with polynomial X⁶+X+1. Put the input graph coordinate in the low six bits and take U varying in those bits. Every column coset contains exactly one active coordinate. Even for one fixed R, any successful transcript must meet at least 64−⌊√(128 ln(16384))⌋=29 of its 64 cells. Probe the axes and all pairs ((i,j),(j,i)) in high/low bit notation. On R of high label one, only the cells with low column labels zero and one are hit. Use signs (−1)^(z₀z₁+z₂z₃+z₄z₅) on the support. The Walsh peak is 32. Negating 27 missed cells aligns the remaining 62 terms to give peak 62 against a threshold between 35 and 36.

Run python3 -B sidon_check.py. The replay checks all masks on the support and all U with h≤T at K=4 and 5, the order-4096 example, and the powering repair on every one- or two-dimensional row space in six bits. The checks address the combinatorial identities and example. The general reduction is the proof above.

    moments 4 816
    moments 5 2992
    failure 4096 baseline 32 target 35.2437 peak 62 flips 27 min_hits_per_R 29
    repair 714

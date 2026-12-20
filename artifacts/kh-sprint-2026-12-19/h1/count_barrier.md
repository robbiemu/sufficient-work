# Why iterating the tuple bound alone cannot save the last log log

The two numerical local bounds used in [local_tree.md](local_tree.md) allow a binary family whose deterministic worst-case adaptive identification cost is Ω(nL). This family is not required to consist of Hadamards, so the example does not rule out improvements using orthogonality. It also says nothing about a selector leaving the input unidentified.

Keep D=d², g=log(3d), n=D/g, L=1+log g, f(u)=u log(e/u). Take p=g^(−1/2), m=floor(pD), x=n f(p), and M=ceil(exp(x)). Independently choose M uniform m-subsets of D cells. Each gives the binary table with minus signs exactly on that set. Include the all-plus table.

With probability tending to one, all distinct labelled draws and the all-plus table have pairwise distances ≥m. Indeed, conditional on one m-subset, a second intersecting it in ≥m/2 places contains some specified ceil(m/2)-subset thereof. A union bound gives probability ≤2^m p^(m/2). This defeats the M² pairs since x=o(m log(1/p)). Consequently every ball of fractional radius t<m/(2D) contains at most one table. At t≥m/(2D) its log count is ≤log(M+1)=O(x)=O(n f(t)). Also x=o(D p²), so for t≥m/(2D) the stronger bound O(D t²) holds. In particular all the numerical local count hypotheses on the ball counts hold, as does minimum distance ≥d. Even the separate known-pattern cofactor bound holds, since when r=td≤K the factor log²(2K/r) is bounded below by a positive constant.

Take q=floor(n log(e/p)/16). A given set Q of q queries misses a single random support with probability

    choose(D−q,m) / choose(D,m) ≥ (1−2q/D)^m ≥ exp(−4pq) ≥ exp(−x/4)

for large d. Thus the probability Q meets all M supports is ≤exp(−exp(3x/4)). A union bound over at most 2^D sets proves that with probability tending to one, no q queries meet all supports. There exists a family satisfying both conclusions. A deterministic adaptive strategy run on the all-plus table must meet all those supports, since an unhit alternative gives exactly the same answers along that path. It needs >q=Ω(nL) probes.

A stronger unrestricted raw Hadamard identification upper bound therefore needs an additional structural or counting input beyond these numerical bounds, even if one applies them at arbitrary surviving nodes and to known patterns. A stronger sign selection argument could also avoid identification.

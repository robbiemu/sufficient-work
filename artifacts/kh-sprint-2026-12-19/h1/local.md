# Near completions of an arbitrary sign Hadamard

This preliminary encoding explains the use of a sampled difference. Stronger bounds follow by [inversion](inverse.md) and [cofactors](cofactors.md), which remove the sampled cross. The count here is unnecessary for those arguments.

Let A be any fixed d×d sign Hadamard. For K≥1 there are at most exp(O(K⁴ log²(2d))) sign Hadamards at Hamming distance at most Kd from A. As a consequence there is a set of O(K³ d log²(2d)) entry probes that distinguishes A from all those other completions. This statement is relative to A. It does not give a fast procedure for constructing this set from a short transcript on an unknown matrix.

## Exact identities and encoding

For another sign Hadamard B, put D=(A−B)/2 and k=|supp D|/d>0. Orthogonality gives

  D=−B Dᵀ A/d=−A Dᵀ B/d.

In fact B(Aᵀ−Bᵀ)A=d(B−A) and A(Aᵀ−Bᵀ)B=d(B−A). The first identity implies |D_ij|≤k, so k≥1. The minimum-distance result is known as the lower bound on the size of a real Hadamard trade, see [Crnković, Egan and Švob, Theorem 6.1](https://arxiv.org/html/2511.07020v2#S6) and references there.

Draw h=ceil(128 K² log(8d²)) independent ordered pairs (p_l,q_l), uniformly from supp D. For each i,j the two empirical expressions

  −(k/h) Σ_l B_{i,q_l} D_{p_l,q_l} A_{p_l,j},
  −(k/h) Σ_l A_{i,q_l} D_{p_l,q_l} B_{p_l,j}

have expectation D_ij. Each is an average of independent numbers in [−k,k]. The probability of absolute deviation at least 1/4 is ≤2 exp(−h/(32k²)) by Hoeffding. Thus there is a choice making both estimates accurate to <1/4 everywhere by a union bound over 2d² outputs.

Encode the integer kd, the h pairs in order, and all h² entries B_{p_l,q_{l'}}. Reconstruction uses only A and this data. Since the pairs lie in the difference support, D_{p_l,q_l}=A_{p_l,q_l}. First apply the second expression for every i and each j in the sampled columns. All needed B entries are in the encoded cross. Round to the unique nearest integer to recover D on these columns, hence recover B there. Then use the first expression for every i,j and round to recover the rest of D. Counting descriptions gives at most

  1+d² d^{2h} 2^{h²}

matrices in the ball, including A. This proves the bound.

## Probe consequence and limits

For a shell kd∈(ud/2,ud] with u≥1, each uniform probe detects a specified change in that shell with probability at least u/(2d). The logarithm of the shell size is O(u⁴ log²(2d)). A union bound shows that O(d u³ log²(2d)) probes suffice to rule out the entire shell simultaneously, with a probe set depending on A. Summing dyadic shells u=1,2,4,... up to the first power of two at least K proves the stated bound, capped at the full scan of d² entries.

There is also a deterministic adaptive query tree for any promised class of sign Hadamards inside one ball of radius Kd, with O(d K³ log²(2d)) probes and unrestricted computation. While more than one candidate remains, choose a cell with the largest smaller-side fraction p among the two signs. For two independent uniform remaining candidates, expected Hamming distance is at most 2pd². Hence at least half of all candidates lie in some ball of radius 4pd² around one candidate, by averaging and Markov. If there are at least four candidates, the local bound yields log N=O((pd)⁴ log²(2d)), where N is the current count and pd≥1/4 by the minimum distance. A query reduces log N by at least p. In a phase where log N lies between y/2 and y this gives O(d log^{1/2}(2d) y^{3/4}) probes. Summing the geometric series from log N_initial=O(K⁴ log²(2d)) down to a constant gives the claimed count. The final constant number of distinctions cost O(1) probes, since the candidate matrices can be compared for free in this decision-tree model.

In particular a lower bound conflict family lying entirely in one radius d polylog(d) ball cannot force polynomially superlinear adaptive probe complexity. A near-linear arithmetic algorithm and the unrestricted full family are left open.

# A supplied mark array and a newly generated tape have different costs

The exact sampler in this round generates a fresh joint law. It does not recover
the sample belonging to an independently supplied array of random marks. This
distinction has an elementary access lower bound and should be stated before
calling the sampler a replacement for a particular seeded implementation.
[Canonical sampler and its coupling](../canonical/proof.md)

Fix a flat pool of \(N\) keys, so every shifted weight is one. Choose
\(\tau=N/k>1\), for \(0<k<N\), and let \(p=k/N\). Before the query, an
external source independently places \(N\) iid uniforms \(U_i\) in separate
addressable cells. The desired set is
\(S=\{i:U_i\le p\}\), with expected size \(k\). A lookup at an address
reveals its mark, at unit cost. The cache index was prepared before these marks
were drawn, and has no information about them. Other algorithm randomness is
independent of this external array.

**Exact reporting.** Every algorithm that reports precisely \(S\) with
probability one must inspect all \(N\) cells, almost surely. Conditional on a
history that never inspected address \(i\), its membership is still an
independent Bernoulli variable with parameter \(p\in(0,1)\). Deciding to
include or omit that address without inspecting it has strictly positive error
probability. Integrating over all such terminal histories rules out a positive
probability of leaving even one address uninspected. Any work that reads these
fresh marks to build another index is part of this call's \(N\)-read cost.

**A missed-HT-mass bound.** Allow the candidate list \(C\) to contain false
positives. Let \(I\) be the inspected addresses and count both inspection and
output identities as work. For each address outside \(I\cup C\), the choice
to leave it there is made without revealing its independent membership. Its
expected missed HT contribution is
\(p\tau=1\). Therefore
\[
 \mathbb E\left[\sum_{i\in S\setminus C}\tau\right]
 \ge N-\mathbb E|I\cup C|.
\]
Since the pool mass is \(D_P=N\), the condition
\(\mathbb E[\text{missed HT mass}]\le\eta D_P\) forces
\(\mathbb E|I\cup C|\ge(1-\eta)N\). Reporting all identities without
looking at marks meets recall by paying linear output work. The inequality
also covers adaptive inspection and reporting based on everything already
revealed. Deferred decisions justify the conditional independence for each
untouched address. This is the missed-hit quantity in Li's Proposition 2.
[Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

For example, take four pool rows and \(p=1/4\). A reader that inspects in order
until its first hit and then returns that hit has expected inspection count
\(175/64\). Its expected missed HT mass is \(81/64\), attaining
\(4-175/64\). An algorithm allowed to generate a new iid subset instead can
sample geometric gaps directly and emit an expected one identity. The latter
has the correct distribution, but it generally disagrees with the separate
four input marks. [Exact finite check](fixed_tape.py)

This oracle result is deliberately narrow. It says nothing about the
computational complexity of a specified arithmetic hash, structured random
generator, or a mark index whose construction is already paid and reusable.
It does not prove a lower bound for inverting a particular hash seed. Li's
mathematical analysis uses fresh iid perturbations, while its implementation
uses finite hash-derived marks. The present sampler addresses the former
contract. Literal replay of that implementation requires a separate argument.
[Independent interface review](../review/canonical/review.md#what-reaches-lis-reader)

# Fully adaptive regularity testing at a public center

A negative answer to [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) would follow from a super-near-linear deterministic probe lower bound even for testing whether all raw row sums are the positive square root of the order. The [fixed-round examples](rounds.md) allow inexpensive adaptive solution on their layouts. Here the number of rounds is unrestricted.

**Results.** In scalar probes with all setup included and arbitrary computation between probes,

1. Near-linear cost of regularity testing at all powers of four is equivalent to near-linear cost of verifying **any specified** row-sum vector at every dyadic width. The same equivalence holds for maximum certificate size on the equality side. Both comparisons persist if the only required alternatives are single minimum-area rank-one switches changing the sums.
2. For all sufficiently large $N$ a power of four, regularity testing costs
$$
              \Omega(N\log^2 N/\log\log N)
$$
even on some regular executions. This transfers to the [fine coded test](rounds.md). Here we require rejection of general nonregular inputs. The proof of this bound does **not** restrict the alternatives to a single switch. See [the separate certificate argument](pairs.md) for that promise.

The second bound remains compatible with near-linear work. The first concerns **verification**. Verifying a supplied answer is different from finding an unknown answer.

## A lift to a single public target

Let $N=n^2$ with $n$ dyadic. Given a realizable target $y=C_*\mathbf1$, fix any realizing raw Hadamard $C_*$ of order $n$. With unlimited computation one can find it by enumeration, or reject an unrealizable target. On $n$ independent private tables $C_j$ form the following raw order-$N$ table, using indices modulo $n$.
$$
 B_i^\top[j,r]=C_*[i+j,r],\qquad
 D[(i,r),(j,s)]=B_i[r,j]\, C_j[i+j,s].
$$
First apply the $C_j$ with output labels shifted, then apply the $B_i$ across $j$. The stages are orthogonal up to scale and there is one path per entry. Each read needs exactly one private sign. The $i$-block of sums is $B_i ((C_j\mathbf1)_{i+j})_j$. Since $B_i^\top\mathbf1=(y_{i+j})_j$ and $B_iB_i^\top=nI$, the lifted sums equal $n\mathbf1$ exactly when **all** the private tests accept.

An $a$ by $b$ rank-one switch in one input lifts to an $na$ by $b$ switch. The multiplier $B_i[r,j]$ depends only on the lifted row once $j$ is fixed, so rank one is preserved. When $ab=n$ its lifted area is $N$. Changing sums in that input changes the result if all other inputs passed.

For the probe comparison, let $q_y$ be the optimal worst cost of verifying the target, only charging accepting inputs. This equals the optimum charging both outcomes. Truncate at the accepting bound, rejecting any longer execution. In the single-switch version require rejection only on the promised alternatives to **some** realizing center. For each private family remaining after some replies, a requested sign has an answer retaining an accepting input and reducing its optimal remaining accepting cost by at most one. This is the decision-tree recurrence, ignoring branches with no accepting inputs. Use it independently in each block. At acceptance each local transcript must exclude every required negative alternative, since one such table and accepting choices in all other blocks give a required negative at the lifted order. Thus a regularity tree uses at least $n q_y$ probes. Taking $y$ to be the regular vector gives the easy direction of the equivalence.

At a fixed table $C$ take $y=C\mathbf1$ and set all $C_j=C$. Each regularity certificate must project to a row-sum certificate in **each** private block, by varying just that block. The same argument works against switches of the given center. Thus the factor $n$ lower transfer holds separately for certificate size. No access to an actual hidden center is supplied to the unknown-input verifier.

## Choosing a target hard to verify

All logs here are binary. We use the [private permutation argument](../hs-transcripts/spine.md), including the layer entropy bounds (2)–(10) and the elementary count (12). We make a refinement for a transcript-determined accepting event. Merely applying its small-success corollary to one guessed output could lose the entire bound.

Let $T$ be the largest dyadic integer at most $n^{1/3}$, $W=n/T$. Use independent order-$T$ private cores $U_b$ from that argument. In each core there are $D_0=\lfloor(\log T)/2\rfloor$ layers of independent uniform permutations on lines of length $h=T/2^{D_0}$, each followed by a different binary Walsh step. Finish with Walsh on the moving label. The core is a sign Hadamard with a unique path for every entry. With fixed public signs $\sigma$ and raw Walsh $W_W$, use
$$
 C[(b,r),(s,a)]=U_b[r,s] W_W[b,a] \sigma[s,a].
$$
Here $b,a$ have width $W$ and $r,s$ width $T$. This is another two-stage sign Hadamard. Its raw sums give all core products on fixed inputs $f_{b,s}=\sum_a W_W[b,a]\sigma[s,a]$.

A core is bad if any entering layer has at least $T/16$ repeats, counting all occurrences beyond the first of each value within each line. For fixed permutations and independent uniform signs $\sigma$, at fixed $b$ the $f_{b,s}$ are independent and have maximum atom at most $2/\sqrt W\le2/T$. By (12) the probability of a bad core is at most
$$
      D_0\binom{T}{T/16}(2h/T)^{T/16}=o(1).
$$
Indeed the prefix is invertible, so the equations for distinct repeated positions equated to their unselected representatives have full row rank. Condition off pivot columns. Averaging fixes $\sigma$ for which the expected bad fraction over private permutations is $o(1)$. Independence across $b$ in the random choice of $\sigma$ is unnecessary.

There are at most $(n+1)^n$ sum vectors. Discarding those of mass less than $1/(2(n+1)^n)$ leaves mass at least $1/2$. Some remaining $y$ has conditional expected bad fraction $o(1)$. Fix a realizing $C_*$. Take $n$ independent copies $C_j$ with the same public signs and independent private permutations in the lift. The event
$$
 E=\{\forall j,\ C_j\mathbf1=y\}
$$
has $B=\log(1/\Pr(E))=O(N\log N)$, and conditional expected bad fraction $o(1)$. In total the $nW$ cores have $N$ coordinates.

## Conditioning on acceptance

Cap any deterministic solver at its worst cost $q$ on the regular inputs, rejecting longer executions. A probe now sees at most a single private core sign times a known sign. On $E$ the transcript determines every core product, since it is the appropriate part of $y$. Moreover the event $E$ **is exactly acceptance**. This second fact removes a term in the prior argument.

For clarity, in [the entropy calculation](../hs-transcripts/spine.md#cost-of-requiring-common-values), $F$ includes the transcript and permutations through a window of $s$ layers. The quantities $a_w$ in (4) are the conditional entropies of the intermediate outputs on window slices $w$, given the probe routes into those slices and the specified permutations. There the sum is bounded by
$$
            \mathbb E[-\log\Pr(E\mid F)] .
$$
The expectation uses the law conditioned on $E$, and the probability inside uses the original law. This bound is **zero** here, since on every accepting transcript $\Pr(E\mid F)=1$. Equivalently, any compatible completion of a tail still accepts, and hence gives the same final products. The layer information budget is still $q+B$, as conditioning changes the initial joint entropy.

Write $m=\log h$, $s=\lceil4\log D_0\rceil$, $r=2^s$. Equation (10), retaining the zero in place of the last $B/N$ from (4), gives
$$
 m-O(1)\le (1/16+o(1))m+
 O\left(s\log(2m)+\frac{s(q+B)}{N(D_0-s+1)}+\frac{mq}{rN}\right).
$$
The coefficient $1/16+o(1)$ uses the conditional expected repeat fraction, even allowing all coordinates of a bad core to repeat. Since $D_0,m=\Theta(\log N)$, the term with $B$ is only $O(\log\log N)$. The claimed lower bound on $q$ follows. The same argument on a single order-$n$ source gives the corresponding lower bound for verification at that chosen $y$.

For these disclosed layouts, [reverse-order reconstruction](../hs-transcripts/matched.md#how-much-is-still-unknown) in one batch of each private core gives $O(N\log^2 N)$ probes in total. A suitable sign of the lifted table can read any desired core entry. All layout and public sign information for this upper bound must be available. The existence proof for $y,\sigma$ makes no efficient uniform construction claim.

For a concrete check run `python3 -B artifacts/hs-flags/verification_check.py`. With order-four Walsh as target a single negated input column gives a full flipped column of the order-sixteen table. Exchanging two zero-sum rows gives an $8$ by $2$ switch while preserving regularity. The script tests exact Gram matrices of lifts through order 64. It does not test the asymptotic entropy calculation.

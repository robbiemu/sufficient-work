# Which pattern counts can detect inversion?

At order 8192 two [ambiguous seven-row classes](triples.md#one-adaptive-count-or-seven-fixed-counts) survive every triple and four-way count, then fail at five. They exchange two cycles. This differs from [reflecting within each cycle](reflections.md). The following calculation explains the distinction between odd and even moments.

## An identity on any one character class

Use the dephased prime Paley core with $q\equiv3\bmod4$ and $g(x)=\chi(x)-[x=0]$. Let $S$ consist of distinct nonzero row labels of one character $s=\pm1$. Let $c$ be a nonzero square. Compare each row $r\in S$ to $c/r$. Optionally append zero on both sides.

For nonempty $U\subseteq S$ let $\Delta(U)$ be the left minus right **signed** product sum over all columns on the indicated rows. These are the sums of products of $g$, with no absolute values. Use the same convention for $U\cup\{0\}$. The identities are
$$
 \Delta(U\cup\{0\})=s\Delta(U),\qquad
 \Delta(U)=2\sum_{j\in U}\prod_{r\in U}g(j-r)
             \quad\text{if }|U|\text{ is even}.
$$

Indeed match column $j\ne0$ with $c/j$ and zero to zero. For $j\ne0,r$,
$$
             g(c/j-c/r)=-s\chi(j)g(j-r).
$$
At $j=r$ both diagonal values are $-1$. The zero column agrees at every position. A difference can therefore occur only when $\chi(j)=s$, proving the first identity since the center row takes that same sign on both sides. At even degree the product can change only at a diagonal of $U$, where all but one of the factors change sign. This gives the second identity. Adding the center can never expose an inversion hidden from the full uncentered histogram.

**On the nonzero rows, four controls all even degrees.** If all fourth signed moments on $S$ agree, every even signed moment on $S$ agrees. The optional center is excluded from this implication. A fifth moment on $S$ that changes gives a sixth moment that changes on adjoining zero, by the first identity. To see this set $C_{jr}=\chi(j-r)$ for distinct indices in $S$. This skew sign matrix orients a tournament by $j\to r$ when $C_{jr}=1$. For even $U$, vanishing of
$$
               \sum_{j\in U}\prod_{r\in U\setminus\{j\}} C_{jr}
$$
is invariant under switching $C_{jr}$ to $\epsilon_j C_{jr}\epsilon_r$, since each summand gains the same product $\prod_{r\in U}\epsilon_r$.

Switch to make one vertex point to all the others. A directed triangle on the remaining vertices together with that vertex gives sum four. Thus equality of fourth moments rules out every such triangle. With no directed triangle the remaining orientation is transitive. In a transitive order the row products on any even subset alternate, so the sum vanishes. The cases with fewer than four vertices also follow directly. This proves the claim. Full histogram agreement is equivalent to agreement of all signed moments by expanding the indicator of each pattern. Consequently after checking degree four, only odd degrees on $S$ need testing. If $|S|=6$, the row sums are fixed and only degrees three and five remain.

## Exchanging two cycles

Suppose $q\equiv7\bmod24$ is prime. Take $h$ of order three and $H=\{1,h,h^2\}$. Label two cycles $A_i=sh^i$ and $B_i=sc h^{-i}$, indices modulo three, with $s=\pm1$, $c\ne0$ and $c\notin H$. Fix zero and exchange $A_i,B_i$ for all $i$. This is the inversion above when $c$ is square. The rows can only match by a single affine map if the map fixes zero and exchanges $s,sc$, forcing $c^2=1$.

If $c$ is nonsquare, even the common plus counts on the two complete cycles differ. The triangle $H$ is cyclic since the successive differences are related by a square multiplier. The negated triangle formula in [the orbit proof](mersenne.md#why-the-full-histogram-remembers-the-diagonal) gives a sum of $(q-3)/4$ for the two counts, an odd integer. Thus consider square $c$ only.

Write $F_s(z)=T(sh,sh^2,sz)$. The 35 triple counts agree **if and only if**
$$
                   F_s(z)=F_s(1/z) \qquad(z\in cH).
$$
Indeed triples on one cycle or on two members of one cycle with zero agree by square scaling and rotation. A triple on zero and one row of each cycle is taken to its match by multiplying by a power of $h$. For a mixed triple containing two $A$ rows, rotate the missing $A$ index to zero. It remains to test $A_1,A_2,B_t$ against $B_1,B_2,A_t$. Dividing the latter by $c$ gives precisely the displayed test with $z=ch^{-t}$. The other mixed triples give the same comparisons in reverse.

One convolution computes all $F_s$. Correlate the indicator of common pluses at $sh,sh^2$ with the square indicator, reversing the second index modulo $q$. The [integer replay](inversion.py) uses a byte-aligned base strictly greater than $q$ and folds the ordinary convolution. It then tests the three comparisons once per square coset, using the least positive representative. For the primes below the two signs give identical lists.

| $q$ | $h$ | Passing coset representatives |
| ---: | ---: | --- |
| 31 | 5 | none |
| 127 | 19 | none |
| 8191 | 90 | 3067, 4890 |
| 131071 | 21905 | none |
| 524287 | 69492 | none |

At $8191$ the two cosets are inverse to one another. Interchanging the two cycles identifies the two choices for each fixed sign, as in the [enumeration](triples.md). All four-way counts pass for these examples. The even-degree identity and the center identity then imply that **if any count fails, a five-way count on the six nonzero rows must fail**. For example $c=5977\in4890H$ at positive scale gives 262 versus 260 on the five positions in the earlier example.

Run `python3 -B artifacts/h-paley/inversion.py`. Besides testing the cosets, the replay uses direct sign masks on all survivors and four sample ratios per sign and prime outside $H$ when available. It checks the moment identities under their character hypotheses and finds the first differing intersection. The larger sweeps test a particular permutation of six nonzero rows. They do not rule out different configurations or a larger ambiguous panel.

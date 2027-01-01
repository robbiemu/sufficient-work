# From a disputed pair to the cost of one history

This is a second way to count the [extension fibers](residual.md). Normalize the two disputed labels to $\{0,1\}$ using translation and square scaling. Use the [tie graph](../growth.md) on the other $q-2$ labels. An edge $ab$ requires $T(0,a,b)=T(1,a,b)$. A triangle therefore passes all triple tests. It passes the fourth test if $G(0,a,b,c)=G(1,a,b,c)$. Denote the two triangle counts by $C_3$ and $F_3$ respectively. The latter uses the full histogram of four rows. A four-set of anchors qualifies for $W_4$ if all four constituent triangles pass the fourth test. For $F_4$ it must also pass the fifth all-plus test.

The [collision identity](width.md) fixes the full ordered data, including the history among the anchors. Its maximum $B_s$ counts the unordered child pairs over **both** orientations at that history. Do not multiply this by the number of candidate prefixes again. To compute $B_3$, group each qualifying unordered triangle by its own $T$, its sorted three edge colors $T(0,a,b)$, and its common four-way plus count with 0. The anchor permutations act as all permutations on the three edges. A specified order of the colors has 6, 2 or 1 preimages when all agree, two agree or all differ. Multiply each group size by that factor and take the maximum. The [four-anchor replay](verify_ties.py) simply tries all 24 orders.

| Core | $C_3$ | $F_3$ | $B_3$ | $W_4$ | $F_4$ | $B_4$ through four | $B_4$ full |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 153 | 100 | 36 | 6 | 6 | 2 | 2 |
| 127 | 2036 | 777 | 48 | 6 | 0 | 1 | 0 |
| 8191 | 1447867 | 94433 | 324 | 6 | 6 | 2 | 2 |
| 131071 | 98318513 | 1656475 | 48 | 14 | 14 | 1 | 1 |
| 524287 | 831801181 | 7094466 | 42 | 12 | 12 | 1 | 1 |

All 44 recorded sets satisfy the [opposite-sign condition](sign.md). No two distinct ones within any one core even share three anchors, so $W_5=0$ directly. At 131071 the [width at four rows](arithmetic.md) is at most $2\cdot38=76$ across both orientations. The collision bound now gives **at most 77 assignments at each of lengths five, six and seven**, before using the [separate identification proof](seven.md). This is an upper bound, not an assertion that a single history attains all the maxima.

## Independent counts and controls

[The graph search](ties.cpp) tabulates $T$ by translation. To test a quartic it inverts about the disputed label $d$. Put $x=\chi(a-b),y=\chi(a-c),z=\chi(b-c)$ and $u=\chi(a-d),v=\chi(b-d),w=\chi(c-d)$. The ordinary cubic sum is $H(a,b,c)=8T(a,b,c)-q+6+xy-xz+yz$. Substitution of $1/(j-d)$ and subtraction of four diagonal contributions give
$$
 G(d,a,b,c)=-uvw\big(H(1/(a-d),1/(b-d),1/(c-d))-1\big)
     -1-uxy+vxz-wyz .
$$
The search stores at most $32q$ qualifying triangles and $96q$ incidences and stops with an error on overflow. It checks the edge total independently and samples the formula against direct columns. The log field `D` counts ordered pairs of distinct qualifying triangles sharing an edge. A `four` row gives four anchors followed by the difference of fifth-order plus counts with 0 and 1.

The [other enumeration](fibers.cpp) fixes three anchors and counts pairs within their extension fibers instead. Summing pairs over all $q-2$ third labels gives exactly $3C_3$ for triples and $3F_3$ for full four-row profiles. Indeed summing over both orientations gives six orders of each anchor triangle and the two orientations have the same total. At 524287 these totals in one orientation are 2495403543 and 21283398. The [complete outputs](collisions.txt) and [control cores](controls.txt) are separate from the search cost of an individual input.

## Does the first jump generalize?

[The direct list count](rho.cpp) groups $z$ first by $I(z)$, then by the two remaining triple coordinates, using the unordered anchor representatives of the [aligned search](seven.md). It checks each maximizing fiber by row intersections. The independent enumeration with quartics splits the same groups.

| Core | $L$ | Triple-only $\rho$ | Full $\rho^+$ on three anchors | $W_4$ violating the sign test |
|---:|---:|---:|---:|---:|
| 31 | 13 | 5 | 5 | 0 |
| 127 | 30 | 5 | 5 | 0 |
| 8191 | 318 | 6 | 4 | 0 |
| 131071 | 1656 | 6 | 4 | 0 |
| 524287 | 3876 | 6 | 4 | 0 |
| 131063 | 1920 | 7 | 4 | 0 |

For the control prime 131063, the third label 17223 and triple vector $(16385,16355,16412)$ leave $9725,11558,16785,17337,43335,87771,102661$. The uniform six-label conjecture for triples thus fails even very near 131071 in the same residue class modulo eight. All six choices for $c=277$ at 8191 have different fourth coefficients, in increasing label order $-105,-41,-73,71,55,-121$.

The seven controls $47,191,463,2039,4091,8179,131063$ have respectively $4,16,1,0,15,0,0$ positive-product exceptions among $W_4$. The control at 191 has $B_4=360$ despite $W_5=0$. Neither this finite contrast nor a nearly flat maximum on five Mersenne cores proves a growth law.

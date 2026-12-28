# The price of requiring independence in triples at growing width

Fix two products and one set of real outer axes. Charge two bits for every scalar, pad by zero channels and allow the usual change of inner basis. **For every source factorization, three-wise independent rounding gets both losses within $O(k^{-1/2})$ of the entrywise integer lower bounds at width $k$.** The scalar and product means, and independence of every set of up to three scalar fields, are exact at every width in the construction. The only approximation is in the two losses. It takes a joint encoder.

At the lowest feasible second ceiling the first infimum over all finite paddings is exactly the orientation lower bound. This assertion keeps the second loss **exactly** at its floor at every step. There need not be an attaining width. The [five-vertex example](../dependence/README.md#the-980-bit-case) makes the distinction concrete.

[Plan](../../plans/padding.md) · [Fixed-width test](../threewise-source/README.md) · [Its review](../../reviews/threewise-source/review.md) · [Check](check.py) · [Transcript](check.txt)

## Contract

Use the [conditional ternary model](../network-width/README.md#contract-and-orbit) with one deterministic choice of axes per request, no mode bit and a joint sender. The common output and private input changes are orthogonal and real. The shared weight is drawn once. The transformed products are $T=[T_1\ T_2]=XY$, of output height $m$ and total private width $n$. Both operator norms are at most one. Every scalar rounds adjacently on $\{-1,0,1\}$ with the given mean in $[-1,1]$. Require independence in every triple of distinct letters, including across operands and channels. Pair independence then gives the correct product means. Each integer output $Z$ of mean $t$ satisfies $\mathbb E Z^2\ge|t|$, so for expected squared Frobenius distortion
$$
 D_i\ \ge\ F_i(T)=\sum_{ab}|(T_i)_{ab}|-\|T_i\|_F^2 .
$$

Start with the given oriented factors $X,Y$ at width $h$. Their entries can initially exceed one in magnitude. Take $L$ copies of each channel, scaling **both** sides by $1/\sqrt L$. This is one allowed invertible gauge on the padded source. In each group rotate the original channel and $L-1$ zeros to the unit vector of constant coordinates $1/\sqrt L$. The same rotation works on the other side. For large $L$ the centers are in range. Take $L=\lfloor k/h\rfloor$, filling the remaining fields with zero.

## Matching triple probabilities by choosing intersections

Call a nonzero scalar in one original channel a type. Its $L$ copies have a fixed sign and a hit indicator of probability $p=c/\sqrt L$, where $c>0$ is its original magnitude. Let $N$ be the count of hits of this type among the $L$ slots. Draw all type counts independently. Use the bounded law below matching the first three moments of $\mathrm{Binomial}(L,p)$. In particular $N=c\sqrt L+O(\sqrt L)$, bounded above and **below** by positive multiples of $\sqrt L$ for large $L$.

Given these counts, fill slots so that for each pair or triple of distinct types in the **same** original channel the expected counts of their common hits are
$$
 q_{ij}=N_iN_j/L,\qquad r_{iju}=N_iN_jN_u/L^2.                \tag{1}
$$
In each group uniformly permute its slots, independently across groups and of the filling. Here is why (1) is sufficient.

* Within one group, for at most three specified distinct letters, count assignments of the specified types to slots with the required equalities and inequalities. For three distinct slots start with $N_iN_jN_u$. Subtract the three pair intersection counts times the remaining count and add twice the triple intersection count. For two slots use a pair intersection times the third count minus the triple intersection. Repeated types use their ordinary hit sets, so the intersection of a set with itself has size $N_i$. Divide by the number of injective assignments of the different slots. These expressions are affine in the intersection counts given the totals.
* Across groups at most one group can require an intersection. Independent permutations and the fixed single counts still give the reference expectations, even if the fillings are coupled. Thus through degree three the conditional hit moments agree with drawing independent uniform subsets of the specified sizes. Averaging uses just the first three factorial moments of each independent count. The joint all-hit probabilities equal the products of the prescribed marginals. Inclusion and exclusion gives the whole triple laws, including all signs and constants.

## Making the products almost adjacent

Put $\rho=\sum r_{iju}$ over unordered triples within all groups. This is $O(L^{-1/2})$ for fixed shapes and centers. Conditionally on the counts, give each triple a separate event of probability $r_{iju}$. In its event put those hits together in one slot and fill every remaining hit singly, without intersections, in every group. Different groups have their own slot sets. In the ordinary event of probability $1-\rho$, use only pairs and singletons. The required conditional mean pair counts there are
$$
 b_{ij}=\frac{q_{ij}-\sum_{u\ne i,j}r_{iju}}{1-\rho}.
$$
They are nonnegative for large $L$ since $\sum_u N_u/L=O(L^{-1/2})$ per group. All $b_{ij}$ are bounded by a constant independent of $L$.

For pairs within one operand round $b_{ij}$ adjacently to a nonnegative integer with that mean. Pairs across operands contribute to outputs. For a fixed output take its pairs from the different groups in order, with signs $\sigma_j$ and means $b_j$. All such pairs belong to exactly one output. With one uniform $U$ on $[0,1)$ for this output set $s_j=\sum_{v\le j}\sigma_v b_v$, $s_0=0$, and take pair count
$$
 K_j=\sigma_j\{\lfloor U+s_j\rfloor-\lfloor U+s_{j-1}\rfloor\}.
$$
It is a nonnegative adjacent rounding with the required mean. The output is the adjacent rounding of the **signed sum**, even for cancellations. Realize each requested pair in its own slots. Fill remaining hits singly. Each type uses only a bounded number of hits in pairs, with order $\sqrt L$ available. The total hit count in each group is $O(\sqrt L)$, so this fits. Both (1) and the fixed counts hold. Random choices here are private to the encoder. No rounding state is sent.

## A count law with small expected absolute deviation

Write $\mu=Lp$, $v=\mu(1-p)$. Take the four integer points
$$
 \lfloor\mu/2\rfloor,\quad \lfloor\mu\rfloor-1,\quad
 \lceil\mu\rceil+1,\quad \lceil3\mu/2\rceil .
$$
For their offsets $x_i$ from $\mu$, set
$$
 P_i=\frac{v(1-2p)-v\sum_{j\ne i}x_j-\prod_{j\ne i}x_j}
              {\prod_{j\ne i}(x_i-x_j)} .
$$
These are expectations of the four cubic interpolation polynomials under the centered binomial moments $1,0,v,v(1-2p)$. They sum to one and match the required moments. For large $L$ the points are distinct and in range. The exterior offsets are $\pm\mu/2+O(1)$ and the interior ones $-a,b$ with $1\le a,b\le2$. Since $v=\mu+O(1)$, substitution gives exterior masses $2/\mu+O(\mu^{-2})$ each, interior masses $b/(a+b)+O(1/\mu)$ and $a/(a+b)+O(1/\mu)$. These expansions are uniform in $a,b$, so all masses are positive for large enough $L$. Thus $\mathbb E|N-\mu|=O(1)$.

For each pair, $\mathbb E|b_{ij}-c_ic_j|=O(L^{-1/2})$. Indeed the correction to $q_{ij}$ is uniformly of that order, and in the product $N_iN_j/L$ use the absolute deviation estimate and the uniform count bound. Consequently the ordinary signed mean differs from its target $t$ by $O(L^{-1/2})$ in expected absolute value. The second moment of adjacent integer rounding is the piecewise linear interpolant of the squares, Lipschitz on the bounded interval used here. It equals $|t|$ at $t\in[-1,1]$. All triple-event outputs are bounded and their total probability is $O(L^{-1/2})$. Summing the estimates over the entries gives
$$
                    0\le D_i-F_i(T)=O(k^{-1/2}).                  \tag{2}
$$

## Paying exactly the second floor

Write $N_2=\|T_2\|_*-\|T_2\|_F^2$. Below $N_2$ no policy is feasible. To minimize $F_1$ over all outer axes with $F_2=N_2$, use compactness. At such a minimizer the second product is a signed partial matching by [nuclear equality](../../../tc-overnight/shared/theory/nuclear-axes.md). Every active second output axis therefore belongs to the weight image.

Lift each of these axes to a single deterministic unit weight column with private row equal to the corresponding row of $T$. On the remaining rows keep a rank factorization of the residual, having zero second block. This decomposition fits the supplied spaces. The two parts have disjoint output coordinates and all their private rows lie in $\operatorname{row}T$. Complete to the given weight image and private space by extra directions paired with zeros, using the [orbit criterion](../network-width/README.md#contract-and-orbit). Scale the completions into range. This takes a fixed number of channels before replication. Round the copied private rows and the completions independently. Apply the construction only to the residual. Thus $D_2=N_2$ exactly and $D_1$ tends to the minimum at the rate in (2). A zero residual needs no replication.

More generally the lower boundary of the **closure of the union over widths**, with free disposal of excess budget, is the deterministic orientation program at every ceiling. Each orientation gives (2), and the program with free disposal is closed by compactness. For an actual ceiling $B>N_2$, the infimum over finite widths is at least the program value at $B$ and at most its left limit there. For the upper estimate approximate an orientation with strict slack, spending less than the slack on (2). Equality follows at every left-continuity point. This argument by itself leaves possible jumps above the floor open.

## Example, price and limits

Take two original channels, weight $(1/2,1/2)$ and private columns $(1/2,-1/2)^\top,(1/2,1/2)^\top$. Targets are zero and $1/2$. Joint signed rounding cancels the first output whenever the two ordinary pair masses agree. With independent counts their small difference matters. The [exact replay](check.py) integrates the repeated-channel rule over all $4^6$ count vectors, compares the moments through degree three, and contrasts fully independent draws at the **same centers**. This small example illustrates the sampler. It permits better gauges, so it cannot establish a separation after optimization.

One may verify positive masses, $0\le\rho<1$, nonnegative pair means and sufficient slots and hits for **every** supported count vector before sampling. There are finitely many. If this fails, increase the width in the construction. The logical charge is $2k(m+n)$ bits even on an exceptional draw. For fixed original shapes there are finitely many types, pairs and triples independent of $k$. Permuting, filling and reading the fields takes $O(k)$ operations with fixed shapes under a unit-cost sampling model. Exact sampling of arbitrary real probabilities, real axes, finding the best axes and the costs of applying and verifying the maps are separate assumptions or expenses. There is no runtime saving here. The result concerns a width limit in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) under a precise restriction on dependence. Requiring independence in fours changes the variance argument.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/padded-triples
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

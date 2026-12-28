# Pairwise independence can buy the exact curve at finite width

Fix **any two** products and the actual source factorization. Charge every ternary field and permit one set of real axes per budget. With enough zero padding, even independence of **every pair** of fields allows the exact entrywise lower bound at a minimizing orientation, simultaneously for both products. A single width test suffices for **all** second-loss ceilings. With dimensions fixed the sufficient width is $O(\sigma^{-1/2})$, where $\sigma$ is the smallest positive singular value taken across the two individual products.

[Plan](../../plans/pair-width.md) · [Model and rectangular orbit](../network-width/README.md#contract-and-orbit) · [Different lift without independence](../finite-width.md) · [Triple-independent approximation](../padded-triples/README.md) · [Controls](check.py)

## Check the ranks and one singular value

Write $C_i=AB_i$ of size $m\times n_i$, $C=[C_1\ C_2]$, $n=n_1+n_2$, $d=m+n$, $a=\operatorname{rank}A$, $b=\operatorname{rank}[B_1\ B_2]$, $r=\operatorname{rank}C$. Assume both product operator norms are at most one. Use the original factors, padding both with zeros if necessary. At inner width $k$ use a common invertible inner map, common orthogonal output axes and private orthogonal input axes, all real, supplied free and fixed before the draw. A joint sender knows both requests. Round each in-range center to adjacent ternary levels with the specified mean. Require mutual independence of any two distinct letters, including letters across operands. Reuse the same weight draw. The payload is $2kd$ bits. No clipping, mode or decoder coins are used.

For $r=0$ the products vanish. Use disjoint channels on the two sides by the orbit criterion at any supplied width. Otherwise set
$$
 \alpha=\frac1{4dr^2},\quad q=8d,\quad B=q/\alpha,\quad
 H=4d^4,\quad C_0=4H(1+B).
$$
Choose the least integer $L$ satisfying
$$
 L\ge C_0^2,\qquad
 L^2\sigma\alpha\ \ge\ 4H d (1+B)^2 C_0^2.
$$
Use the sufficient test
$$
                         k\ge a+b-2r+rL .                            \tag{1}
$$
The constants are deliberately loose. The width prescribes an existence result. A smaller practical check on a particular solution is given below.

## Price at every ceiling

For orthogonal $U,R_i$ write $T_i=U C_i R_i^\top$, $T=[T_1\ T_2]$ and
$$
 F_i(T)=\sum_{uv}|(T_i)_{uv}|-\|C_i\|_F^2,\qquad
 N_i=\|C_i\|_*-\|C_i\|_F^2 .
$$
A second ceiling $s<N_2$ is infeasible. At every $s\ge N_2$ under (1) the least expected first squared Frobenius error is
$$
                \boxed{\displaystyle\min_{U,R_1,R_2:\ F_2(T)\le s} F_1(T)} .
$$
Indeed pair independence gives the product means and integer outputs give the individual bounds $D_i\ge F_i\ge N_i$. Singular axes for the second task give program feasibility and orthogonal compactness gives a minimizer. The following steps produce an attaining law. The orientation problem need not be easy. With real algebraic data it is a compact semialgebraic optimization using auxiliary absolute values. Costs of solving it and configuring the tables remain.

## Step 1. Find axes without arbitrarily small active coordinates

Among minimizers minimize $F_2$ as well. Every nonzero coordinate projection onto $\operatorname{im}T$ has length at least $1/\sqrt m$. Indeed if the length is smaller, project that coordinate vector onto the orthogonal complement and normalize to $z$. Its own component $h$ exceeds $\sqrt{1-1/m}$. The [deletion reflection](../compression.md#eliminate-one-coordinate-by-a-reflection) eliminates the coordinate. The charge to the other coordinates is at most $\sqrt{(m-1)(1-h)/(1+h)}<1$ times the removed absolute value on **each** column. This reduces at least one objective strictly and increases neither. In dimension one the claim is immediate. Apply the same argument to each transpose separately. Every nonzero private column of $T_i$ thus has length at least $\sigma/\sqrt{n_i}\ge\sigma/d$.

Let $X$ be an orthonormal basis matrix of $\operatorname{im}T$, and $Y=X^\top T$. Each nonzero weight row has Euclidean length in $[1/d,1]$, each nonzero private column length $t$ in $[\sigma/d,1]$. Rotate this common $r$-space so every entry in each such vector has magnitude at least $\alpha$ times its length. For a uniform random orthogonal basis, a given coordinate of a fixed unit vector is below $\alpha$ in magnitude with probability at most $2\alpha\sqrt r$. To see it, normalize a vector of independent standard normals and condition on the last $r-1$. The first normal must have magnitude below $\alpha/\sqrt{1-\alpha^2}$ times their length. Use its maximum density and the root mean square of that length. For $r=1$ there is no failure. A union bound over $dr$ coordinates gives failure at most $1/2$. The inequalities are directly checkable. Retry at setup, or search over algebraic orthogonal matrices when the data permit.

## Step 2. Repeat each channel with unequal scaling

Use one group of $L$ slots per channel. In it put $C_0/L$ times the weight column and $1/C_0$ times its private row in every slot. These centers are in range and preserve the total product, image and private row space of the core. Complete the exterior spaces with $a-r$ weight and $b-r$ input directions paired with zeros, rounding the extra fields independently. Pad any remaining slots with zeros. The [orbit argument](../network-width/README.md#contract-and-orbit) gives the common invertible inner map from the supplied source.

Within a group call the slots of one scalar a type. Ignore zero entries. A type has a fixed sign and $L$ hit indicators of probability $p$. Its expected number of hits is $\mu=Lp$. For a weight entry of original magnitude $x$ this is $C_0 x\ge C_0\alpha/d\ge q$. For a private entry of original magnitude $y$ this is $Ly/C_0$. Call a nonzero private **column** small if $Lt/C_0<B$, otherwise regular. Every type in a regular column has $\mu\ge q$. Every type in a small column has $\mu<B$.

Draw independent counts $N$ for the types, matching the first two moments of a binomial with parameters $L,p$. For $\mu\ge q$ use support between $\lfloor\mu/2\rfloor$ and $\lceil3\mu/2\rceil$. For $\mu<q$ use support between zero and $\lceil2\mu+1\rceil$. These ranges fit since $\mu\le L/C_0$ by $L\ge C_0^2$. Mix adjacent rounding of $\mu$ with a mean-preserving two-endpoint draw. The former minimizes variance among integer laws of that mean, so is below or at the binomial variance. The latter gives at least $\mu^2/4\ge\mu$ in the large case and at least $\mu(\mu+1)$ in the small case. In particular
$$
              p^+ = \Pr(N>0)\ \ge\ \mu/(1+\mu)
$$
by Cauchy–Schwarz. All counts together in a group are at most $d(2L/C_0+2)\le L$.

## Step 3. Specify only pair intersections

Let a pair count be the number of slots where two distinct types in the same group hit together. We need its **unconditional** mean to be $Lp_i p_j$. At the end permute each group's slots uniformly and independently. This gives pair independence of physical fields. For equal types use $\mathbb E N(N-1)=L(L-1)p^2$. For different types in one group use their intersection mean at equal positions and subtract it from $\mathbb E N_i N_j$ at distinct positions before dividing by $L(L-1)$. Across groups use only the independent counts. This works even when the intersection choices depend on counts and on other groups.

For a weight and a private field contributing to output $(i,j)$, the required mean intersection is the absolute original product $x y$. Its sign is fixed. In each cell sum the positive masses and the negative magnitudes separately. Their combined total is at most one by Cauchy–Schwarz. Match opposite masses greedily, splitting them as needed. For each matched amount request **one** hit from each of the two different groups with that probability. For the remaining amounts request a single hit of the surviving sign with its mass as probability. Arrange these events disjointly within the cell. This guarantees the adjacent output law. At a zero the opposite hits cancel simultaneously. Each requested hit means one pair intersection inside its group.

* On regular private columns perform this directly, independently of counts.
* On small private columns put every one of these events in a common list. Also include a single hit event for each pair of private types in the same group with at least one small column, of mass $Lp_i p_j$.
* For all other same-operand pairs use ordinary adjacent rounding of $Lp_i p_j$. This uses at most one hit per pair of weight types. For a pair of regular private types it uses at most $1+\mu_i/C_0$ from type $i$.

The common list has fewer than $H$ events. There are at most $mn(r+r^2)$ cross-operand events and $rn^2$ private pairs. Given the counts, allow an event only if each of its one or two small-column types has a positive count. In that case give it probability equal to its prescribed mass divided by the product of those types' $p^+$. The types are distinct, so the unconditional mass is correct. Draw **at most one** event globally from this list.

Here is the check that this fits. Each conditional probability is at most $1/(4H)$.

* A cross-operand singleton costs at most $(1+B)C_0/L$. For a matched pair use the fact that its mass is at most $\min(y,y')$ at the two private entries. The conditional cost is at most
$$
 \frac{(1+B)^2 C_0^2}{L^2\max(y,y')}
 \ \le\ \frac{d(1+B)^2 C_0^2}{L^2\alpha\sigma}.
$$
* A private pair with one small column costs at most $(1+B)/C_0$. With two small columns the bound is $(1+B)^2/L$.

Each small-column type therefore has enough hits. A weight or regular private type uses at most $d+1+d\mu/C_0$ hits in all pairs, below $\lfloor\mu/2\rfloor$ for $\mu\ge8d$. Put each pair hit in a distinct slot and the remaining hits singly. The total counts fit by Step 2. This proves the price and charges **all** fields. It requires no product bias or clipping and can use higher-order dependence. Triple independence conditional on the design would constrain these count-dependent choices.

## A smaller check and a boundary

For one oriented pair, one may skip the magnitude and singular-value tests. Find a rank factorization with every nonzero entry of magnitude at most one, retaining both product spaces. Choose $L$ so $|z|\sqrt L\ge 8d$ for every nonzero factor entry $z$, with $\sqrt L\ge 4d$. Repeat with **both** factors scaled by $1/\sqrt L$. Both sets of counts are now large. Use Step 2's count laws and give each same-operand pair an adjacent count of mean at most one. For each output round signed partial sums with a common uniform as in the [triple construction](../padded-triples/README.md#making-the-products-almost-adjacent). The signed sum is adjacent and each intersection count is zero or one. There are at most $d-1$ simultaneous demands per type and total hits fit. This also covers arbitrary prescribed orientations at instance-dependent width. The stronger (1) removes the need to know which minimizing orientation a future budget will request.

On the [five-vertex example](../two-wise/README.md), width 14 already suffices at the second floor using a special sampler. Failing (1) is inconclusive. The [exact example](check.py) checks how a cancellation between two rare fields limits the slot construction. Treating their ordinary request probabilities as conditional probabilities when available would lose the required pair means. At fixed shapes one sample needs a bounded list of events, $O(k)$ operations for explicit slot permutations and fields, plus setup, real-probability draws and transforms. No inference saving follows. The operational constraints in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) beyond this contract remain open.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/axes/pair-width
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

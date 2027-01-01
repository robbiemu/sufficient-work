# Restricting reads to the rows being scored costs a power

In the [two-set problem](../../docs/hs-pair.md#next-investigation) the answer is a single sign word. The cost is its energy on $R$ and the energy of its modulation on $T$. Must a deterministic selector ever look at any other row?

**Yes, for a near-linear scalar algorithm.** Even when all other computation is free, probes confined to $R\cup T$ can cost $n^{1.2677\ldots+o(1)}$. The lower bound holds at the **ordinary Walsh table**, even if the selector knows the entire promise family below, and even allowing any fixed constant times the uniform-sign energy. The exponent given here is sharp for this family in that restricted model. One additional public row outside the scored sets brings the cost down to $O(n)$ total charged work, with energy zero. A single physical product also suffices at near-linear total additional work.

This is a different restriction from [relative actions and whole lines](../hs-pair/reached.md). Reads may be scattered arbitrarily and adapt to all past replies. Here the restriction is **location**. The example is a test of direct access to the objective's coefficients. The algorithm in HS can read other rows.

## Many private choices of a switched row

Take $n=2^m=16^a$, $r=\sqrt n$, $k=\lceil m/9\rceil$. Identify row frequencies $y$ and physical sites $x$ with subsets of $[m]$. Write $\chi_y(x)=(-1)^{|y\cap x|}$ for the raw Walsh row. Set $D$ to the sign diagonal of $\chi_{[m]}$, balanced. Take disjoint $R,T$ of $r$ frequencies apiece, all of cardinality $k$.

For a selected frequency $i$ let
$$
         C_i=\{y:y\supseteq i\},\qquad
         L=r\binom{m/2}{k}\Big/\binom{m}{k}.
$$
The sets can be chosen so **every** $y$ with $|y|\ge m/2$ contains at least $L/2$ members of $R$ and at least $L/2$ of $T$.

Indeed write $H(u)=-u\log_2 u-(1-u)\log_2(1-u)$ and
$$
        \theta=\tfrac12+\tfrac12 H(2/9)-H(1/9).
$$
Then $H(1/9)>1/2$ and $\theta=0.3788439\ldots$. The count $\binom m k$ exceeds $2r$ for large $m$ and $L=n^{\theta+o(1)}$, by the binomial entropy estimate. Choose the first $2r$ elements of a uniform permutation of that layer in successive groups of $r$. In each group the number $X$ of subsets of a fixed middle-layer $y$ has mean $L$ and $\Pr[X<L/2]\le \exp(-L/8)$. For example, the average product of $r$ draws of the weights $1/2$ on hits, $1$ otherwise, without replacement is at most the $r$-th power of their mean. This follows by replacing a pair by its mean, which preserves the linear term and increases the product term in the elementary symmetric sum. Iterate on the smallest and largest until convergence. Hence $\mathbb E 2^{-X}\le e^{-L/2}$, giving the stated tail. A union bound over the two groups and at most $n$ middle-layer words proves existence. Larger sets inherit the bound. The choice is part of the public instance.

The promise is Walsh or a switch chosen as follows. Take **one** $i\in R\cup T$ and multiply every row in $C_i$ by the same arbitrary sign function $\sigma(x\setminus i)$. No other row changes. These are genuine sign Hadamards. The rows inside $C_i$ stay mutually orthogonal, and against any outside row the sum over one coordinate of $i$ vanishes. Among selected rows, only $i$ can change because all selected frequencies have equal cardinality. A switch at a single argument of $\sigma$ changes $2^{m-k}\cdot 2^k=n$ entries.

## Every proposed answer has a costly certificate

Run any deterministic strategy on ordinary Walsh and let $q_i$ count its probes in selected row $i$. Let $z$ be its answer, $v_i=z$ for $i\in R$, $v_i=Dz$ for $i\in T$. Define
$$
              a_{i,b}=\sum_{x\setminus i=b}\chi_i(x)v_i(x),
          \qquad b\subseteq[m]\setminus i .
$$
On a switch for $i$, the tested raw output in row $i$ is $\sum_b \sigma(b)a_{i,b}$. Keep $\sigma(b)=1$ whenever queried in that row. Elsewhere use the sign of $a_{i,b}$, with any convention at zero. No other queried entry changes. The output is at least
$$
                    \sum_b |a_{i,b}|-2^{k+1}q_i .                        \tag{1}
$$

The orthogonal projection $P_i$ onto the Walsh rows of $C_i$ averages after demodulating by $\chi_i$. More explicitly $(P_iv_i)(x)=\chi_i(x)a_{i,x\setminus i}/2^k$. The range consists of $\chi_i$ times arbitrary functions of $x\setminus i$. Hence
$$
             \sum_b |a_{i,b}|=\|P_iv_i\|_1\ge\|P_iv_i\|^2 ,
$$
using $\|P_iv_i\|_\infty\le1$. Expand $z$ in orthonormal Walsh coordinates $c_y$. Multiplication by $D$ complements $y$. Thus for **every** sign $z$,
$$
   \sum_{i\in R\cup T}\|P_i v_i\|^2
    =\sum_y c_y^2
      \left(|\{i\in R:i\subseteq y\}|+|\{i\in T:i\subseteq [m]\setminus y\}|\right)
    \ \ge\ n L/2 .                                                       \tag{2}
$$

Any strategy guaranteeing the sum of the raw squared outputs on the two sets is at most $Cnr$ for a fixed constant $C$ must keep (1) below $\sqrt C\,n^{3/4}$ at every $i$. This applies even if it admits a different witness of correctness on each consistent completion, since its answer is fixed. By (2),
$$
         \sum_{i\in R\cup T}q_i
             \ge\frac{n L/2 - 2\sqrt C\,n^{5/4}}{2^{k+1}}
             =\Omega(n L/2^k).
$$
This has exponent $1+\theta-1/9=1.2677328\ldots$ up to $o(1)$, since $\theta>1/4$. In particular it exceeds $n^{5/4}$ for large orders. The argument is a certificate lower bound at a single table and applies to arbitrarily many rounds.

## Matching cost on the promise, and how to bypass it

On the middle layer, the average count in parentheses in (2) is $2L$ by counting pairs. Choose $y$ with count at most $2L$, initially proposing $z=\chi_y$. It gives zero on the unswitched table since $k<m/2$. Outside the counted indices the relevant $a_{i,b}$ are **all zero**. At each counted index read one entry on each of its $n/2^k$ fibers. If no change is seen, the proposal works. If a change is seen, we know the unique affected selected row. When it is in $R$ use the constant word. When it is in $T$ use $\chi_{[m]}$. The affected row then pairs with the constant word and sums to zero over its $i$ coordinates. All unaffected selected outputs vanish since neither extreme frequency is selected.

This gives at most $2n L/2^k$ probes. Finding $y$ takes $O(nm)$ work by starting from indicators of $R$ and $T$ and accumulating subset sums one bit at a time, followed by a scan over the middle layer. Fiber enumeration costs $O(m)$ work per read or less. Thus even the charged exponent agrees.

If the additional row $[m]$ is available, read it. It belongs to **every** $C_i$. Compare with its known Walsh signs. In case of a difference, at that single site read the entries of the $2r$ selected rows to find the affected row. Use the same constant or full character rule. If there is no difference, we have the baseline and either rule works. This costs at most $n+2r$ probes. The full parity row can be built by doubling and sign reversal in linear time. Computing the expected signs at the exceptional site takes $O(rm)$ time. Alternatively the additional row is a single transpose product on a unit vector. These procedures use the public Walsh labels and the one-switch promise.

Even knowing this exact restricted exponent leaves a fundamental question. How can a selector use **unscored** entries on a general table to locate the consequential changes without already having such a layout?

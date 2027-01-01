# When neither axis admits the old bounded-degree test

The [switched example](intrinsic.md#independent-labellings-with-a-sparse-switched-group) with the product permutation still has a low-degree column description. Change just two values of the permutation. Then the affine region theorem gives sharp signing in a family on which [the bounded-degree hypothesis](../kh-sprint-2026-12-19/h1/tensor.md#a-recovery-lemma-from-equations-of-low-degree) fails in **both** minimal coordinate systems. This compares hypotheses. It does not rule out other algorithms using polynomial interpolation.

## The exchange

Write $\ell=3a$, $a\ge2$, and index from the low bit, with dot products, additions and polynomials over the binary field. Let $\pi_0$ apply $(0,1,2,4,3,6,7,5)$ to each three-bit word independently. Let $\pi$ exchange the outputs at $24=3\cdot 8$ and $40=5\cdot 8$. These indices have identical low triple. Keep $T$ defined by the first $a$ bits free, the next two one and the remainder zero. For $v,y$ of $\ell$ bits and $b$ of one bit, take the row exponents
$$
             y\cdot v,\qquad b+y\cdot\pi(v)+1_T(y)\pi(v)_1\pi(v)_2 .
$$
The same summation in $b$ and in a differing fixed bit after permuting $v$ proves the Hadamard property. The row indicator norm remains at most four. The two groups still lie on affine spaces with at least half density. This satisfies [the main sufficient condition](intrinsic.md#a-test-on-one-set).

A direct check on the eight low triples gives $\pi(v)_1\pi(v)_2=2\cdot v+6\cdot\pi(v)$, where integers in the dot products denote bit masks. Use the dual coordinates
$$
    (v,\pi(v),b),\qquad
    (y,0,0)\ \text{or}\ (0,y,1)+1_T(y)(2,6,0)
$$
for columns and rows respectively. These are minimal. The rows span since the unswitched $y$ occupy more than half their cube. For columns, a relation vanishing on them has coefficient of $b$ zero. On the original graph each triple supplies six independent functions, the three input and three output bits. Independence follows from the three independent defects of linearity in the [example](intrinsic.md#independent-labellings-with-a-sparse-switched-group). All six functions on a triple have even parity over its eight values. A relation supported only at $24,40$ must vanish on the original graph too, by summing over the low triple at each fixed higher address. Thus both sets span $2\ell+1$ bits. The same proof holds without the swap.

## How hard is it to separate a missing label?

Call the least degree of a polynomial zero on the data but nonzero at one specified missing label its separating degree. Linear isomorphisms of the ambient space preserve this. To define the entire set by equations one has to separate every missing label.

**Rows.** Take $(0,y,1)$ for any $y\in T$. On this entire unswitched slice a separating polynomial must be nonzero and supported on at most $2^a$ points. A nonzero multilinear binary polynomial of degree $d$ on $\ell$ bits is nonzero on at least $2^{\ell-d}$ points. Indeed fixing all variables outside a highest-degree monomial leaves its top coefficient, hence an odd number of ones on that subcube. This gives $d\ge2a$.

Equality holds. On $(p,q,b)$ use $1_T(q)$ as the product of the $2a$ fixed-bit conditions. At $a=2$, adding 6 changes a fixed one so this polynomial already vanishes on all rows. At $a\ge3$, replace the first required one $q_{a+1}$ in the product by $q_{a+1}+p_2$. This kills the switched rows and leaves the other required one to kill the first group.

**Columns.** Take any $(v,\pi_0(v),b)$ with $v=24,40$ and either $b$. On the original graph at this fixed $b$, a separating polynomial has support only on the two swapped inputs and is nonzero at the specified one. Sum its values over all triples except the second. This is a nonconstant function of that triple, since the swapped inputs use distinct second triples. A monomial must take at least two factors from **each** summed triple to contribute, because constant and single-coordinate functions sum to zero there. A surviving nonconstant term must also involve the second triple. Thus $d\ge 2(a-1)+1$.

Equality holds again. On an unmodified triple the constant and six bits span all functions of even parity by dimension. In particular the indicator of zero can be formed as the product of indicators of two pairs meeting at zero, at degree at most two in the six coordinates. Require this on every triple other than the second. On the second triple with input $s$ and output $t$, multiply by $3\cdot s+7\cdot t$. On the original graph of a triple this factor indicates $\{3,5\}$. Exchanging the two outputs changes both values to zero since $7\cdot(4+6)=1$ in binary notation. Thus the product separates all four missing labels at degree $2a-1$.

## Check with actual pivots

Run [regions.py](regions.py) with Python 3.15.2 and assertions enabled. From the repository root use

~~~sh
python3 -B artifacts/hs-heavy/regions.py
~~~

It tests each layout at $a=2,3$ by binary elimination, including the degree at the missing rows and, after the exchange, columns. Both orders give genuine pivots whose predictions are sign Hadamards. The panel separates every row. The predicted higher triples use a linear interpolant that agrees at the selected inputs. Comparing a signed extension on the visible set with the true row norm gives

| Order | Rank | Pivot width | Row norm | Signed extension norm | Nonzero values on absent frequencies |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 13 | 10 | $91/32$ | $183/64$ | 16 of 64 |
| 1,024 | 19 | 13 | $1519/512$ | $95/32$ | 64 of 512 |

The extra $2^{-\ell}$ is small but positive in both cases. The norm of every signed observation is controlled by the square of the original bound. The original norm itself would not suffice. The last column measures how often the extension at an absent local frequency is nonzero in the projection identity. The check uses the planted groups and dense scans, without running the search, sampling or signing algorithm.

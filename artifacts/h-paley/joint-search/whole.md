# All four-point invariants of a panel collision

The follow-up to the supplied [rigidity report](residual.md) asks if every four-point subset of the entire marked configuration can enter the modular exclusion. **Yes.** For eight-row identification, the number of slots increases from 16 to 70 with no change to the powers of $N$ and $q$ in the search bound. The test is stricter even at level one. It still admits examples at primes $7\bmod8$.

## Strengthened reduction

Use the [conditional search](residual.md#use-the-last-two-positions-separately) with fixed $k\ge6$ and $h=k-4$. In an extension fiber take an unordered $h$-set $Z$ with common root signs. Put
$$
 P=\{\infty,0,1,c\}\cup Z,\qquad
 J(U)=j([u_1,u_2;u_3,u_4]),\qquad U\in\binom P4 .
$$
Here the bracket is the image of $u_4$ under the projectivity taking $u_1,u_2,u_3$ to $\infty,0,1$. Changing the order does not affect $j$. Count $Z$ in $b^*_{h,N}(c,v)$ only when **all** pairs of different four-subsets avoid $\Phi_m=0$ for $1\le m\le N$. This includes comparison to the fixed invariant $j(c)$ and comparisons involving more than one new label. As before, sum over the eight possible root-sign vectors.

Start with four marks. Their one invariant supplies no internal pair, so the initial configuration is automatically separated. After adjoining some labels suppose there are $r$ marks and the configuration is still separated. A new label $x$ introduces $u=\binom r3$ maps, one for each old triple. Each is $j$ composed with an invertible fractional linear map, with pole set exactly that triple. Distinct new maps have distinct pole sets. There are $w=\binom r4$ old constants. By [the monicity argument](residual.md#keep-only-separated-configurations-in-one-sign-class), the number of choices excluded at this step in one sign class is at most
$$
   \left(12\binom u2+6uw\right)\Psi+(r-4). \tag{1}
$$
The old constants need no mutual test by induction. The last term excludes used labels. Anchor labels are already absent from the fiber.

| Previous marks $r$ | New slots | Old slots | Coefficient of $\Psi$ before repeats |
|---:|---:|---:|---:|
| 4 | 4 | 1 | 96 |
| 5 | 10 | 5 | 840 |
| 6 | 20 | 15 | 4080 |
| 7 | 35 | 35 | 14490 |

Let $D$ be (1) at $r=h+3$, an upper bound at every step. In a class of size $s$, at least $(s-D)_+^h$ ordered choices result. Each counted set contributes at most $h!$ orders. Taking the largest class, $n_c(v)\le 8s$, gives
$$
 n_c(v)^h\le 8^h\left((2D)^h+2^hh!\,b^*_{h,N}(c,v)\right).
$$
Since $D=O_h(N^2)$ the resulting search costs
$$
 \boxed{\widetilde O\left(q+LN^{2h}+
         \max_{t,v}\sum_{c\in C_t} b^*_{h,N}(c,v)\right).}
$$
The $h=4$ cutoff is still $\lfloor q^{1/16}\rfloor$. At $h=3$ use 35 slots and $\lfloor q^{1/12}\rfloor$. These are statements for fixed $h$. Uniform identification and a uniform estimate on the residual are separate open problems. In particular the strengthened exclusion cannot discard a whole observed history because two slots of *one candidate* are related. It charges the cost of exceptional choices analytically. The algorithm keeps all viable candidates.

The [ordered choice proof](../../../lean/WalshSigns/Research/PaleyExtension.lean) takes the lower bound on available choices for each live prefix, distinctness of labels in each final list and membership of the unordered set among the counted sets as hypotheses. It proves both the lower count and the factorial bound. The [weighted trial proof](../../../lean/WalshSigns/Research/PaleyBranching.lean) then applies at $h=4$ with any exclusion budget $D$, including $363\Psi$ for the original rule and $14490\Psi+3$ here. The pole estimate and its interpretation for the Paley template are written arguments.

## The example at 16447

Here $q+1=64\cdot257$. For $(0,1,4707)$ and $Z=(787,1069,8821,9027)$ all four choices have signs $(-,-,+)$, the same [four-row data](residual.md) $(t,v)=(2054,2051,2051,2082,-33)$ and moving traces $(32,36,-212,32)$. Direct counting in [the witness check](witness.py) gives the 16 cell sizes in lexicographic order, with minus before plus,

~~~
1017 1040 1043 1012 1043 1012 1009 1048 1012 1043 1040 1017 1040 1017 1020 1034
~~~

The moving slots in the order of the [four rational maps](residual.md#keep-only-separated-configurations-in-one-sign-class) are

| $z$ | $j_1$ | $j_2$ | $j_3$ | $j_4$ |
|---:|---:|---:|---:|---:|
| 787 | 7790 | 5155 | 14419 | 31 |
| 1069 | 15956 | 13123 | 12001 | 13336 |
| 8821 | 9529 | 14620 | 5749 | 13403 |
| 9027 | 10158 | 10570 | 7506 | 5872 |

Even including the fixed invariant 1237, all 17 are distinct and no pair satisfies $\Phi_2$. The two degree-three relations in the follow-up check directly. With the [rational parametrization of the modular curve at 3](https://arxiv.org/pdf/math/0611041#page=18),
$$
     X=\frac{(t+27)(t+243)^3}{t^3},\qquad
     Y=\frac{(t+27)(t+3)^3}{t},
$$
$t=1082$ gives $(14419,12001)$ and $t=3318$ gives $(31,5872)$.

The proposed map $f(x)=(x-1069)/((2-1069)x-1)$ interchanges 0 with 1069 and 4707 with 787, fixing 1. It is an involution, since its nonsingular matrix has trace zero. Thus $J(0,1,4707,787)=J(1,4707,787,1069)=31$ and $J(0,1,4707,1069)=J(0,1,787,1069)=13336$. These are the only duplicates among the 70 slots. On the other two labels the images are 10192 and 6240. This explains two coincidences without proving the histogram equality from the symmetry.

There is also a **degree-two relation seen only in the larger test**. The subsets $(\infty,0,1069,9027)$ and $(0,4707,787,9027)$ give $\Phi_2(5013,2955)=0$. The fixed invariant and $J(\infty,4707,8821,9027)$ give a third degree-three relation, $\Phi_3(1237,16293)=0$.

## A boundary for the new exclusion

At the prime $34231\equiv7\bmod8$ take
$$
 c=7050,\qquad Z=(142,1772,3335,17189).
$$
All four have the same signs $(-,-,+)$ and $(t,v)=(4286,4273,4273,4273,31)$. **All 70 invariants are distinct.** Thus even complete level-one separation can occur in this residue class. Two degree-two pairs remain, $(9529,21708)$ and $(2551,25927)$. This configuration would already fail the moving-only test at level two. At $q=23971$, $c=7255$, $Z=(468,5135,8111,13079)$, the 70 are distinct, the 16 moving slots pass level two and the other slots introduce exactly one degree-two pair $(23917,3638)$. This exhibits a strict improvement of the whole test at a common cutoff.

At the small primes here the theoretical fourth-moment cutoff rounds down to one. Running the higher levels is a diagnostic. It also makes sense asymptotically to use $\max(2,\lfloor q^{1/16}\rfloor)$ in the bound for $q>3$.

## Check all slots and keep the history

[whole.py](whole.py) groups each common-sign separated set by the [free action](residual.md#a-free-action-explains-multiples-of-24) and checks the multiset of four-point invariants in all 24 frames. It counts each member at its own $(t,v)$. For level two use the [explicit polynomial](https://www.math.mcgill.ca/goren/CourseNotes/UnlikelyIntersections.pdf#page=14). For level three compute the gcd of the two monic quartics in $t$ obtained by clearing denominators in the displayed parametrization. This includes common roots outside the base field. Indeed the resultant vanishes on the classical modular curve over characteristic zero, has degree at most four in each variable, and has leading coefficient $729^3$ in $X$ from the product of the four roots of the second quartic. By irreducibility and degree four of the classical equation it is $729^3\Phi_3$ as an integer polynomial. The multiplier stays nonzero at these primes. Both constant terms are nonzero, so there is no root at zero.

For $h=3$, each entry below is **total / maximum at a single observed history**. The first column after the core uses just the 12 moving slots. The other three use all 35 slots. All require common signs.

| Core | Moving, level 1 | Whole, level 1 | Whole, level 2 | Whole, level 3 |
|---:|---:|---:|---:|---:|
| 8191 | 120 / 1 | 96 / 1 | 72 / 1 | 48 / 1 |
| 131071 | 120 / 2 | 120 / 2 | 120 / 2 | 120 / 2 |
| 524287 | 72 / 1 | 72 / 1 | 72 / 1 | 72 / 1 |

The $h=4$ count is already zero with 16 slots at level one on these three cores. The positive triple counts are a reason to retain the maximum-over-histories target even where a geometric vanishing statement looks plausible. For the sweep below each row represents 24 frames. The last two columns count unordered pairs of **distinct values** among the whole set satisfying the indicated polynomial. They are computed independently of whether level one passed.

| Core | Distinct out of 70 | $\Phi_2$ pairs | $\Phi_3$ pairs |
|---:|---:|---:|---:|
| 2243 | 67 | 19 | 7 |
| 2411 | 68 | 11 | 7 |
| 4507 | 67 | 13 | 6 |
| 8819 | 70 | 3 | 6 |
| 9203 | 67 | 8 | 1 |
| 9539 | 68 | 8 | 2 |
| 16447 | 68 | 1 | 3 |
| 18211 | 70 | 2 | 2 |
| 23971 | 70 | 1 | 0 |
| 34231 | 70 | 2 | 3 |
| 47951 | 69 | 2 | 0 |
| 49367 | 70 | 1 | 1 |

The [matched sweep](verification.md) includes every prime $19\le q<50000$ with $q\equiv3\bmod4$. Its first stage reproduces the supplied report's 174 of 277 fields with separated four-sets before the sign test below 4000 and 137 of 169 in the later $7\bmod8$ range below 10000. Matching the ranges changes the picture.

| $q\bmod8$ | Primes | 16 distinct, any signs | 16 distinct, common signs | 70 distinct, common signs | All 70 through level two, common signs |
|---:|---:|---:|---:|---:|---:|
| 3 | 1293 | 513 | 8 | 3 | 0 |
| 7 | 1287 | 686 | 4 | 2 | 0 |

Every entry counts primes with at least one example. At the five cores $8819,18211,23971,34231,49367$ passing the 70-slot level-one test, the respective maxima at a single observed history are $1,2,1,3,1$. At 49367, for example, the frame $c=132$, $Z=(8673,29927,33565,43922)$ has just one degree-two pair among the 70, $(22538,22495)$. The zero at level two is finite evidence only. A distinct [reverse-incidence test](peeling.md) still applies even if whole-configuration separation survives.

## Two targeted controls above the sweep

These are individual examples from a sign-filtered search. No completeness claim above 50000 is needed. The [direct replay](witness.py) checks every column.

* At $q=62039$, $c=10191$, $Z=(15379,31557,48709,52126)$, the signs are $(+,-,-)$ and the history is $(7802,7712,7739,7769,-217)$. All 70 values are distinct. The sole degree-two pair $(28379,56967)$ is already among the moving slots. No degree-three pair occurs.
* At $q=76679$, $c=9802$, $Z=(18757,51875,53209,75599)$, the signs are $(-,-,-)$ and the history is $(9560,9614,9565,9603,23)$. **All 17 fixed and moving slots pass through level three.** The whole test has just one failure, $J(\infty,1,51875,75599)=J(9802,18757,51875,75599)=11526$. The ordered cross-ratios are $70886$ and $63062$, related by $x\mapsto x/(x-1)$. There are no pairs of distinct values at degree two or three. Here the theoretical cutoff $\lfloor q^{1/16}\rfloor$ has reached two. The extra four-point subsets therefore matter even at that cutoff.

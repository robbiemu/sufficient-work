# Which extra measurements actually matter?

The worst-case [three-query result](three-queries.md) concerns a service supporting every mixture and arbitrary admissible candidate geometry. The measured panels also support a sharper, **instance-specific** calculation. A request identifies two 16-element subsets of 64 candidates. It asks whether the two full-gradient centered updates are defined and have cosine at least $4/5$.

| Public menu | Number of requests | Always yes | Always no | Either answer possible | Fixed scalar measurements across panels |
| --- | ---: | ---: | ---: | ---: | ---: |
| Distinct archived list pairs on four rays | 2,040 | 793 | 5 | 1,242 | 2,558 |
| Five mixtures per panel with the full list revealed, counting each possible full mask | 1,141 | 1,097 | 0 | 44 | 104 |
| Same, imposing the recorded input identities | 155 | 111 | 0 | 44 | 104 |

The first row counts each ordered pair once per panel. The last two rows enumerate possible masks on **130 requests**, whose reference selections must come from the same completion that generates the update. They include 24 requests with ambiguity. The three studies have different menus. The measurement counts are sums of separate minima with one sketch per panel. The respective maxima per panel are 230, 23 and 23.

## Information contract

The public data are the [entry boxes](../plans/robust-rays.md) of relative radius $1/1024$, the supplied masks or [order protocol](../plans/rerank.md) and, in the third row, [known repetitions](../span/qwen-classes.json). All positive semidefinite completions compatible with these data are allowed. The first row imposes no score conditions. Each of the other rows only asks for the answer when the full mask is correct for the given mixture. The readout proposal is supplied. No particular orthogonal block, anchor or parameterization is promised.

At design time choose a **fixed list of linear functions** of the candidate Gram from those public data, before learning its true entries. At query time one can even give the decoder the true candidate squared norms, query dots and query Gram in addition to the masks. The optimum counts are the same. Coefficients selected after seeing the exact observations would be a different design problem. Conditioning the queries on a supplied mask is essential. No linear-sketch bound here pays for discovering that mask.

Count exact real replies. They can be squared norms of weighted gradient sums. A decoder can use arbitrary nonlinear operations. An encoder having unrestricted access to the Gram can instead answer all listed questions before discarding it and save one bit per ambiguous pair. This is a legitimate alternative. The result is neither a lower bound in bits nor a reason to pay for a linear encoder when stored answers suffice.

## The rank rule

For $c=\mathbf1_S-\mathbf1/4$, $d=\mathbf1_F-\mathbf1/4$ write $X=c^\top Gc$, $Y=d^\top Gd$ and $Z=c^\top Gd$, where $G$ is the candidate Gram. For every variable pair form
$$
                   cc^\top,\qquad dd^\top,\qquad (c-d)(c-d)^\top .       \tag{5}
$$
A basis chosen from all these matrices suffices. Recover $X,Y,X+Y-2Z$ linearly and test positivity, the sign of $Z$ and $25Z^2\ge16XY$. Constant answers need no measurement. Denote this upper rank by $r_+$.

Here are sufficient hypotheses for a matching lower bound. They need a check per pair, possibly on different true observations.

1. On some compatible fixed values of the 330 entries, let the off-diagonal dots of the free candidate residuals vary in a relatively open set. These residuals are orthogonal to the query span. Identify repeated rows, drop classes pinned to a query, and combine the corresponding coefficients before varying the dots. Use an open region of positive definite residual Grams with fixed positive diagonal. All public and revealed scores on this region stay the same.
2. On this region the triple $(X,Y,Z)$ can vary in three independent dimensions, with strictly positive $X,Y$ and strict examples on both sides of $Z=\rho\sqrt{XY}$, $\rho=4/5$. Use a convex region, so its image contains an open piece of this surface.
3. Restrict (5) to variations of these free off-diagonals, with the same free classes for all pairs in a panel. Denote the resulting rank by $r_-$. Here $r_-=r_+$.

**Necessity.** Any direction invisible to the sketch on this subspace must be tangent to every point of that open piece. A transverse motion in opposite signs gives different answers with the same observations. Writing $(u,v,w)$ for the induced change of $X,Y,Z$ gives
$$
 w-\frac\rho2\left(\lambda u+v/\lambda\right)=0,\qquad
                   \lambda=\sqrt{Y/X}.
$$
This holds through an open interval. Multiplication by $\lambda$ gives a quadratic identity forcing $u=v=w=0$. The kernel must therefore annihilate all three functionals of each pair. Taking their joint span gives the lower bound $r_-$. Different public requests need not be simultaneously ambiguous at one completed Gram. The kernel being tested is fixed.

In the unrestricted service every coefficient vector in (5) is centered. Restriction to off-diagonals is injective on centered symmetric matrices because a diagonal matrix with zero row sums vanishes. Each distinct pair gives rank three since its two centered vectors are independent. Indeed the only nontrivial negative collinearity would require complementary sets, excluded here. In the identity service the only variable pair involving a repetition is on `formal_logic`. Among its free classes are a common winner, common loser and switched candidates. Products on off-diagonals span the three moment coordinates. For example two independent class coefficient pairs each occurring twice give the two pure squares and a mixed product in that basis. The [rank check](linear.py) also verifies the lower and upper ranks agree panel by panel.

### If the request is named first

For each variable pair in the table, **three** adaptive scalar linear measurements are necessary and sufficient in the worst case. For the lower bound, take an affine three-dimensional slice on which $X,Y,Z$ are coordinates near the threshold. The first nonconstant linear coefficient is nonzero on some radial vector $(X,Y,\rho\sqrt{XY})$ there. The two-sided kernel argument in [Section 4](three-queries.md#4-even-adaptive-measurements-cannot-save-a-coordinate) on this one comparison forces the null direction after two measurements to be radial, a contradiction. Access to exact paid entries does not help because the argument is inside their fiber.

For an oracle returning just **one pairwise dot per call** it can take all 2,016 free candidate dots for one answer, even adaptively and with exact paid entries. For a free pair $i,j$ the derivative of the threshold margin in that entry is
$$
 c_i d_j+c_j d_i-\rho(\lambda c_i c_j+d_i d_j/\lambda).
$$
Each combined class coefficient is nonzero here. Thus for every free pair this expression vanishes at only finitely many positive ratios. At a boundary point avoiding their finite union, omitting even one dot permits a strict sign change with all returned entries fixed. Equality counts as success. If desired, start sufficiently close on a strict side so that every unqueried single dot can still flip the answer. Known identical inputs on the `formal_logic` case leave 62 free residual classes and change the count there to $\binom{62}2=1,891$. Knowing the query entries determines all remaining dots involving query classes. This individual-entry lower bound does not apply to a linear combination of dots.

## How the hypotheses were checked

The [archived box audit](../reviews/robust-all/review.md) guarantees 793 and supplies a strict failure on each other pair. To find a passing companion at the same observations, orient free residuals on a line. Use positive signs on switched candidates and common winners and negative signs on common losers. The [checker](linear.py) bounds each resulting weighted sum outward and adds the fixed projected moments. On 1,242 pairs the smallest certified passing lower bound, rounded down, is 0.882515. It retests the failing construction on the same observations. The paired masks in the second and third rows use the [reselected witnesses](../reviews/order-directions/review.md) by the same argument.

If the residual squares are positive, mix each example slightly with the diagonal residual Gram. This gives a positive definite residual Gram and retains the strict sign. With an unforced zero residual in `formal_logic` the witnesses use the original entries. First increase all candidate squared lengths by a sufficiently small common fraction within the box, preserving every full order, and add that positive diagonal increment to each example. With the identity promise instead, candidate 8 is a fixed query vector, and candidates 2 and 18 are tied into one free vector. The same argument takes place on distinct free classes. Strictness and continuity are used here. No claim concerns the exact radius-zero box for a query-pinned row.

**The five remaining pairs are forced failures.** They all occur on `moral_scenarios`. For any coefficient vector $f$, choose a query coefficient $u$ using the recorded fits and decompose
$$
 \Big\|\sum_i f_i g_i\Big\|^2 =
     2 u^\top\sum_i f_i D_i-u^\top H u
     +\Big\|\sum_i f_i g_i-Q u\Big\|^2 .
$$
Here $Q$ has the four true query columns, $H=Q^\top Q$ and $D_i=Q^\top g_i$. Bound the first terms over every entry box. Use zero as residual lower bound and the squared sum of the [individual residual bounds](../span/diagnostic.py) weighted by $|f_i|$ as upper bound, with $u$ the corresponding linear combination of fits. Apply this to $c,d,c+d$ to get $X\ge x>0,Y\ge y>0,X+Y+2Z\le h$. Thus cosine is at most $\max(0,h-x-y)/(2\sqrt{xy})$. The largest outward upper bound for these five is 0.707758. Removing an adverse witness by enforcing cropped identities alone would not make these supplied pairs safe. The reselected menu is different.

## Replaying and using the menus

Run `python3.11 -B artifacts/tc-followup/information/linear.py` and compare with the [transcript](linear.txt). It reads the [paid measurements](../span/rays.json), [fixed-pair certificates](../span/regions/), recorded identities and [reselected sets](../span/order-range.json). The constant yes labels use the earlier proofs, so verify those replays too. Each panel stands alone.

The [output](linear.json) specifies the norm probes as `atoms`. A pair `[mask,0]` means $4\mathbf1_S-\mathbf1$, and two nonzero masks give $\mathbf1_S-\mathbf1_F$. These conventions rescale (5). Store replies at zero-based `basis` indices. Each `aliases` entry gives the linear combination of basis replies for a remaining atom, with exact rational weights. For example two distinct pairs on panel 5 give the same squared difference, saving one scalar. On panel 15 five relations save five.

For the lower rank the verifier uses the Frobenius Gram of the restricted outer products. Its entries are $(u^\top v)^2-\sum_i u_i^2 v_i^2$ after collapsing classes. Nonzero pivots modulo 65,537 certify independent integer rows. A proposed dependence is accepted only if the **full** real symmetric matrices satisfy it, by checking a squared Frobenius norm of zero over rationals. Taking $a$ distinct atoms gives $O(64a^2+a^3)$ arithmetic for forming and eliminating this matrix, plus the exact dependence checks and earlier proof costs. With relation support sizes $s_i$, the latter take $O(64\sum_i s_i^2)$ rational operations. This excludes collecting or certifying the input entries and evaluating the requested weighted gradient sums. A rank bound alone gives no runtime advantage.

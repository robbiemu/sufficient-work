# When can the best error be approached without reaching it?

A two-bit example separates existence from accuracy. Take two positive inputs of equal probability with inner width three. Both second products have rank three and distinct column **and** row spaces. Both first products have rank two, with planes meeting in one line. At two bits, four Cartesian message cells suffice for arbitrarily small total error. **Eight** are required to get precisely zero. This survives free joint encoding and reallocation of the fields.

[Explicit matrices](../shared/theory/matrix-threshold.md#two-draws-at-two-bits) · [Full statement and proof](../shared/theory/matrix-threshold.md) · [Independent counts](../reviews/mat-count/review.md) · [Independent budget argument](../reviews/mat-budget/review.md) · [Checks](../shared/theory/check_matrix_threshold.txt)

## A sharp threshold

The sender sees $X,Y_1,Y_2$ jointly and may randomize. Three fixed finite books of sizes $a,h,q$ contain matrices $U,V,W$ with real entries. Use the **same** $U$ in $UV,UW$. Charge all $ahq$ cells including unused triples, with $ahq\le2^b$. Book storage and precision are separate. The theorem assumes no uniform bound on entries. Use expected squared Frobenius errors on a finite source.

Take $m$ output rows, inner width $k$, first width $n_1$ and second width $n$. Require second rank $k$ and first rank $r\ge1$ on each draw. If $r=k$, simultaneous zero is attainable whenever approachable. For $r<k$, prescribe one or two first row spaces of dimension $r$, let $d$ be the dimension of their sum, and set $u=[m=k]$, $v=[n=k]$. These are the first capacities and integer rates admitting **some** source with approachable yet unattainable simultaneous zero.

| Position of the first spaces | First capacity | First bit rate |
|---|---:|---:|
| Distinct and contained together in a $k$-space | $(2+u)(2+v)$ | $2+u+v$ |
| Equal, or $d>k$ | $2(2+u)(2+v)$ | $3+u+v$ |

Below the threshold that failure is impossible. At every integer rate from the threshold up there is a witness, which can depend on rate. If each prescribed space contains a strictly positive vector the sources can have strictly positive entries. The decoder can still use both signs.

In the example $m=n=4,k=3,r=2,d=3$. Two shared words and two second words are forced by the distinct second column and row spaces. Their full rank makes each shared map injective. An exact first product would then need two different first words. Along an approximating sequence one can instead map a single first word by two increasingly singular changes of coordinates and invert them for the second task. The decoder entries need not converge. Replacing the first planes by equal planes or by two planes spanning four dimensions raises the first possible failing rate from two bits to three.

## What the budget statements cover

For the rate-indexed examples the second output can be kept exact while the first loss tends to zero. For every nonnegative second budget the first infimum is therefore zero. [The six cases](../shared/theory/matrix-threshold.md#all-second-budgets-at-the-indicated-integer-bit-rates) identify when it is actually achieved for the lower-threshold family. The higher-threshold lift uses the [vector construction](../shared/theory/shape-rate.md). One case has an **open** cutoff. At a particular positive allowance no code has exact first output, yet every strictly larger allowance permits it. Projection onto alternative row and column spaces can also favor different bit splits.

This classifies first failure of simultaneous zero with the prescribed ranks and spaces. Arbitrary positive optimal errors on arbitrary sources require more information. For a given assignment, [a linear compatibility test](../shared/theory/matrix-threshold.md#a-linear-test-for-an-assignment) can check exactness by propagation along components with full-rank second targets, intersections of lifted row spaces and elimination. A naive search would repeat these tests for every allocation and deterministic assignment of atoms. Randomization cannot improve simultaneous zero. No cheap test of all assignments or hardware saving is claimed.

For a **positive** first infimum with several specified missing minima, see [the fixed-size product construction](../shared/theory/forced-budgets.md). For a positive four-draw example with an entire interval of missing minima see [the three-bit example](bit-budgets.md). Fixed representable codebooks in the [measured W4A8 task](shared.md) always admit optimizers at feasible budgets.

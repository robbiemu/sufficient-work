# Fixed linear measurements for the paid menus

**The fixed minima are 2,558, 104 and 104.** This internal Codex review supports the [rank argument](../../information/rank.md) at the [pinned revisions](inputs.sha256). The [submitted checker](../../information/linear.py) reproduced its transcript and stored menus byte for byte. The [independent calculation](check.py) checked the following counts with one sketch per panel.

| Service | Always yes | Always no | Variable | Atoms | Rank | Largest panel rank |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Archived pairs | 793 | 5 | 1,242 | 2,567 | 2,558 | 230 |
| Full mask supplied | 1,097 | 0 | 44 | 111 | 104 | 23 |
| Full mask and identities | 111 | 0 | 44 | 111 | 104 | 23 |

## Checking both sides of the threshold

I replayed [archived labels](../robust-all/review.md) and [mask attainment](../order-attainment/review.md). The checker reuses the archived box arithmetic and the [direction review](../order-directions/review.md) routines for score comparisons, perturbed entries and span approvals. The ten signed corner proposals are checked against all entry bounds. For each variable pair the two completions share the same 330 entries. Every variable reselected mask follows from those entries with the stated ID priority.

Take residual lengths from the exact query projection. In the adverse construction, the weighted common lengths and the absolute target shift close a polygon after combining equal rows. Switched rows point in opposite directions. In the companion, rows selected by either mask point one way and all others point the other way. Outward intervals reproduce every companion floor in millionths.

To check interiority explicitly, replace each free residual Gram $R$ by $(1-t)R+t\operatorname{diag}(R)$ with $t=2^{-20}$. When unrestricted row 8 on `formal_logic` has zero residual, also add $t n_i$ to every candidate diagonal, keeping the query projections. This stays in the box and scales the full scores uniformly. With identities, candidate 8 equals query 67 and rows 2 and 18 form one free class. The added diagonal is strictly positive on every free class. The [transcript](check.txt) bounds the two mixed cosines on opposite sides of $4/5$ for all 1,242 archived variable pairs and all 44 variable masks in each reselected service.

For the five `moral_scenarios` negatives, 48-bit fits and 96-bit root intervals give bounds $L(w),U(w)$ on the squared update norm. The lower bound discards the squared fitting residual and the upper uses the triangle inequality. With $X\ge L(c)>0$ and $Y\ge L(d)>0$, the submitted sum argument gives the same five ceilings, at most 0.707758. Independently, $4Z\le U(c+d)-L(c-d)$ lowers the largest ceiling to 0.677492.

## Necessity and sufficiency

For every variable pair the free class coefficient pairs $(c_i,d_i)$ have nonzero entries and at least three distinct ratios. Choose three such directions. In a basis formed by the first two, the third has both components nonzero. The three symmetric products thus span the symmetric two-by-two matrices. Varying just these dots gives local coordinates $X,Y,Z$ on a slice through the threshold, reached between the two positive definite examples.

At a threshold point $x(1,\lambda^2,\rho\lambda)$ with $\rho=4/5$, an invisible change $(u,v,w)$ must satisfy $2\lambda w=\rho(\lambda^2u+v)$ or a small step changes the answer. An interval of $\lambda$ forces all three changes to vanish. Each panel's fixed kernel therefore annihilates every required moment, even when the compatible observations differ between masks.

Direct elimination of the proposed basis on the free off-diagonals modulo 3 gives every reported rank. Every alias holds entry by entry over the integers after clearing denominators, including diagonals. For example, panel 5 atoms 56 and 64 both add IDs 0, 4, 23, 38, 42 and remove 8, 43, 48, 50, 63. The same squared difference serves both.

For a named variable pair, let $A$ be the first nonconstant measurement on the slice, dropping its affine offset. Choose a boundary point $T$ with $AT\ne0$, possible by the quadratic parametrization. On that reply the second coefficient is fixed, yet $x=AT/A(1,\lambda^2,\rho\lambda)$ traces the boundary for an interval of $\lambda$. The two measurements have a nonzero common kernel, contradicting the same identity. Three squared norms suffice.

For individual dots, each coordinate direction has $u=2c_i c_j\ne0$. Choose a boundary ratio avoiding all finitely many derivative zeros. Omitting any free dot there allows an unseen change of answer even adaptively. With the exact entries given, all 2,016 free dots suffice and can be necessary. The tied `formal_logic` Q4 case needs $\binom{62}{2}=1,891$.

## Scope and replay

Among 130 requests, 24 admit both directions in each service. Only 10 and 8 respectively have multiple possible full masks. Choosing coefficients *after* learning the true paid entries would fix one mask per mixture, so three probes per ambiguous request would cost at most 72 across panels. The fixed design bound alone leaves mask discovery, nonlinear storage and the cutoff savings criterion of [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open.

Run from the repository root with Python 3.11.15 and the standard library. These checks use the small receipts only.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/rank-menu"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
for p in robust-all order-attainment
do
  python3.11 -B "$x/reviews/$p/check.py" | cmp - "$x/reviews/$p/check.txt"
done
python3.11 -B "$x/information/linear.py" | cmp - "$x/information/linear.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

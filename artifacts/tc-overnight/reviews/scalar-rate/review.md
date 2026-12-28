# Independent review of the two-bit scalar boundary

**Verdict.** I support the [revised scalar result](../../shared/theory/scalar-rate.md) under its fixed-decoder hypotheses. The [input hashes](inputs.sha256) pin the version reviewed on base `40977a9`. The only change from the first draft I checked fixes the first witness's book-size notation. I verified this by reversing that substitution and comparing hashes. The [supplied check](../../shared/theory/check_scalar_rate.py) reproduced its [transcript](../../shared/theory/check_scalar_rate.txt) byte for byte. I found no outstanding proof or replay issue.

This establishes a sharp failure of existence when the fixed rate can be freely divided among scalar books. It applies to the specified finite laws at each integer $b\ge2$, for joint or local encoders, deterministic or randomized. The existence statement through one bit extends to arbitrary finite scalar laws. In sum units the first optimum is 8 at $E=0$ and zero at $E\ge C$. At $0<E<C$ the infimum is zero and unattained. The exact capped formula covers every feasible budget when $A^2\ge10000c^2H$. The counterexample uses zeros and a law that depends on the rate. The result leaves the general shared-product problem, changes to decoder information, and precision costs open.

## Proof checks

* **Small rates.** Finite support makes the rule sets compact. Shared randomness gives a convex hull of finitely many deterministic local tables. Independent local randomization gives a continuous image of finite probability simplices. On every message of positive limiting mass, bounded squared losses bound both predictions. At most one field varies, so the limiting used rows have rank at most one or share one constant coordinate. Copying any used row fills empty rows and preserves realizability, including the all-zero case. Dropping terms of vanishing mass can only decrease the limiting losses.
* **Splits and budgets.** At $q\ge2$ even the best individual first choices put two distinct targets at one value, costing at least $4^2/2$. At $q=1$ exact second recovery forces the low weight to vanish. The three local witnesses give sum errors $(8,0)$, $(16c^2/A^4,32c^2/A^4)$ and $(0,C)$. At two bits the first witness predicts 2 on both first targets 0 and 4, explaining the 8. The only repeated first private input is $Y_1=1$ on those two draws. Each proposed assignment respects that tie.
* **Extraction.** Wordwise absolute values respect the cap and decrease or preserve each squared residual. Compactness gives a capped optimizer. Below $E_0$ the two exception bounds add to $8/9+1/16<1$. Above $E_0$ the second witness fits and $1-C/C'=1/(4H-3)>1/(8H)$. Either argument covers equality. Extraction supplies one table for the same books. It need not preserve the original budget. The best constant second prediction costs $32K/(K+2)>C'$, even at $H=2$, forcing two weights and a nonzero second word.
* **Ratio direction.** The small-error ratio intervals separate already at $a_0=4$, $R=32$. In the other range two positive labels sharing a first word have prediction ratio $\rho\ge8H$. The low first target is the larger one. Its second target is zero, so least squares minimizes $(t-4)^2+\rho^2 t^2$ for that pair. The resulting $16\rho^2/(1+\rho^2)$ exceeds the two-high bound $16(\rho-1)^2/(1+\rho^2)>C'$. Thus $h\ge H$ and the split is forced.
* **Dominance.** In the second range the private word shared by zero and a positive label forces $z\le\delta/(4-\delta)$, allowing $z=0$. Since $8z<1/H<4-\sqrt{C'}$, high draws require the larger weight. In either range, smaller-row high words predict below 1, more than 3 from every high target. A low word fitting $c$ on that row overshoots it on the larger row. If it fits $c$ on the larger row, the low draw can choose either row and the largest word is best within each. The zero draw can use the smallest word even at $z=0$. These comparisons apply to every original message. Only the low row probability can remain relevant, and the local weight sender can implement it.
* **Reduction and accounting.** The least-squares choices for the shared second word and the zero/high first word simultaneously fit with larger weight $A$. The remaining product lies in $[0,A^2]$. Minimizing its affine-in-probability objective gives a concave function, so an endpoint suffices. At $z=0,\tau=1$ the low cost is $c^2$ regardless of the product. The compact minimum is positive for $E<C$, since zero cost requires $z=\tau=0$. Enlarging the cap to include any proposed finite books proves nonattainment for $0<E<C$. Each of the two candidate splits uses $H+3$ entries and $b$ bits even with fieldwise rounding. Given $K,c,E,A$, the number and degree of the rational pieces are bounded independently of $H$. Materializing the books takes $O(H)$ arithmetic operations. These counts exclude bit complexity.

## Transition checks

Write $M=A^2$, with the law fixed. At small budgets the unconstrained stationary point in $T=Mz$ lies between $c-16c/M^2$ and $c$ by substitution and strict convexity. At $E=32t^2/M^2$, the upper endpoint is $t/\sqrt{1-2t^2/(KM^2)}$. This verifies the small-budget limit and shows why $t=c-1/A$ gives total first loss of order $A^{-2}$ while $t=c$ allows order $A^{-4}$.

For $E_0\le E<C$, a competitive choice has $z=O(1/M)$. The deterministic low residual forces $Mz\ge c-O(1/M)$. On the other branch $1-\tau$ stays bounded below because $\alpha(E_0)>0$, and $\tau\ge1-\alpha$. The unconstrained quadratic lower bound therefore retains relative accuracy even as $1-\alpha$ vanishes. This supports the uniform minimum of the two scales.

One useful boundary case takes $\eta=A^{-4}$, $\alpha=1-\eta$, $z=\eta$, $\tau=\eta/(1-\eta)$ and $m=c$. Then $s=1-\eta$ and the first loss is

$$
c^2\eta-\left(c^2-\frac{16}{1+\eta^2}\right)\eta^2<c^2\eta .
$$

Thus the exact value can improve on the $z=0$ bound even where the asymptotic estimate is sharp. Any deterministic choice costs at least $\min\{8,c^2/4,4c^2\eta/(1+c^2\eta/4)\}$ by splitting at $z=c/(2M)$. This exceeds the displayed loss, giving a strict benefit from randomizing one input.

## Reproduction

This review was performed by an independent Codex agent with Python 3.11.15 and its standard library. The [separate rational probe](check.py) checks splits through eight bits, tests every action and product sign on 64 perturbed tables, encloses 24 small-budget optima using the reduction and tests 18 mixed witnesses. At each witness it verifies a positive price making each used message minimize first loss plus price times second loss. This certifies joint randomized optimality at those fixed books. The continuous search across books rests on the proof. See the [expected output](check.txt).

From the project root after placing this directory under `artifacts/tc-overnight/reviews/scalar-rate`, run

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
s=artifacts/tc-overnight/shared/theory
r=artifacts/tc-overnight/reviews/scalar-rate
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$s/check_scalar_rate.py" | cmp - "$s/check_scalar_rate.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
```

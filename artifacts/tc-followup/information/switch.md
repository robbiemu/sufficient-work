# Buy one squared norm on just the rows that change

When two lists replace four of sixteen winners, their **difference** depends on eight rows. In contrast, computing either centered mean directly involves all 64. How much can a measurement of those eight rows settle?

On [2,040 archived pairs](../plans/direction-information.md), one extra squared norm with relative error radius $1/1024$ raises certified centered directions from **793 to 1,386**. Every one of the 649 remaining ambiguous pairs admits two completions on opposite sides of 0.8 at exactly the same true paid entries and with exactly the same switched rows within that pair. On these requests a sharper calculation on the same information could not have approved another direction. Five further pairs are forced failures even before the extra measurement. All counts use supplied sets. Generating scores, proving error envelopes and learning what happens after training are separate tasks.

## The test

Write candidate gradients as columns of $G$. As in the [paid model](rank.md), let $c=\mathbf1_S-\mathbf1/4$, $d=\mathbf1_F-\mathbf1/4$ and $x=Gc,y=Gd$. Put $\rho=4/5$, $K=1-\rho^2$. Acquire
$$
 V=\|x-y\|^2=\Big\|\sum_{i\in S\setminus F}g_i-\sum_{i\in F\setminus S}g_i\Big\|^2 .
$$
For recorded squared norm $V_0$ require $|V-V_0|\le e V_0$. In this experiment $V_0$ comes from the [checked numerical Gram](../reviews/qwen-angles/review.md). The two error allowances are contracts, with the numerical reference itself feasible.

At any $1/2<\lambda<2$ use $a=1-\rho\lambda$, $b=1-\rho/\lambda$ and $A=a+b>0$. Then
$$
 \|a x+b y\|^2-KV=A(2x^\top y-\rho(\lambda\|x\|^2+\|y\|^2/\lambda)).
$$
If a lower bound on the first squared norm exceeds $K(1+e)V_0$, AM–GM gives defined updates and strict success. For $\lambda=1$ this reduces to a lower bound on $\|x+y\|^2$ exceeding $9(1+e)V_0$.

For $s=ac+bd$, a proposed query coefficient $u$ gives the lower bound
$$
 \frac{(\max(0,|u^\top\widehat D^\top s|-|u|^\top E_D^\top |s|))^2}
 {u^\top\widehat H u+|u|^\top E_H|u|}.
$$
Here $\widehat D$ has candidate dots as rows, $\widehat H$ is the symmetrized query Gram and the $E$ matrices round their entry radii outward. Bound the squared projection on the indicated query combination by Cauchy–Schwarz, using zero if the denominator is nonpositive. Take $u$ to be the sum of the [rounded fits](../span/diagnostic.py) weighted by $s$. Every choice gives a valid check over the whole box.

[The implementation](switch.py) starts with 1. It also tries prospective stationary maxima of the nominal projected squared norm. With the projected moments $X,Y,Z$ for the two lists, the derivative has the sign of
$$
 4X\lambda^4-5(X+Z)\lambda^3+5(Y+Z)\lambda-4Y .
$$
Look for exact zeros on the interior grid of spacing $1/32$ and positive-to-negative changes across adjacent samples, taking 24 bisections for each bracket. All decisions use rationals. The search need not find every maximum. Its complete list of trials and strict cutoffs uses the masks and boxes alone. A zero or inconclusive margin falls back.

## Measured comparison and row counts

The first two columns count new positive certifications. They exclude the 793 already approved and the five known failures. The 1,242 remaining pairs include 937 actual passes. [Full transcript](switch.txt) · [Per-request answers](switch.json)

| Extra error | Trial 1 | Including further trials | Post-screen unknowns | Rows with fallback, trial 1 | Rows with fallback, all trials |
| --- | ---: | ---: | ---: | ---: | ---: |
| Exact | 577 | 594 | 648 | 46,478 | 45,542 |
| $1/1024$ | 577 | 593 | 649 | 46,478 | 45,592 |

There were zero wrong approvals against the numerical Gram. The lowest measured cosine among new approvals was 0.8598386349. The additional tests run on the first 1,242 failures of the original positive and negative prechecks. Precomputing every cutoff used 2,278 scalar trials and short-circuit decisions inspected 1,701. The difference costs 11,116 row returns in total, from 2 to 22 per request. At $1/1024$ the remaining 649 fallbacks add 34,476 rows when switched rows are retained. The 344 measured successes left unapproved by this rule are the price of the worst-case test on these data.

A direct check of all 2,040 centered pairs independently costs 130,560 rows. Applying the same zero-extra-information tests first reduces this baseline to **79,488**. On a single use the selective rule needs row gradients, formation of one difference and its squared norm, and on refusal the direct centered comparison with reuse. A negative certificate counts as a resolved direction question. If a caller additionally requires executing the full update after a known failure, charge it separately. The comparisons exclude the common earlier 330 measurements, menu construction and validation. For repeated access, retaining the 64 gradients or their Gram once per panel, or computing exact answer bits at acquisition, could cost far less. This accounting gives no measured speedup. The replays consume small saved summaries. They do not time new model scoring or a difference kernel.

## Why the refusals are unavoidable on these inputs

This [later test](../plans/difference-price.md) keeps the original screen fixed. Use the true paid entries at the center of their boxes or a verified perturbation, keeping $V$ at the recorded value whenever possible. Let $p,q$ be the projections of $x,y$ on the query span. The hidden difference has squared length
$$
 R=V-\|p-q\|^2>0 .
$$
For each candidate residual its length is fixed by the Schur complement. A list of scaled lengths has attainable planar sum lengths $[\max(0,2\max r_i-\sum r_i),\sum r_i]$, by [polygon addition](../probes/completion.md). The switched lengths can form a signed difference $w$ with $\|w\|^2=R$. The common residuals, including their coefficients, can form any vector of length at most $U$ here, where $U$ is an inward sum of their lengths. Their polygon lower endpoint is zero.

Let $v_1,v_2$ be the two unweighted switched sums with $v_1-v_2=w$. Their contribution to the midpoint is $(v_1+v_2)/4$. Target a hidden midpoint $hw$ by adding a suitable common residual. Then the actual angle uses
$$
 X=\|p\|^2+(h+1/2)^2R,\qquad
 Y=\|q\|^2+(h-1/2)^2R,\qquad Z=p^\top q+(h^2-1/4)R .
$$

* If $|h|\sqrt R+\sum_{\rm switched}r_i/4\le U$, the construction works for any switched rows realizing the stated difference. This suffices for both signs in 631 cases with the larger allowance.
* For the remaining 18, choose sums $v_1=\alpha w$, $v_2=(\alpha-1)w$ and check their individual length intervals. For each proposed $h$ require $(h-(2\alpha-1)/4)^2R\le U^2$. Fix the individual switched rows in one realization of those sums. Only common rows need change between answers.

[The checker](switch_witness.py) uses a scalar bisection to suggest a bad $h$, then tests the actual squared lengths and threshold in rational arithmetic. It tries large displacements for success. On four difficult cases it changes the paid entries within the box using the signs of a trial projection, verifies every interval and residual, and repeats. The signs are proposals only. The [649 witnesses](switch-witness.json) have adverse cosines below 0.799922 and passing cosines at least 0.805196. In 648 cases the extra measurement is exact. At panel 8 the upper endpoint $(1+1/1024)V_0$ gives a failure even though using $V_0$ exactly certifies success. [Transcript](switch-witness.txt)

These are feasibility witnesses, without a claim of minimum cosine. Every refusal means the **recorded** information allows opposite answers. The witnesses need not keep the numerical reference's exact unrounded score table, hidden network equations, or the particular switched rows of that reference. Forcing the actual returned switched rows could resolve further cases.

Run both commands from the repository root with the [prior menu](linear.json), numerical summaries and assertions. Each checks its saved output. Re-run the [basis calculation](rank.md) first if the earlier certificates have not been checked.

~~~sh
python3.11 -B artifacts/tc-followup/information/switch.py
python3.11 -B artifacts/tc-followup/information/switch_witness.py
~~~

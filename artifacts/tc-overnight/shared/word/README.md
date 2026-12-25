# A one-bit decoder with no best code

The four equally likely draws are $(0,2,0)$, $(1,4,0)$, $(4,2,1)$ and $(4,2,2)$. The target pairs are $(0,0),(4,0),(8,4),(8,8)$. The decoder stores two public scalar words for each of three fields. Each draw sends one bit per field. The first field decodes to a **single shared weight**. Multiply it by each of the two other decoded scalars. The two objectives are the mean squared errors, with separate losses for the two products.

For every strictly positive budget on the second error the first infimum is zero. The following exact numbers specify when it is a minimum.

| Who chooses the bits | Minimum first error at zero second budget | Least second budget allowing zero first error |
|---|---:|---:|
| Separate senders, one local input each | 4 | 2 |
| Joint sender | $10/3$ | $4/3$ |

Below zero the second budget is infeasible. Strictly between zero and the right column, **every feasible code admits a strictly better one**. Even with randomized assignments and arbitrary finite real words, minimizing over codes cannot always give an attaining construction. The written [exact budget calculation](../theory/exact-faces.md) also treats other alphabet sizes and the [scale test](../theory/scale-graph.md) gives the asymptotic cost of bounding the words. Only the displayed instance and its budget law are formalized here.

## Proof map

| Formal statement | Meaning |
|---|---|
| [`Challenge`, `Attains`, `Answer`](WordBudget/Challenge.lean) | The books, Boolean fields, local observation restrictions and exact claims. |
| [`first_zero`, `second_zero`](WordBudget/Basic.lean) | Zero loss forces every state to be exact on that task. A Boolean book has only two values available. |
| [`separate_first`, `joint_first`](WordBudget/ZeroFirst.lean) | With exact first products, zero must consume a weight or a first private word. The second targets then pay a separation cost. |
| [`separate_second`, `joint_second`](WordBudget/ZeroSecond.lean) | With exact second products, the low weight is zero or the high weights have ratio 1 to 2. Complete the squares for each possible center assignment. |
| [`sums_bounds`](WordBudget/Randomization.lean) | A convex mixture at zero loss can use only branches with the same zero loss. |
| [`from_table`](WordBudget/Probability.lean) | Every finite nonnegative probability table of legal assignments whose weights sum to one is covered, including zero masses. |
| [`small_code` and exact codes](WordBudget/Witness.lean) | The four endpoints are explicit codes. At parameter $t>0$ the approaching local code has losses $t^2,t^2/2$. The private book contains $4/t$. |
| [`solution`, `no_minimum`](WordBudget/Proof.lean) | The complete budget answer, followed by an explicit statement of strict improvement for any feasible first loss in the open interval. |

The namespace is `WordBudget`. In the Boolean table, states appear as `z, l, p, q` in the above order. Under separate operation the last two weight bits, the first and last two first-private bits, and the first two second-private bits must respectively coincide. Those are precisely the repeated observations. The four sums are divided by four in `Attains`. A randomized assignment is a finite convex mixture of complete tables with **the same books**. A conditional joint kernel on this finite source can draw all four choices in advance using their product law. The marginal at each observed state is unchanged. Local random tapes similarly induce distributions over the finitely many local maps. Allowing common random tapes can enlarge the separate class. The lower bound covers the enlargement and the constructions are deterministic. This interpretation of random seeds is a written reduction.

The theorems quantify over types with Lean's field, linear order and ordered ring structures. This includes the mathematical ordered-field calculation needed for the real-word model. The project uses the Lean 4.36.0 core library only. The [replay](ReplayWordBudget.lean) explicitly instantiates `Rat`. It does not import a Mathlib representation of the reals. Hardware rounding, bounded exponents, transforms and arbitrary joint postprocessing are outside this claim.

## Check

From this directory under Lean 4.36.0, with Python 3.11 and the toolchain executables on the path, run

```sh
set -eo pipefail
shasum -a 256 -c SHA256SUMS
python3.11 -B verify.py | diff -u verification.txt -
```

[The driver](verify.py) compiles eight modules in fresh temporary storage with warnings as errors, invokes `leanchecker` for each and checks all 35 public theorem dependency reports against `propext`, `Classical.choice` and `Quot.sound`. It compares 13 exact rational examples with direct fraction arithmetic. The complete [output](verification.txt) includes the architecture in the Lean version line. For a separate Lake build in a fresh copy use `LEAN_NUM_THREADS=1 lake --wfail build WordBudget` followed by `lake env lean -j1 -M512 -DautoImplicit=false -DwarningAsError=true --run ReplayWordBudget.lean`. No download beyond the pinned toolchain is required.

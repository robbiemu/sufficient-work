# Independent review of the activation counts and joint menu

**Verdict.** The [count theorem](../../shared/theory/activation-counts.md) and the [joint solver](../../shared/joint_menu.py) hold for the stated fixed books, exact costs and complete input curves. The [plan](../../plans/private-menus.md) needs separate checks of receipt completeness and of policy ties across budgets. I found examples for both requirements. This review covers the implementation and small cases as of base `40977a9` with the exact [input hashes](inputs.sha256). It makes no claim about measured coverage or timing.

## Why the count test works

Expanding the squared distances gives twice the signed score in the note. Repetitions contribute their actual counts. A zero input and each pair of identical decoded words contribute zero. Independent distinct nonzero inputs let us prescribe their images as columns of an arbitrary linear map, initially allowing singular maps. Each active class contributes a freely adjustable scalar along the difference of its two words. Decreasing all scores by a common small positive amount preserves strict signs and resolves every movable tie toward 0. Constant rows already choose 0. Thus the nonzero count rows give exactly the listed possibilities. In more batches, any nontrivial row relation forbids the strict sign pattern of its nonzero coefficients.

I checked the [interpolation argument](../../shared/theory/private-words.md). In a strict private cell, move the chosen column images a little toward the original columns. At the original columns the weight rank hypothesis gives a surjection even on the kernel of the first block. A maximal minor stays nonzero somewhere in every short interval because it is a polynomial nonzero at the far endpoint. The resulting linear solve realizes the selected weight comparisons with strict margins. Interpolating on that same affine fiber toward any invertible completion preserves the private images and avoids the finitely many determinant roots. This uses a common unrestricted real transform for each tuple, with no norm bound.

Independence matters. With classes $c$ and $2c$, alternatives $c_j,2c_j$ and one class per batch, the second score is always four times the first. The counts alone would admit both mixed choices. The input rank check prevents that conclusion.

## Why the union works and where ties hide

For fixed batch choices, the costs separate by output group. Each dominated prefix has a surviving substitute to which the same continuation can be added. Positive rescaling and merging the [complete frontiers](../../shared/solver.md) preserve this coverage. The cheapest first loss at each second budget follows from the last surviving point. A strict gain or a need for mixed policies somewhere is detectable at a union breakpoint. Without a further drop in the optimum the competing uniform policies can only improve.

**A policy can join the optimum between drops.** Take one 64-row tile, only the row $(1,127/128,1)$ nonzero, with 32 copies of $e_1$ and $e_2$ respectively. Zero padding extends the width. Each nonzero weight entry decodes to $4095/4096$ or $7/8$. The activation multipliers are $16383/16384$ and $127/128$. Varying the $(1,3)$ entry of the transform gives the weight rank. The [replay](check.py) constructs strict gauges for all eight tuples. At the sole union breakpoint $16129/2^{33}$, policy 01 wins alone. At the original midpoint $253823508481/2^{47}$, 00 joins it without a change in the optimum. To count ties anywhere, check the combined set of **individual policy breakpoints**, and query the original midpoint separately. The witness mask represents one optimum. Counting tied weight masks would require more information.

## Limits of the saved evidence

* The [measurement](../../shared/measure_private.py) checks the original code identities, takes the tile rank flag from the shear receipt and tests exact input minors. I checked the implication from a certified restricted response to the weight hypothesis. The measured certificates and original model inputs were outside this review. Preserve external hashes of both sets of receipts and verify the allowed policies against their evidence. Reproducing the actual transmitted fields also requires the source factors or candidate words.
* `query` assumes complete saved curves. The two-group example in `limits_and_trust` removes one interior point from both policy 11 and the union. Endpoint and witness checks still pass, but at budget 1 the answer rises from 2 to 3. This diagnostic uses an intentionally incomplete in-memory table. Full optimality needs trusted complete construction or an independent coverage check. For uncovered inputs the all-policy relaxation supplies a lower bound. Infeasibility even there excludes any nearest solution.
* On complete searches the charge is three initial states, the three transition counts and the sum of all four curve lengths for the merge. Even excluded policies are constructed and charged. This can stop a smaller allowed problem early. A stop returns unknown. The default reservation permits 124,744 cumulative points, with a threefold transition guard. The [original emitter](../../shared/measurement.py) limits saved deterministic lists to 100,000. An artificial limit of 2,048 with one saved point gives an immediate refusal and `peak=2049`. Treat `peak` as a reservation estimate. Measure actual resident memory separately.
* Charge the original construction, shear checks, extra target and decoded products, validation, storage and query work. `solve_and_check_s` combines search and validation. `wall_s` precedes final output and its readback. The test supports an exact fixed-menu result under the [finite-rate question](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) remains open. This calculation still uses the full inputs and provides no measured sketch saving.

## Reproduction

Run at the project root. The standard-library [check](check.py) uses direct dominance and enumerates all masks for its small tables. The [output](check.txt) covers 585 count matrices, 150 solver cases, 1,783 rational queries and 450 expansion refusals.

```sh
d=artifacts/tc-overnight/reviews/activation-counts
shasum -a 256 -c "$d/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff - "$d/check.txt"
```

I also ran the first three [supplied tests](../../shared/test_private.py) with Python 3.11.15 and NumPy 2.3.5. Their first three lines matched the [saved output](../../shared/test_private.txt), including 350 solver cases. PyTorch and safetensors were unavailable. The optional reproduction below supplies empty modules for unused imports and checks the 12 seeded losses directly by integer products. This leaves the tensor file round trip and end-to-end measurement unverified.

```sh
r=artifacts/tc-overnight
PYTHONPATH="$r/shared:$r/t:$r/checks" OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B - <<'PY'
from fractions import Fraction as F
from itertools import product
import sys, types
import numpy as np
for name in ("torch", "safetensors", "safetensors.torch"):
    sys.modules[name] = types.ModuleType(name)
sys.modules["safetensors"].safe_open = None
sys.modules["safetensors.torch"].save_file = None
import test_private as t
t.rounding()
t.count_cases()
t.arms()
rng = np.random.default_rng(501)
a = rng.integers(-127,128,(192,85)).astype(float)/128
x = rng.integers(-127,128,(64,85)).astype(float)/16
q, s, _ = t.mp.alt(x)
_, codes = t.mp.ms.candidates(a)
out = t.mp.losses(a,x,codes,q,s,lambda:None)
ref = (a*128).astype(np.int64) @ (x*16).astype(np.int64).T
for j,(z,u) in enumerate(codes):
    d = (z.astype(np.int64) @ q.astype(np.int64).T).astype(object)
    d *= u.astype(object)[:,None]*s.astype(object)[None,:]
    v = ((ref.astype(object)*(1<<37)-d)**2).reshape(3,64,2,32).sum((1,3))
    for g,b in product(range(3),range(2)):
        assert F(v[g,b],1<<96) == out["tiles"][g][j][b]*t.menu.rational_unit(out)
print("Additional synthetic losses matched", 12)
PY
```

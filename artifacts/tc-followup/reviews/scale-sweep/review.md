# Full positive scale sweep

**Supported after an endpoint correction.** This internal AI review checked the
[sweep](../../scales/README.md) at [manifest](../../scales/SHA256SUMS) SHA-256
`ec012f70fd0d04125d43be6436cac3fe78126934f3824607e4232c672eb3aac9`.
The [original plan](../../plans/scale-path.md) fixes the lines, query definitions
and metric. The reviewed evidence consists of 32 paired panels of stored numbers.

The initial manifest `0280392f2d58ebac18d9667344c3e1cb29d02a9428a4f1269ae4c7416a51f8e0`
excluded both endpoints in the prose for `70-quartz1`. The [regression](check.py)
rescores both edges of each isolating bracket. At the lower tie ID 19 precedes
25 and gives 11 hits. At the upper tie 25 precedes 56 and gives 12. The sole
12-hit interval is **open below and closed above**. Its endpoints are near
23.37144 and 35.20942. The saved tie decisions already agreed.

## Independent check

With fixed lines the inverse key and query scalings commute with rotary maps.
Transforming both biases preserves the attention dots. The gradient coordinates
scale inversely, giving weights $r^{-2},1,r^2$ on the three orthogonal blocks.
I reran all six checks in the sweep, including 640 integer positivity witnesses.
The path, balance and report outputs matched byte for byte.

The [checker](check.py) reads the packed Grams directly. It uses integer Sturm
chains in ordinary powers for all 129,024 pair comparisons and both update
thresholds on each active set. It bounds numerator signs on closed brackets,
tracks discordant pairs as a set, expands centering with row sums and evaluates
both angles again after every crossing. Each tie takes the smaller ID or passes
continuous equality. The roots have separate brackets wherever simultaneous
changes could affect the counts. Sampling the ties and intervening intervals
reproduced all nine strata. The [transcript](check.txt) gives 101,037 swaps,
50,533 opposite-sign roots, 1,803 membership changes and 310 changes to the
five-label tuple, including 22 that flip two flags.

* At $r=16$ all 17 attainable first-query Kendall passes coincide. The other 15
  fail throughout. Centered agreement is attainable for 14 and universal for one.
  Across both query definitions the separate maxima for Kendall and centered
  agreement are 34 and 29.
* Minimizing the query squared norm gives $r^4=\kappa/\chi$. A prior rescaling
  by $s$ divides the optimum by $s$ for fixed lines. A separate 70-digit decimal
  replay agreed with the certified multiplier intervals on all decisions.
  Layerwise balancing reaches 18 first-query Kendall passes and 14 centered
  passes. The new Kendall pass on `160-math` has 503 discordances and centered
  cosine .67537.

These retrospective comparisons use full candidate references. They leave
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) open on
individual cutoff certification and savings. I did not rerun the models, verify
acquisition chronology or certify rounded receipts against real derivatives.

From the repository root, use Python 3.11.15 and NumPy 2.3.5 for the original
positivity check. The independent replay uses the standard library.

~~~sh
set -e -o pipefail
w=artifacts/tc-followup/reviews/scale-sweep
shasum -a 256 -c "$w/inputs.sha256"
(cd "$w" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$w/check.py" | cmp - "$w/check.txt"
~~~

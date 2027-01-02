# Independent check of the Walsh edit theorem

**Verdict — reproduced.** Base `bc91c9509f355aaf46465ad34fa94913d9476536`.
Both manifests matched all listed files. Their SHA-256 values were

```text
93c354b76ba12191560064b8b157939d23b6a35f504db844ff301d5a593f10fe  artifacts/walsh-engineering-note/proof/LEAN.sha256
6385dba5fe27cf29ffeab2c31b4f951c0c206d28bd26b452805970a6818355d4  lean/WALSH-COVER-SHA256SUMS
```

The original replay used local prebuilt dependencies. With the pinned toolchain
and absolute dependency directories on `LEAN_PATH`, repeat it from the repository root.

```sh
shasum -a 256 artifacts/walsh-engineering-note/proof/LEAN.sha256 lean/WALSH-COVER-SHA256SUMS
sh artifacts/walsh-engineering-note/proof/verify.sh --prebuilt
```

Lean 4.36.0 passed the fresh one-thread build with warnings as errors (39 jobs)
and the [cellwise restatement](../../proof/CheckWalshEdit.lean). The audit
checked 82 declarations in 15 WalshCover modules and 5 in 2 WalshEdit modules.
Both named theorems used only `propext`, `Classical.choice` and `Quot.sound`.
I did not independently rebuild Mathlib or run the alternative dependency build.

**Accuracy.** [WalshEdit.missed_pair](../../proof/WalshEdit/Signs.lean)
uses the [paper's](../../../../drafts/walsh-circuit-covers.tex) two-sign
rank argument directly. The first 1,609 columns fit in eleven bits. All rows
remain distinct observation choices, even when their low bits coincide.
Both parities on every pair would force $1609\le 2\cdot12\cdot67=1608$.
Missing disagreement permits a swap. Missing agreement permits a swap with
both signs reversed. Each test uses the union of the two watch sets.

**Correctness.** [WalshEdit.missed_edit](../../proof/WalshEdit.lean) covers
every $n\ge1609$ and every fixed set of at most two distinct rows per column,
with no row degree bound. An empty set permits negating its column.
The real leading block is nonsingular, so each allowed edit changes the
labelled matrix. The edit may depend on the watches. Lean establishes no
sharp threshold, adaptive procedure, orthogonality or signing result.

**Elegance.** The separate parity lemma reuses the existing rank bound.
One exchange definition handles all three edits, and the independent literal
statement checks the two distinct indices and both signs explicitly.

## Separate order-four check

For the [guide's eight dots](../../../../drafts/walsh-circuit-covers-guide.md#the-green-cells-move),
$f=e_0-e_1$ gives $Hf=(0,2,0,2)^T$. In $[H\mid I]$, row 0 forces the two left
coefficients to be opposite. Rows 1 and 3 then force the right coefficients,
so every dependence on $L_0,L_1,R_1,R_3$ is a multiple of $(1,-1,-2,-2)$.
All four coefficients are nonzero, proving minimality. No watched edge joins
these labels. The swap is $H-(Hf)f^T$. The guide adds the same outer product,
so the two changes have identical support.

Swapping columns 0 and 1 sends the rows to $(r_0,-r_3,r_2,-r_1)$.
Thus for every vector $v$ and common diagonal signing $D$, the two outputs
on $Dv$ have equal infinity norm. This is specific to this example.
The guide's path B instead detects every allowed edit at order four, since
every column has a watch and every pair sees both products. The following
independent Python 3.9.6 check passed.

```sh
python3 -B - <<'PY'
from itertools import combinations
I = range(4)
H = [(1,1,1,1), (1,-1,1,-1), (1,1,-1,-1), (1,-1,-1,1)]
neg = lambda r: tuple(-x for x in r)
S = [(b,a,c,d) for a,b,c,d in H]
assert S == [H[0], neg(H[3]), H[2], neg(H[1])]
u = [r[0] - r[1] for r in H]
assert u == [0,2,0,2]
dots = [{0,2}, {0,2}, {1,3}, {1,3}]
assert all(S[y][x] == H[y][x] for x in I for y in dots[x])
path = [{0}, {0,1}, {1,2}, {2,3}]
assert all({H[y][x]*H[y][z] for y in path[x] | path[z]} == {-1,1}
           for x,z in combinations(I, 2))
PY
```

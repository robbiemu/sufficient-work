# Shared-row rounding with deterministic private maps

**Supported after two corrections.** This internal Codex audit covers [the revised note](../../coupling/words/README.md) at SHA-256
`f48a0cea1e181f45c34fbfc6de2a31edf0c00a8683207708350a3d3e0a9f9224`.
The [input hashes](inputs.sha256) pin both bundles, the [plan](../../plans/deterministic-words.md) and the [test specification](../../plans/words-tests.md). Both bundled replays matched byte for byte.

## Two regression cases

* The [initial implementation](../../coupling/words-first/words.py) accepted rows $(1.,1.),(1.,-1.)$ at $x=(1/3,1/3)$. It lost exactness at the first endpoint and raised `TypeError` at budget $1/3$. Normalizing the rows after validation now gives $(D_2,D_1)=(1/3,5/9)$ exactly.
* Take rows $(1,1,0,1),(1,0,1,-1)$ in task one and $(0,1,1,0)$ in task two. At $x=(1/2,1/2,1/2,0)$ the active triangle gives the segment from $(0,1)$ to $(1,0)$. The full first map has determinant $-2$ on columns one and four. The revised split-square claim correctly restricts separate total unimodularity to active columns.

## Proof audit

Each output floor forces its integer realization into the two adjacent levels, or the single level at an integer mean. Appending signed identity rows and taking row negatives preserve total unimodularity, so a TU stack gives an integral cell containing the desired mean. Conversely, in a smallest bad square $B$ the bordered-minor argument gives $|\det B|=2$. A zero in an inverse column would force its nonzero entries to solve a smaller unimodular system, impossible for nonzero half units. Thus $x=tB^{-1}e_j$ is arbitrarily small. Attaining every floor would require $B\hat x$ to be $0$ or $e_j$ on this subsystem. The latter has probability $t$ but no integral preimage.

With every column deletion TU, each replacement determinant has magnitude at most two. Odd rows therefore give half units throughout $vB^{-1}$. An even row with two nonzero coefficients would yield a bad replacement having an integral inverse column, impossible. This leaves signed copies and zeros. Inside $L<1$ the nonzero integer displacement has squared norm at least one. Subtracting $L$ gives the required total excess on the basis. Splitting the remaining mass between opposite unit steps realizes each allocation while every odd row stays adjacent. Repeated rows count after deterministic shifts. At $L=1$ the same construction uses no excess.

Outside, the only possible fractional vertex is the common half vector by parity of the inverse times any integral right side. If this center is infeasible, the cut is redundant. Otherwise every odd row brackets its half-integer center. On the signed cut face, positive displacement in a basis coordinate permits its whole signed unit step by integral interval endpoints. Those step words satisfy every row, so the new face is integral. The face descent and support counts follow from strict dimension decrease. The work bounds count systems and steps, excluding bit complexity and sampling. The field counts 12, 66, 30 and 40 follow from $2k(1+n_1+n_2)$.

## Independent challenges

The [check](check.py) uses a different finite optimization. At fixed overlap of two bits, the four pair masses are affine. Fill the third bit in increasing incremental cost order until its prescribed mass is exhausted. Each order gives affine costs between subset-capacity ties and the overlap endpoints. Enumerating these knots and orders covers every supporting minimum. This recovers all 15,696 grid splits, plus 342 solver checks up to signed row permutations. Searching binary supports at $t=1/8192$ confirms the obstruction and every placement on all 9,536 non-TU squares. Four-bit tests certify the two axes and each segment via affine minorants below all 16 word costs.

One shared bit of mean $2/5$ suffices to glue two blocks by dividing the product of compatible masses by the separator probability. Direct three-bit optimization confirms successive savings rates $2$ and $1/2$. Connected occurrence subtrees justify the same conditioning recursively. Two shared bits can require opposite joint laws. In the overlapping example a single miss can cover both conflicts, yielding $2(1-b)_+$.

This addresses [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) for fixed axes, deterministic ternary private factors and freely coupled shared scalar draws. General overlaps, transform optimization, clipping and other codebooks remain separate. This audit makes no rank-lift or timing claim. A next question is how to price dependence on a two-bit separator between blocks with dense measurements.

## Replay

Run from the repository root with Python 3.11.15. The [transcript](check.txt) includes the original failure and corrected result.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup
shasum -a 256 -c "$d/reviews/words/inputs.sha256"
for p in "$d/coupling/words-first" "$d/coupling/words" "$d/reviews/words"
do
  (cd "$p" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
done
~~~

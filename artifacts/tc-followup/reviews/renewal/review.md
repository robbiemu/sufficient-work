# Internal review of numerical recall at 30 probes

**Supports [R1](../../probes/finite-recall.md) at the [pinned revisions](inputs.sha256).** This is an independent Codex proof check and Python 3.11.15 replay. For the strict 65,536-level family, the largest minimum release probability on perfect panels satisfies

$$
0 < p_* - 32994/33485 < 1.284\cdot 10^{-110}.
$$

The [game](../../probes/finite-keys.md) has 16 insiders and 48 outsiders. It permits arbitrary private coins and 30 distinct candidate probes. A panel is fixed before the coins. The release probability must be at most $1/20$ separately on each panel with at least five exchanges. Panels with one to four exchanges carry no coverage obligation. Finitely many deterministic padded decision trees suffice as mixture components, so the finite maximum exists.

## Checks

* **Strict gain.** At $8+22$ the miss probabilities are $1/78$ and $65/1692$, with union probability $q=6697/131976$. On a failing panel each top-five outsider beats each bottom-five insider. Group the $7+22$ prefixes by the highest observed outsider's descending rank $i$, whose mass is $\binom{48-i}{21}/\binom{48}{22}$. When $i>5$, switching has at least three times the coin probability at rank five and can gain an outsider hit. Otherwise it has at most that probability and can lose an insider hit. In the two cases the fresh draw hits with probability $5/26$ or $5/9$ when the needed side has no hits. Summation gives the stated risk improvement of at least $(6455/1055808)3^{-65535}$. Thinning clean passes gives a guaranteed increment above $8.571\cdot10^{-31270}$.
* **Prior.** The smaller root has $A(1)=1$ and $A(f)=d$. The coefficients are $a_h=\mathrm{Cat}_{h-1}\lambda^{h-1}(1-\lambda)^h$. The geometric weights sum to one and each transition normalizer lies in $[d,1]$ since every acceptance factor is at least $f^h$. For a joint advance the product of endpoint minima divided by the middle weight is at most the smaller endpoint weight. Summing the two-step coefficients gives $a_h/\lambda$ for gaps $h>1$. Checking all eight corners of the resulting three mass intervals proves positivity and domination at all 17 splits. The least positive slack is $475/22259952$ at $9+21$. The three advanced laws have mass one each, giving $F(x_*,y_*)$ total mass $q$.
* **Adaptive histories.** For a fixed list hitting both strata, geometric skips have summable weights because $x,y<1$. Both clocks hitting immediately is precisely the sampled crossing under the common start. Removing that term leaves $(1-x)(1-y)\mathcal R_{x,y}F(x,y)$. Conditional on first hit times, draw each first list conditioned on intersection and then continue the independent clocks. Earlier lists contain no queried IDs. A repeated mark still occupies a list slot and leaves the ID's original value unchanged. This gives the same conditional law of all labelled replies. At $s=0$ use $V\pi\le\pi/d$ and $y_*<d$ instead. For each padded ordered history multiply the marginal by the private probability of following and releasing on exactly that history. Summing handles data-dependent splits and early stopping.
* **Finite map.** Both reserves put every insider above every outsider. This preserves all perfect starts, including two clocks in the same reserve. For an in-range common start the ten boundary marks survive and the rest stay on their own sides. The map uses 65,518 levels and acts separately on each labelled reply. Charging one on the remaining mass $2f^{3270}/(1+f)$ gives the displayed bound. The source script asserts only an error below $10^{-109}$. The independent check tests the tighter threshold by exact integers.
* **Classifier.** In the [fixed-input realization](../../probes/same-function.md), $A\theta$ and $b^\top\theta$ are constant. A one-hot candidate exposes only its row through the parameter gradient. Its variable coordinate $3j2^{-40}$ reveals $j$. The [enlarged decoder](../../probes/finite-coverage.md#realizing-65536-levels-without-a-score-reversal) keeps the variable norm fixed, and the opposite dot terms cancel exactly. The exact adjacent score ratios exceed $(1-2^{-24})^{-220}$, preserving order under the [scoring contract](../../probes/rounded.md). Inspecting hidden parameters or probing arbitrary linear combinations changes the oracle.

## Small check and scope

[Independent replay](audit.py) uses two marks per side with $k=n=5,b=6$. It directly enumerates ordered marks on three retained times and overwrites later marks with earlier ones. Requiring one interior reply per side forces both starts inside, so the omitted starts contribute zero to these events. At $3+3$ all 1,584 clean labelled atoms for the chosen IDs match the perfect masses multiplied by $19/100$. The other four splits satisfy domination. A numerical gap chooses the split in a separate adaptive check. For unit steps alone the mass at $(1,-1)$ becomes $-\pi_0/100$, showing why the longer jumps matter.

Letting the retained window grow recovers the [earlier perfect-set value](../../../tc-overnight/t/theory/minimax.md) for unrestricted distinct numerical assignments. The clean $9+22$ test gives unit perfect coverage. Together these bounds limit a randomized LESSER-style diagnostic for 12-of-16 recall. How much of the finite upper increment is attainable remains open. The proof gives no conclusion about update alignment, trained-model coverage or [T's deterministic cutoff and savings criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).

All four transcripts matched. Run from the repository root with assertions enabled.

```sh
set -eo pipefail
X=artifacts/tc-followup
D=$X/reviews/renewal
shasum -a 256 -c "$D/inputs.sha256"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$X/probes/finite_recall.py" | cmp - "$X/probes/finite_recall.txt"
python3.11 -B "$X/probes/finite_coverage.py" | cmp - "$X/probes/finite_coverage.txt"
python3.11 -B "$X/probes/same_function.py" | cmp - "$X/probes/same_function.txt"
python3.11 -B "$D/audit.py" | cmp - "$D/audit.txt"
```

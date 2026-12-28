# Averaging the restored products

**Supported.** This internal Codex audit checks [the averaged theorem](../../axes/averaged.md) at `35055cc3e957` and the [boundary example](../slope-check/review.md#examples-and-scope) in `0eb8a6ac99f0`. The [inputs](inputs.sha256) give full hashes. The sender knows both inputs. Each mode fixes the axes and scalar marginals before the shared weight draw. Only the restored products need their correct means across modes.

## Proof checks

* For the polar factor $Q$, the difference $\|W\|_F^2-\langle Q,W\rangle$ is a sum of $z^2-zq\ge0$ over corresponding entries of the integer product and rotated contraction. Its expectation is the excess above the floor. Equality forces each nonzero $z=q=\pm1$, exhausting its row and column. Their common left basis makes the two row selectors commuting projections after restoration. For either selector $P$, $W=PQ$ and $WW^\top=P$ give $P(I-QQ^\top)P=0$. Thus $WQ^\top=P$ and $\mathbb EP=S$, including $S=0$.
* Conversely $S\succeq wP$ in every term of weight $w>0$, so $\operatorname{im}P\subseteq\operatorname{im}S$. The selected rows of $LPQ$ are orthonormal and admit private rotations to coordinates. For oblique distinct lines the only possible selector pairs choose one line or neither. The three masses must be $d_1,d_2,1-d_1-d_2$. A negative mass rules out both floors at every width. Nonnegative masses give a policy under the lift hypotheses. Coincident and perpendicular lines admit [common axes](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions).
* In the lift, gating a draw from $T$ by the complementary fair bit gives mean $T/2$ and adjacent support there, including when the original entry is $0$ or $\pm1$. Each signed pair uses a fair position or its complement per column. Its signed overlap is prescribed and the real centers cancel between signs. The final identity rows ensure injectivity. The gauge extension matches the two kernel intersections via $\ker T$. With $t=\operatorname{rank}T$ both sums have dimension $k-m+t$, leaving exactly $m-t$ independent codomain directions to lift. This uses onto $A$, injective concatenated $B$ and $k\ge4m(1+H)+n$. For the floors $H=1$ suffices.

Budget $2k(m+n)+\lceil\log_2 M\rceil$ bits with enough preinstalled modes. Carathéodory gives $M\le m(m+1)+1$ from the two symmetric matrix dimensions. Real tables and transform application have separate costs.

## Examples and limits

At operator norm at most $1/4$, each entry $x$ of the first product rows satisfies $|4x|\le1$. Gating a draw from $4x$ gives mean $2x$ with support in $\{0,\operatorname{sign}x\}$, as required for that input center. The shared weight bit erases the inactive product. The active singular axes give conditional product mean $2C_i$ after restoration and second moment $2\|C_i\|_*$. Kernel coordinates can be shrunk together. This works even with deficient ranks. In the slope example each unit direction survives with probability $1/4$, giving $3/16$ twice for $16+1$ bits. Under [conditional means](../../../tc-overnight/shared/theory/nuclear-axes.md#model) the second floor forces its line onto an axis in every used mode. The first minimum becomes $(7/5)/4-1/16=23/80$, attained with identity weight.

The [exact replay](check.py) also takes paired projections onto $(e_1,e_2)$ with probability $2/3$ and $(v,v)$ otherwise, $v=(3,4,0)^\top/5$. The averages fail to commute. With ranks $(3,4,2)$ for $(A,B,AB)$, it checks invertible gauges, every scalar law and both restored losses $64/225,4/25$ at width $28$. At width $40$ a hidden fair sign adds or subtracts the all-ones matrix in each oriented product, testing $H=2$ and adding six to each loss.

The [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open for broader clipping, codes and transform costs. Minimum sufficient width is a separate question. Replay from the repository root with Python 3.11.

~~~sh
R=artifacts/tc-followup/reviews
shasum -a 256 -c "$R/average-floor/inputs.sha256"
(cd "$R/slope-check" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$R/slope-check/check.py" | diff -u "$R/slope-check/check.txt" -
python3.11 -B "$R/average-floor/check.py" | diff -u "$R/average-floor/check.txt" -
(cd "$R/average-floor" && shasum -a 256 -c SHA256SUMS)
~~~

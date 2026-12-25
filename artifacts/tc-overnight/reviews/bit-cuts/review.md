# Independent review of the shared one-bit cut formula

**Verdict.** I support (2), its attaining coupling, the cut algorithm and the sharp efficient vertex count under the assumptions of [bit-cuts.md](../../shared/theory/bit-cuts.md). The [pinned](inputs.sha256) replay matched its transcript byte for byte. A separate [exact checker](check.py) recovers the efficient edges of six small examples from the original joint bit laws and verifies the counterexample outside (1). This review covers the cut result only. I did not check the separate general pricing argument.

## Converse and attainment

The encoder knows all sources, pays one bit per coefficient with the weight paid once, and uses one realized weight vector twice. Only individual bit means are fixed. For a binary product with true target $ab$, the expected cost is $(ab)^2+(1-2ab)\Pr(11)$. The mass inequalities order each pair of zero-event probabilities and give $q_a+s_l>1$. Subtracting the appropriate extreme overlap leaves exactly the four nonnegative shortfalls in the note. No product unbiasedness is needed.

For each realization in $C_j$, avoiding the first two shortfalls forces both $H_i$ and $K_a$. Membership in $E_l$ then incurs $w$, and absence incurs $v$. Averaging this cover with $Z_{il}/Z_l$ is valid because every $Z_{il}>0$. Taking a maximum over $l$ before charging the high-row cost works because
$$
 \delta_j \le \sum_i x_{ij}\max_l Z_{il}/Z_l.
$$
Condition (1) pays for that right hand side times $\sum_a Y_{aj}$. The same $u_a$ thus satisfies all column inequalities $u_a\le \bar z_l+w_{al}$. Since $u_a\le c$, truncation to $z_l\le c$ preserves them. This gives simultaneous domination in both losses for any joint law.

Conversely $z_l\le c\le h_i\le e_l$ makes the uncovered length of $H_i$ equal to $z_l$ and ensures $E_l$ reaches the end of every initial interval of $K_a$ whenever they overlap. Its right endpoint is at most $c+e_l\le q_a$. The final interval of $K_a$ has length $k_a-u_a\ge0$ and meets neither $C_j$ nor $E_l$. These facts give the claimed losses even at coincident endpoints. The second floor occurs at $u=z=0$. Attaining the first requires $u_a=c$ for all rows in the reduced problem. Each column cost is then linear in $z_l$. Compactness yields attainment at every feasible budget, including slack budgets. Exact sampling with rational data can use rejection from fair bits with an unbounded draw count. These coins stay at the encoder.

## Cuts, ties and size

Integrating directed cut costs counts exactly the positive-part lengths in $F$ and $G$. After division by a positive price, only source capacities vary. The union and intersection exchange works arc by arc. For a row in the lower-capacity minimizer alone, the exchange replaces its higher source charge by its lower charge. The other source terms are unchanged, and directed internal cuts are submodular. Thus the largest optimal source set exists and shrinks with either increasing level or increasing price. Its nested level sets attain the integral bound. Any other optimal representation also minimizes almost everywhere, so the largest sets minimize first loss on the exposed face. Positive prices force equality in both coordinates of the preceding domination argument on that face.

Given a row set, every tied column belongs to the largest minimizer. Its inclusion depends only on that row set. At most $n$ strict changes per level interval can occur. Each efficient vertex of the convex polygon has an open interval of positive exposing prices, including the efficient ends. The bound is therefore $1+nd$, with $d$ distinct first-input complement masses. A chord query either certifies an edge or inserts a new vertex strictly between its ends in second loss. This gives a linear number of queries in the vertex count. The graph size and the suffix sums in the note agree with the construction.

The endpoint tests give $X\ge2917/5000$ and a right side in (1) at most $53613/137500$ for equal row counts. With $m=8n$, $Z_1\ge44n/125>7n/25\ge\sum_aW_{a1}$. Each row's successive savings ratios strictly decrease with level and strictly increase with its own $q_a$. Avoiding finitely many rational ties row by row gives all $nJ$ changes. At fixed high bit count the common $.88$ term cancels in state differences, and the largest differing dyadic summand outweighs all smaller ones in any finite list. This proves the claimed separation from the terminal state count of [the specified flow](../../shared/theory/many-columns.md).

## Independent checks and scope

[check.py](check.py) imports no supplied replay code. It sorts the marginal means and uses the nested prefix words as a feasible simplex basis. Every scalar optimum is verified by a feasible joint law and an affine lower bound on **every** original bit string. It builds candidate vertices separately by evaluating all level-grid interval laws and checks their bit means and raw squared errors. Two axial optima and the normal to every candidate efficient edge certify the entire small-case budget curve by interpolation. It also enumerates all cuts at these positive prices and checks largest-set nesting. See [check.txt](check.txt) for exact results in second, first excess order.

* The five-bit example has supporting prices $11/4$ and $1$. At second excess $.002$ the first edge gives $.0095$. With the two $.8$ rows outside (1), a feasible law and the supporting price $8$ certify first excess $31/500$ at the second floor, strictly below $11/125$.
* The ties test uses $q_1=q_2=131/180$ and repeated $.90$ first inputs. It has equality in (1) and a column with $Z_l=\sum_aW_{al}$ at $s_l=135/212$. Other tests include $h=e$, distinct columns and five vertices for $n=d=2$.
* For a nuclear norm check, replace the first input $(.90,.95)$ by $(91891/100010,186381/200020)$, a rational orthogonal rotation. Both lists satisfy the assumptions. Their Euclidean lengths agree. All factors and products have rank one, so their individual nuclear norms agree across the two instances. The second floor is unchanged, yet the second excess needed to attain the first floor drops from $1/125$ to $8119/1250125$. Indeed $Z<W$ gives this threshold as $Zc$. The largest first-input complement changes with the rotation.

The supplied checker correctly extracts the largest cut by excluding vertices that can reach the sink in the residual network. Earlier slack source arcs cannot gain flow after a batch increase. Starting at their heads and omitting the source, the old reachable set has no residual exit except possibly back to the source. A simple augmenting path cannot enter that set and still reach the sink. The program also checks each gain allocation and the resulting shortfall certificate directly. One implementation detail affects arithmetic counts. The stated precheck bound holds with cached column sums of $Y$ and row maxima of $Z_{il}/Z_l$. The replay recomputes them inside its pair loop. No runtime claim was tested.

For the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md), the floors, complement levels and their lengths, and cut capacities suffice to determine this whole tradeoff after the precheck. Grid alignment and reuse matter even without overload. This is a fixed-grid correlated scalar result in width one with identity transforms and expected summed loss. It leaves actual clipping, vector and nested-lattice designs, transform optimization, unseen inputs and per-draw guarantees open.

## Reproduction

From the repository root with Python 3.11.15 and its standard library, the three hashes should verify and both comparisons should be silent.

```sh
set -e -o pipefail
r=artifacts/tc-overnight/reviews/bit-cuts
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$r/inputs.sha256"
python3.11 -B "$t/check_cuts.py" | diff -u "$t/check_cuts.txt" -
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```

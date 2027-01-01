# Eight more signs resolve an ambiguous seven-row Paley panel

Consider the exact dephased core with a marked border, known word and both core orders hidden. For $q=127$ or $31$, the template entry $A_{rj}$ is positive exactly when $j-r$ is a nonzero square modulo $q$. There are no errors or extra sign changes.

Suppose we have read **seven distinct physical rows in full**, and their ordered labels are still ambiguous up to a common map $x\mapsto ax+b$ with $a$ a nonzero square. Fix any one further physical core row before querying. The goal is to recover the ordered labels of **all eight** rows up to that same equivalence.

**At $q=127$ the optimal deterministic worst case is eight additional scalar sign queries. At $q=31$ it is six.** All queries can be made in the eighth row. Including the panel costs at most $7\cdot127+8=897$ or $7\cdot31+6=223$ core signs in these ambiguous cases.

## Align the observed panel

The [classification of seven-row matches](rigidity.md#counts-and-replay) gives the following seed pairs. Each side of a pair has the same histogram of column patterns.

| $q$ | Left | Right |
| ---: | --- | --- |
| 127 | $(0,1,8,19,107,25,94)$ | $(0,1,8,107,19,94,25)$ |
| 127 | Negate the first left list modulo 127 | Negate the first right list modulo 127 |
| 31 | $(0,1,3,6,16,19,23)$ | $(0,1,4,6,21,13,23)$ |
| 31 | $(0,1,5,12,21,25,29)$ | $(0,1,25,29,21,5,12)$ |

Try the $7!$ orders of the observed rows against the two seed histograms at the given size. Fix any match, remembering the order. The classification guarantees one exists. In fact the possible exchanges of sides preserve the histogram, and each allowed affine change on a list just permutes the template columns by the same map. Negation at 127 needs its own seed because $-1$ is a nonsquare. Use the matched order throughout, including when sorting sign patterns. Undo the row reordering on the first seven output labels.

We check separately how many labelings one **fixed** histogram permits. Each ordered pair of distinct labels has a unique allowed normalization to $(0,1)$ or $(0,-1)$ since exactly one of a nonzero difference and its negative is square. Start with both pairs. For $k=3,\ldots,7$, append each unused label to each surviving prefix and keep exactly those with the full column histogram of the first $k$ seed positions. Any final match passes every prefix test by projection. Conversely a matching seven-row histogram permits a column permutation by pairing equal patterns.

In every case the set of surviving ordered tuples consists of exactly the two displayed sides. Call the choice of side the orientation. The survivor counts at lengths three through seven, in table order, are

$$
 (60,42,2,2,2),\quad (60,36,2,2,2),\quad
 (20,30,3,2,2),\quad (20,40,12,2,2).
$$

## Query by pattern

For a fixed physical panel each side $L$ permits every unused label $r$ at the specified eighth row. Match columns by pattern as above and fill the other row positions bijectively. Thus there are $N=2(q-7)$ feasible outputs. They are inequivalent since the first two aligned labels already fix the affine normalization. Any binary query tree needs at least $N$ leaves, even if allowed to read elsewhere in the core. The depth is at least $\lceil\log_2 N\rceil$, giving eight for 240 outputs and six for 48.

A [singleton pattern](singletons.md) $p$ occurs at a unique **physical** column. Its template column $j_L(p)$ can depend on the orientation. For each candidate $(L,r)$ tabulate the sign

$$
 w_{L,r}(p)=A_{r,j_L(p)}.
$$

This is the predicted reply in that physical column regardless of how repeated patterns are matched. Among singleton patterns choose the first in lexicographic order with $-1$ before $+1$ minimizing

$$
 \left|\sum_{(L,r)\ \mathrm{remaining}} w_{L,r}(p)\right|.
$$

Read that entry of the eighth row and retain only candidates predicting the observed sign. Stop at one candidate. The [replay](eighth.py) checks that the minimum is at most one at **every** internal node. Thus the larger branch has size at most half rounded up, attaining the binary lower bound.

| $q$ | Singleton patterns per seed | Distinct words per seed | Leaves by depth per seed |
| ---: | ---: | ---: | --- |
| 127 | 49 | 240 | 16 at depth 7, 224 at depth 8 |
| 31 | 31 | 48 | 16 at depth 5, 32 at depth 6 |

For example, with the first seed the first query uses pattern `+---+-+`. This means template column 120 on the left and 13 on the right. Both predictions concern the same physical entry. If every reply is negative, the patterns in order are

```text
+---+-+   --+-+++   ----+--   ---+---   ------+   --+----   -------
```

The candidate counts fall from 240 to $120,60,30,15,7,3,1$. The unique result is the left list followed by 15.

## Replay and limits

From the checkout root run the classification and then this check with Python 3.10 or later. Both use only the standard library and have no random inputs.

```sh
python3 artifacts/h-paley/rigidity.py
python3 artifacts/h-paley/eighth.py
```

The second command checks the two labelings, distinct words, splits and leaf depths for each seed. It also reverses the seven rows and sorts their columns, finds a matching row order, constructs a compatible hidden column permutation for each orientation and follows every path using actual template entries. It prints the prefix counts, singleton and word counts, depth distributions and the example above.

The lower bound concerns the joint output. Asking only for the orientation has just two possible answers. The check says nothing about the optimal cost in that case, about unambiguous panels or about recovering the entire column permutation. Can one also attain the binary bound of seven additional signs for every uniquely labeled seven-row panel at 127? The [singleton separation result](singletons.md#witnesses-and-limits) ensures distinct words there, but distinctness alone gives no balanced splits. These finite query counts give no asymptotic setup or running-time bound for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

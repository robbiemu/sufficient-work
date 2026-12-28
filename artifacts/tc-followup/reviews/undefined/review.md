# When a perfect top set can have zero centered update

**Internal review.** The [draft direction theorem](../../../tc-overnight/t/theory/direction-cap.md) at `8e0069e1566e73d77940a5c363b619a09b0ceaa7` assumes defined directions. Its 62-probe conclusion stands on that domain. I confirm the separate [internal probe audit’s undefined-direction objection](../probes/review.md#where-the-direction-claim-breaks). At risk $1/20$, counting undefined comparisons as bad and requiring assurance on every **defined** perfect panel raises the minimum cap to **64**. The [training endpoint](../../../tc-overnight/plans/training.md#decisions-fixed-in-advance) counts an undefined comparison as a miss.

The fractional results below are new in this review. With known norms and an unrestricted real gradient oracle, the sharp worst-case coverage of defined perfect panels is **$1/20$ through cap 62, $83/1280$ at 63, and $1$ at 64**. The construction uses a 64-dimensional hidden residual space. The proof also gives the complete curve at any risk $2/64\le\alpha\le1$ and, with a common-norm promise, at every risk. A remaining small-risk case for unequal norms is specified below.

## Which assumptions change the answer

Let $S$ and $F$ be the head and full top $k=16$ among $N=64$. Rank by decreasing cosine with increasing ID priority. Put $w_i=\mathbf1_{i\in S}-k/N$ and $D_S=\sum_i w_i g_i$, and form $D_F$ in the same way. Assure when the centered cosine is at least $4/5$, with an undefined comparison always counted as a failure. The risk is the assurance probability on each fixed bad panel. Coverage is the infimum on the fixed panels with $S=F$ and $D_S\ne0$. All projected heads, the full query, norms and logits are free. A probe returns one candidate’s entire fixed gradient. The cap counts distinct probes before assurance. The proof permits adaptivity, early abstention and private randomness. It presumes exact arithmetic, with no other hidden information.

| Domain and coverage promise | Cap for unit coverage at $\alpha=1/20$ |
|---|---:|
| Every perfect panel has defined direction | 62, as in the draft |
| Undefined panels count as bad, with coverage required on defined perfect panels | 64 |
| Undefined perfect panels count as bad and must themselves receive unit coverage | Inconsistent at every cap |

**Strict full scores.** With a common full norm $r>0$ and nonzero query $m$, put $s_i=m^\top g_i/(r\|m\|)$. If the scores are nonconstant, the top-$k$ average strictly exceeds the pool average for $0<k<N$. Thus $m^\top D_F=r\|m\|k(\bar s_F-\bar s)>0$. This covers strict full scores with equal known norms. Any undefined comparison on this domain requires $S\ne F$, so the draft’s clean-sample upper rule still works. Its one-exchange lower family admits strict full scores and nonzero visible centered sums. Known unequal norms alone do allow strictly ranked, perfect, zero panels.

### Two explicit panels

Use $k=2,N=4$ or $k=16,N=64$. Give each successive pair of IDs a parameter $t=j/100$ for pairs $1\le j\le k/2$ and $t=4+j/100$ after that. The two signs $s=+1,-1$ are the rows of a pair. In each construction the head is the orthogonal projection onto the first two displayed coordinates. Head cosines order by increasing $|1+st|$, whose values are all distinct. The first $k$ IDs win as a set.

* The **internal probe audit’s unit-norm example** uses $g=(1,1+st,1-st,s\sqrt{61-2t^2},0)/8$ and $m=(1,0,0,0,1)$. The full cosine is constant. Increasing IDs give $F=S$. Every pair has the same mean. Reflecting the fourth coordinate of one row preserves its unit norm and both scores.
* **New strict-score variant.** Use $g=(1,1+st,s,0)$ and $m=(1,0,0,1)$. The full squared norms $2+(1+st)^2$ are positive, known and all different. The full numerators are constant, hence both orders are strict, with $S=F$. Every pair has mean $(1,1,0,0)$. Reflecting the third coordinate of one row preserves its known norm and both scores.

Before a reflection $D_S=0$ in either example. For a reflected row $i$, $D_S$ changes by $w_i$ times its nonzero change, so the new panel is defined and perfect. For each possible row $i$ reuse the same private seed on that alternative and the base panel. Outside the finite union of null sets, every alternative passes if completeness is one. Whenever the base run leaves $i$ unread, it has the same queried replies and terminal decision as alternative $i$. If the cap is below $N$, the base therefore passes almost surely. Full probing suffices by assuring if $S=F$ and $D_S\ne0$. If one requires coverage even on undefined perfect panels, the base itself must meet both coverage and risk. The independent assurance coin then attains the best fractional coverage $\alpha$ at any cap.

All examples in this review admit the [draft’s binary classifier realization](../../../tc-overnight/t/theory/direction-cap.md#realization-by-a-model). Write each row, including the query, as head $h$ and body $z$. Prepend a zero to $h$, giving $h'=(0,h)$. Take logit $u^\top(2h'+M_i\theta)$ with $u=e_1$, $\theta=0$ and input-specific table value $M_i=2e_1z^\top$. The logit is zero. For label zero the logistic loss derivative is $1/2$, so the readout and body gradients are precisely $h',z$. A trainable table has zero gradient at this checkpoint. The readout head really is a projection. Changing a hidden row can change its table value without changing any public reply. Access to the table outside the probe would change the oracle.

## A fractional assurance rule at cap 63

Let $P_b(\alpha)$ denote optimal guaranteed coverage in the defined-perfect game. Put $y_i=w_i g_i$ and $d=\sum_i y_i$. Omit one ID $j$ uniformly and read the other $N-1$. The unobserved length $\|y_j\|$ is public. Zero would require $y_j=-\sum_{i\ne j}y_i$. Call an omission certified if the two lengths differ.

On a defined perfect panel at least one omission is certified. Otherwise $\|d-y_j\|^2=\|y_j\|^2$ for all $j$, so $2d^\top y_j=\|d\|^2$ for all $j$. Summation gives $2\|d\|^2=N\|d\|^2$, impossible for $N>2$ and $d\ne0$. On every zero panel all omissions fail this certificate.

A sample is clean if no observed outsider outranks an observed insider under the full keys, including tie priority. Assure on a clean certified sample with probability $\beta=\min(1,N\alpha/2)$, and on any other clean sample with probability $\alpha$. Abstain on an inversion. A nonperfect panel has an outsider beating an insider. Omitting anyone outside this pair leaves that inversion visible, so the assurance probability is at most $2\beta/N\le\alpha$. An undefined perfect panel has assurance exactly $\alpha$. This proves

$$
P_{N-1}(\alpha)\ \ge\ \alpha+\frac{\min(1,N\alpha/2)-\alpha}{N}.
$$

For every cap, an independent assurance coin gives coverage $\alpha$. At cap $N$ exact testing gives one. We next prove that the coin alone is optimal through $N-2$ and that the displayed lower bound is sharp at $N-1$ whenever $\alpha\ge2/N$.

## Why partial probes can look the same on zero and nonzero panels

The following new construction keeps all head information, query, keys, known lengths and logits fixed. Its only unknowns are 64 unit vectors $v_i$ in a common hidden $N$-dimensional space. We arrange $D_S=\lambda\sum_i v_i$ for a fixed $\lambda>0$. Two choices of public data realize it.

* **Equal norms and tied full scores.** In the paired example write $R_i=1$ on $S$ and 3 outside. Use the same $g$ and $m$ as in the first example, replacing $61-2t^2$ by $61-2t^2-R_i^2$ and appending $\operatorname{sign}(w_i)R_i v_i/8$ to $g$ and zeros to $m$. The radical remains positive. The unit norms and both rankings persist. The original displayed coordinates still have equal pair means, and $|w_i|R_i/8=3/32$.
* **Strict full scores and unequal known norms.** Use $g=(1,1+st,0,\operatorname{sign}(w_i)R_i v_i)$ and $m=(1,0,1,0_{N})$. The squared norms $1+(1+st)^2+R_i^2$ are distinct. Every insider has smaller norm than every outsider. Both top sets are $S$, and $|w_i|R_i=3/4$.

Let $G$ be the Gram matrix of the $v_i$. In the reference zero population choose $G=B_0+X$, where $B_0$ has diagonal one and every off-diagonal entry $-1/(N-1)$. Let $X$ have a bounded, continuous probability density with compact support on a sufficiently small ball in

$$
\mathcal L=\{X=X^\top:\operatorname{diag}(X)=0,\ X\mathbf1=0\}.
$$

The reference Gram vanishes on $\mathbf1$ and is uniformly positive definite on $\mathbf1^\perp$. All reference panels are undefined. For a good population choose an exceptional index $e$. Put $G_e=G+\varepsilon H_e$ with $H_e$ symmetric and zero on the diagonal. Its off-diagonals equal $1/(N-1)$ except on edges incident to $e$, where they equal $(3-N)/(2(N-1))$. The row sums are $1/2$ at every regular index and $(3-N)/2$ at $e$, giving $\mathbf1^\top H_e\mathbf1=1$. Thus $\|\sum_i v_i\|^2=\varepsilon$. For small positive $\varepsilon$, $G_e$ is positive definite uniformly on the support. In the unit direction $\mathbf1/\sqrt N$ its diagonal block is $\varepsilon/N$, its cross block has norm $O(\varepsilon)$ and the complementary block retains a fixed positive lower bound. The Schur complement is positive. All good panels are defined and perfect.

In each population choose any Gram factor and apply an independent uniform orthogonal transformation in the hidden space to all its columns. For a fixed set $J$ of observed IDs, the conditional distribution of its vectors given their sub-Gram depends only on $G[J,J]$. Indeed, any two such frames differ by an orthogonal transformation extended from their spans. This step accounts for an oracle returning actual coordinates.

**Indistinguishable marginals.** If $|J|\le N-2$, the restriction $H_e[J,J]$ extends to a member $L$ of $\mathcal L$. It suffices to enlarge $J$ to leave exactly two missing indices. Assign half the negative of each visible row sum to each of its two missing entries. Assign the edge between the missing indices to clear their now equal row sums. Keep zero diagonals. If only $j$ is missing, the unique extension making the visible row sums zero also clears row $j$ exactly when the visible entries sum to zero. For $H_e$ that sum is $1-2(H_e\mathbf1)_j$, which vanishes precisely for $j\ne e$.

In these cases the good sub-Gram has the same law as the restriction of $B_0+X+\varepsilon L$. Translating a continuous, compactly supported density in its own finite-dimensional space changes it by $o(1)$ in $L^1$ as $\varepsilon\downarrow0$. The sub-Gram laws therefore differ from the reference by $o(1)$ in total variation. Randomizing the common orthogonal orientation preserves this bound on the actual observations. There are finitely many exceptional choices and queried subsets.

**Adaptive decisions.** Pad a stopped policy with distinct unused probes to its prescribed cap, retaining its decision. The probability of ending at a fixed queried subset and assuring depends only on the replies on that subset and independent random bits. Summing over subsets shows that any policy with cap $b\le N-2$ has average assurance on this good population at most $\alpha+o(1)$. Every fixed good panel must receive the guaranteed coverage. Since the reference population consists of bad panels, sending $\varepsilon$ to zero gives $P_b(\alpha)=\alpha$.

At $b=N-1$, let $A_j$ mean “omit $j$ and assure” and $O_j$ mean “omit $j$.” Write $P_0$ for the zero population and $P_e$ for a good population. For $j\ne e$, $P_e(A_j)=P_0(A_j)+o(1)$ by the $N-1$ marginal argument. The last probe choice is already determined from $N-2$ replies and private randomness. Summing over the finitely many such histories of IDs gives $P_e(O_j)=P_0(O_j)+o(1)$ even for $j=e$. Replies themselves need no discretization. Averaging over uniform $e$ yields

$$
\frac1N\sum_e P_e(\text{assure})
\le \frac{N-1}{N}\sum_j P_0(A_j)+\frac1N\sum_jP_0(O_j)+o(1)
\le \alpha+\frac{1-\alpha}{N}+o(1).
$$

Consequently the cap-63 coverage is $\alpha+(1-\alpha)/64$ for $\alpha\ge1/32$. At $\alpha=1/20$ this is $83/1280$.

## Smaller risk and the common-norm promise

The unit-norm construction strengthens the last converse. On each good panel from $P_e$ change only row $e$ so the default tie order suffers one exchange. Work before division by eight. In the unused fifth coordinate of row $e$, write $-\varepsilon$ for an insider and $+\varepsilon$ for an outsider. Shrink its last block from length $R_e$ to $\sqrt{R_e^2-\varepsilon^2}$, keeping its direction. The known norm, head and logits persist. The changed row moves below or above all tied scores, respectively. On omission $e$ every observed value is identical to the unmodified panel.

This edit really fails the direction threshold. Before editing, the weighted sum $d=(3/4)\sum_i v_i$ has length $(3/4)\sqrt\varepsilon$, and its dot product with every unscaled gradient is $O(\varepsilon)$ by the row sums of $G_e$. The edit changes the full row and $D_S$ by $O(\varepsilon)$. The exchanged gradient difference has norm bounded below by the fixed separation of the two visible strata, and its dot product with the new $D_S$ is still $O(\varepsilon)$. Hence $\|D_S\|$ is of order $\sqrt\varepsilon$, $\|D_F\|$ stays bounded away from zero, and the cosine is $O(\sqrt\varepsilon)<4/5$ for all sufficiently small steps, uniformly on the support. The [checker](check.py) gives explicit bounds for this edit.

It follows that $P_e(A_e)\le\alpha$ for every $e$, by coupling on the same seed with this bad panel population. Combining the bound with the earlier bound on the average of $P_e(O_e)$ gives

$$
P_{63}(\alpha)\le (63/64)\alpha+\min(\alpha,1/64).
$$

**Attainment with equal norms, all risks.** For $\alpha\ge 2/N$ use the earlier omission rule. For smaller risks let $F_0$ be the first $k$ IDs by tie priority. Omit a uniform row. On nonconstant observed scores use the clean rule at rate $\beta= N\alpha/2$. On constant observed scores abstain if $S\ne F_0$. If $S=F_0$, release at rate $\min(1,N\alpha)$ on a norm certificate and $\alpha$ otherwise.

* On an undefined perfect panel all full scores are equal by the common-norm argument. Then $S=F_0$, and the release probability is $\alpha$.
* On a nonperfect panel the clean nonconstant branch alone costs at most $2\beta/N$. If $S=F_0$ and some omission leaves constant scores, a nonperfect panel must have a unique outlying row. Either one insider falls below all outsiders or one outsider rises above all insiders. With both strata of size at least two, only omission of the outlier can hide every inversion. Its risk is at most $\min(1,N\alpha)/N$. Constant full scores with $S\ne F_0$ lead to abstention.
* A defined perfect panel with constant scores uses the norm certificate, attaining at least $(1-1/N)\alpha+\min(\alpha,1/N)$. If the full scores are nonconstant, at most one omission can hide that fact. The coverage is at least $(N-1)\beta/N=(N-1)\alpha/2$, which exceeds or equals the required bound for $N=64$.

Thus the preceding cap-63 converse is exact at all risks when all full norms are common and ties are allowed.

The same attainment holds under the weaker visible promise that the mean candidate norm on $S$ equals its mean outside $S$. In fact, the positive weights $w_i\|g_i\|$ on $S$ and the absolute weights outside have equal total. For a perfect set with nonconstant scores the first weighted average strictly exceeds the second. Hence $m^\top D_S>0$, which is the sole common-norm implication used by the rule. The unit-norm hard family is still admissible on this wider domain.

On the unrestricted known-norm domain the current results are

| Cap | Optimal defined-perfect coverage |
|---|---|
| $0$ through $62$ | Exactly $\alpha$ for $0\le\alpha\le1$ |
| $63$, $\alpha\ge1/32$ | Exactly $\alpha+(1-\alpha)/64$ |
| $63$, $0<\alpha<1/32$ | Between $\alpha+31\alpha/64$ and $(63/64)\alpha+\min(\alpha,1/64)$ |
| $63$, $\alpha=0$ | Zero by the draft’s defined-direction lower bound |
| $64$ | One for every $\alpha$ |

At zero risk the [draft’s fully defined one-exchange family](../../../tc-overnight/t/theory/direction-cap.md#why-numerical-probes-do-not-beat-the-bound) also gives zero coverage at cap 63. If $S=F$ is supplied as a valid promise, the norm certificate alone can be used without a rank gate. At cap 63 it attains $\alpha+(1-\alpha)/64$ for **all** risks, matching the zero-population Gram converse. In the whole oracle nonperfect panels also consume risk.

## Boundary example, verification and scope

On just the finite star consisting of the first zero panel and its $N$ single-row reflections, coverage is exactly $\alpha+(1-\alpha)b/N$. Sample $b$ uniformly, release on a visible change, and otherwise use the $\alpha$ coin. Conversely, relative to the fixed zero panel an alternative gains assurance only on base seeds that abstain and probe the changed ID. Averaging over the ID proves the bound. This small class verifies the unit-cap objection, but overstates fractional coverage on the unrestricted game. For example its cap-63 coverage at $1/20$ is $1261/1280$ versus $83/1280$ on the full oracle.

The [replay](check.py) uses integer and rational arithmetic. It verifies the two finite stars, both Gram embeddings, all 64 exceptional-index row-sum tests and the translations with two missing rows up to their permutation symmetries. It checks positive definiteness at a rational step, the one-row rank edits, the omission rule on 6,144 order/row combinations, and the common-norm branches on 2,430 small score-table/set combinations at five risks. The distributional limit and adaptive proof are analytical. All 12 [input pins](inputs.sha256) verified. The new replay, the prior probe checker and the draft direction checker each matched its stored stdout under Python 3.11.15 with assertions enabled. From the repository root run

```sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/undefined
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
prior=artifacts/tc-followup/reviews/probes
draft=artifacts/tc-overnight/t/theory
python3.11 -B "$prior/check.py" | cmp - "$prior/check.txt"
python3.11 -B "$draft/check_direction_cap.py" | cmp - "$draft/check_direction_cap.txt"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
```

This is an internal review of the centered direction game. It supplies no model-run measurements, training performance claim or evidence about how often zero occurs in the [draft’s empirical bank](../../../tc-overnight/reports/selection.md). The finite-precision scorer may admit extra structure. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic decisions at an individual score cutoff and a savings count. Its formal settlement remains open. The new fractional frontier awaits a separate independent audit. Open questions here include sharp coverage at cap 63 below risk $1/32$ and whether a fixed lower hidden dimension improves these guarantees.

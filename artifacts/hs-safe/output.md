# Pay for the nonzero outputs without knowing their locations

**Unconditional algorithm.** Given scalar access to any raw sign Hadamard $A$ of order $d$ and **any real vector** $v$, compute $x=Av$ exactly and deterministically in
$$
                \widetilde O\big(d(1+|\operatorname{supp}x|)\big)
$$
[charged work](../kh-sprint-2026-12-19/h1/scan.md#statement). This is a bound on each instance of a single algorithm correct on all tables. Neither the support nor its size is given. There is no dynamic-range or precision assumption beyond the charged exact-real model.

For $v=\mathbf1$, the [earlier certificate](../hs-structure/certificates.md#counting-tree-components) can specify which nonzero rows to read. Here we **find** them at essentially that cost. For arbitrary $v$ the same certificate idea uses $\|Av\|_2^2=d\|v\|_2^2$. This bound allows quadratic work on a dense image. It is not a near-linear worst-case product algorithm.

## Adaptive stage

Use the [weight path](path.md) with zero prediction and no errors. In place of $d\mathbf1$ start with **known** $g=dv=A^\top x$. On reading row $i$, compute $x_i$ by its dot product with $v$, save it and subtract $x_i A_{i,:}$ from $g$. Use $x$ below also for the remaining unknown vector, with known coordinates replaced by zero. Then
$$
                       R=\|g\|_2/\sqrt d=\|x\|_2
$$
is observable at all times. In particular $R=0$ ends the algorithm, even when there was no promise. For a prescribed error tolerance one can also stop at any certified residual norm. No call to a product solver is involved.

At the start of a stage with $R>0$ save $R_0=R$ and write $x^0$ for the then unknown residual. The quantity
$$
                 M_*=\|x^0\|_1^2/R_0^2
$$
belongs to $[1,d]$ but is unknown. Try $M=1,2,4,\ldots$ through the last power of two at most $d$, using a full scan next if necessary. Each attempt retains the exact row corrections so far, restarts its weight distribution and rejection lists, and aims at $R\le R_0/2$. End the stage as soon as this happens.

Use the one-stage algorithm of [the path proof](path.md#select-one-verified-column) with these changes.

1. Use $M$ in place of $K$ throughout. Use the fixed scale $a=2\sqrt M R_0$, with the actual current residual norm in the stopping rule. Omit trimming and all column corruption checks. Keep paying for the full column on an accepted update.
2. Abort a trial on failure of a requested choice, reaching its horizon, or spending $d M L^{32}$ elementary operations, $L=\lceil\log_2(16d)\rceil$. Retain any completed row corrections. One can interrupt between whole corrections, allowing $O(d)$ extra work. Every output used by the stopping rule is exact irrespective of how poor the guess was.

Once $M\ge M_*$ this stage ends within that trial for sufficiently large $d$. Indeed even if an earlier guess already read some rows, the comparator may use mass $|x_i^0|/a$ on each signed expert, at most $1/2$ total. All rows already corrected have zero payoff. Every current entry of $g$ has absolute value at most $\|x^0\|_1\le a/2$, and the normalized squared mass while continuing is at least $d/(16M)$. This supplies the same levels. These are the only uses of the support bound in the single-stage proof once there is no corruption. In particular $4M^2\le d$ is unnecessary. The time horizon still has $O(L)$ dyadic levels for $M\le d$. The discarded small hats cost $O(1/d)=o(1/\sqrt M)$.

For clarity, the time cutoff dominates the estimates in that argument. Heavy rows cost $O(d M L^{18})$ by (5) there. Rejections per lag, band and level cost $O(d L^9/\beta^2)$ including all the bands checked first. Summation costs $O(d M L^{11})$. Each of the $O(ML)$ updates can form all test lists, levels and the new lag state in $O(d L^3)$ additional operations. For small widths any fallback is harmless. The trials through the first successful guess cost $\widetilde O(d M_*)$ altogether. If the needed dyadic guess exceeds $d$, then $M_*>d/2$ and the scan also fits.

## Amortize over real magnitudes

Every nonempty stage completes at least one more nonzero row, so there are finitely many stages. Let $R_i$ be the initial norm of stage $i$ and $k_i$ the number of nonzero rows corrected during that stage. They are disjoint corrections and $R_{i+1}\le R_i/2$. The contribution to the absolute sum from stage $j$ is at most $\sqrt{k_j}R_j$. Thus
$$
 \sqrt{M_{*,i}}\le \sum_{j\ge i} 2^{i-j}\sqrt{k_j},
 \qquad
 \sum_i M_{*,i}\le 2\sum_i\sum_{j\ge i}2^{i-j} k_j
                        \le4\sum_j k_j .
$$
This proves the charge, including when output magnitudes occupy arbitrarily many scales. One may scan after $d^2$ work if a quadratic cap is wanted.

**Earlier stopping.** For a prescribed residual tolerance $\theta>0$ one gets $\widetilde O(d(1+k+\|z\|_1^2/\theta^2))$ work, where $z$ is the tail after deleting any $k$ entries of the true output. Stop once $R\le\theta$. For stages starting above $\theta$ split the initial absolute sum into the $k$ exceptional entries and the remainder bounded by $\|z\|_1$. For the exceptions use the proof above, assigning any still uncorrected ones to the **last executed stage**, with its starting norm. The partial last stage need not halve the norm. If no stage is needed, stop immediately. For the tail use $\sum_i R_i^{-2}\le 4/(3\theta^2)$ and $(a+b)^2\le2a^2+2b^2$. No part of this comparison requires supplying the exceptional set.

## A small example and the obstruction

At order eight let $r_i$ denote Walsh row $i$. For $v=3r_2+r_5$ the result has just two nonzeros, 24 and 8. Once the first is found, $g$ becomes $8r_5$. Its observed norm divided by $\sqrt8$ is eight. The stage ends, but the algorithm cannot call the product finished until it accounts for the second row as well. An arbitrarily small nonzero coefficient of $r_5$ would still cost only a second stage. This illustrates the energy accounting. The small order can use the fallback.

For a typical flat signing the action is dense. More strongly, any signed unit input meeting the HS limit $\lambda$ has at least $d/\lambda^2$ nonzero raw outputs by Parseval. Thus the charge for explicitly recovering every output is weakest precisely on masks we want to accept. The earlier stopping rule needs an absolute-sum bound on the residual tail. A dense set of moderate coordinates can defeat that condition too.

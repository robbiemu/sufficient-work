# Independent review of the two Kendall pilot bounds

**Verdict.** I support the sharp cutoff in [pilot-six.md](../../t/theory/pilot-six.md) and the conditional count guarantee in [pilot-projection.md](../../t/theory/pilot-projection.md). Both source replays matched their transcripts byte for byte. The [independent check](check.py) also reproduced the decisive constants by different moment calculations. [Input hashes](inputs.sha256) identify the exact revisions reviewed. This is an AI-assisted mathematical review with Python 3.11.15 and its standard library. It uses no empirical results.

Fix two total orders of 64 IDs, including tie priority, before a uniform 32-subset is drawn. Regrouping probes must preserve these orders. The first bad edge count is 505 since 504 discordances give Kendall $\tau=1/2$. Risk is the approval probability on each fixed bad pair. The fraction of bad panels among approvals can reach one.

## Maximum sampled degree

Six settles the [degree-only question](../../t/theory/pilot-degree.md) at 5% risk. The exact worst risk at six remains undetermined. Deleting edges preserves passing samples, and the proof covers all simple graphs after deletion. Omitting a high-degree vertex loses at most $n-1=m_n-m_{n-1}$ edges. Given inclusion, distribute $D+1$ designated neighbors among the other $n-1$ positions, of which 31 are sampled. Counting at most six designated hits verifies all five inductive bounds starting from the trivial one at 59.

For the bounded-degree branch I checked each score table and recomputed moments using finite differences. Expand a score as $\sum_r a_r\binom{x}{r}$. For a pair forced into the sample, expand each score after shifting its argument by adjacency $e$. Two marked neighbor subsets of sizes $r,s$ sharing $t$ members occur together in
$$
\binom{n-2-r-s+t}{n-32}
=\sum_k\binom tk\binom{n-2-r-s}{n-32-k}
$$
draws. Marking the $k$ shared members first gives $\binom ck\binom{i-e-k}{r-k}\binom{j-e-k}{s-k}$ choices. This yields the product sum without enumerating the three sampled neighbor counts in the source. All 55 neighborhood types in a ten-vertex check agreed with direct enumeration.

All 17,098 unscaled rational gaps are positive, and rescaling the five minima reproduces the transcript. In the sum of (2), each diagonal term appears $n-1$ times and covariance terms have the required factor of two. The degree sum cancels the scalar term. For each fixed first vertex, adjacency counts, two-step walks ending elsewhere and the sum of all other degrees cancel the three remaining terms. Thus (1) holds. Completing the square gives $\operatorname{Var}(Y)<a\mu^2$, which forces $\mu\ne0$. Cauchy–Schwarz now bounds the probability of zero score strictly below the specified risk.

Reversing the order of four intact pairs in each of four eights gives 96 sampled inversions and degree six throughout. A 31-edge star fails. For the four universal vertices and six reversed tens, inclusion-exclusion over blocks with nine or ten hits gives degree-seven acceptance $565750599880365/10717100239430354>1/20$ at 516 population inversions.

The adaptive conclusion uses [the pre-ranking oracle](../../t/theory/prehead.md#information-and-an-extension-principle). It requires probability-one approval on every promised panel and no information on unseen rows beyond IDs and public assumptions. Uniform relabeling makes the discovered positions uniform even after padding to 32. Appending unseen IDs identically creates no new discordances. For numerical replies, strict interior scores in the stated free domains permit each such completion with all observed replies fixed. The finitely many histories of the relabeled witness allow a common null set of seeds. This argument would need rechecking under added constraints on unseen scores.

## Total sampled inversions

One 505-edge reduction with $V\le9000$ or $H\ge0$ suffices for the strict 0.049 bound at 57. A single violating reduction does not rule out a different qualifying reduction. The sample alone cannot establish the population condition.

I used inclusion indicators $I_i$ and $S=\sum_i z_i I_i=2Y$. Expanding powers by distinct indices gives
$$
E S^2=(p_1-p_2)V,\qquad
E S^4=p_1W+p_2(3V^2-7W)+p_3(12W-6V^2)+p_4(3V^2-6W).
$$
Conditioning on each edge being sampled and expanding $S^2$ gives
$$
4E[QY^2]=(p_2-2p_3+p_4)(J+2B)+(p_3-p_4)(mV-J)-mp_2 E S^2.
$$
Here $E S^3=0$ by complementation. I computed $E Q^2$ directly from sign products on equal, incident and disjoint edges. All four formulas agree with enumeration of the 70 balanced samples of an irregular eight-vertex graph.

The fourth-moment coefficient of $W$ is negative. Both $J$ and $B$ have positive coefficients in the mixed moment, which enters the majorant with coefficient $-2bc$. Thus the stated lower bounds give upper comparisons, and $b=0$ removes the need for $H\ge0$ in the first interval. The residual variance is affine, already negative at $V=24000$. Each bounding quadratic has positive curvature. The largest of eight endpoint values is $47387553019/968436000000<0.049$.

All 4,048 half-line tests pass. As a second check, each row covers 25,997 integer pairs of sample and complement counts after sorting, keeping the smaller count at most 57, each count at most 496 and their sum at most 505. This includes pairs unrealizable by graphs. The 32-clique with nine swaps has $V=237295/16$ and $H=36625$. Eight universal rows plus the star have $V=339119/16$ and $H=-306059$. The latter has a [nine-row cover](../../t/theory/pilot-cover.md) comprising the universal rows and the center. I checked that cover directly. The separate cover bound was outside this review.

The remaining count question concerns bad orders whose every reduction has $V>9000$ and $H<0$ and escapes other known sufficient conditions. Neither proof licenses taking the union of the degree and count approvals at 5% risk.

## Reproduce from the project root

Run in Bash or Zsh. The independent program reads only certificate literals and transcript values from the supplied calculations. Its [output](check.txt) lists the minimum degree gaps followed by $i,j,e,c$.

~~~sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/six
theory=artifacts/tc-overnight/t/theory
(cd "$review" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$review/inputs.sha256"
python3.11 -B "$theory/pilot_six.py" | cmp - "$theory/pilot_six.txt"
python3.11 -B "$theory/pilot_projection.py" | cmp - "$theory/pilot_projection.txt"
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
~~~

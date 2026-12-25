# Independent review of the bit thresholds and Cartesian counts

**Supports the claims examined.** I checked [the revised note](../../shared/theory/shape-rate.md) against [its digest](inputs.sha256) at base `40977a9`. The revised distinction between raw capacity and rounded field lengths is correct. This is an independent Codex proof audit with a Python 3.11.15 replay.

The result concerns approaching and attaining **both** zero losses with three fixed public books of arbitrary finite real words. Every index triple counts toward capacity. The lower threshold for arbitrary finite laws assumes joint access, nonzero first outputs and rank-$k$ second outputs. The sharp capacity comparison uses the displayed law with $m>k=n$, including its repeated local inputs. This review does not settle general positive loss optima, the training or calibration questions, or performance on deployed models. The verdict here excludes the all-budget and bounded-entry estimates.

## Why the four thresholds survive reallocation

A bounded rate gives finitely many splits and deterministic message tables. On a finite support one can choose a table with combined error at most its expectation, then pass to a constant table along a subsequence. Both predictions converge on every positive-mass atom. For separate senders fix the coins for the entire table. For joint access one can also choose per atom.

The component argument works even if the individual words diverge. Choose a root edge with a nonsingular limiting minor on rows $I$ and columns $J$. Set the root's rows $I$ to the identity by changing inner coordinates. Its incident second words now converge by reading those rows. The chosen one's columns $J$ have invertible limit, recovering the entire root by right inversion. Thus every adjacent second word has full limiting rank by the rank of its product. Repeating this along a tree recovers all matrices. Left inversion recovers each local first vector. A connected graph suffices, and with $h=1$ nonzero local first vectors can all be sent to the same unit vector by separate basis changes in the components.

With $r=2$ and two components each second index has only one incident matrix. For $m=k$ the identity shared word therefore permits $(1,rh,q)$. With $q=2$ and two components each component has one limiting second word $W$. For $n=k$ replace $(U,v,W)$ there by $(UW,W^{-1}v,I)$, giving $(r,hq,1)$. These selections can require the joint input. Both replacements preserve the packed capacity and cannot increase the sum of rounded lengths. The remaining possibilities require at least $8,12,12,18$ triples in the note's row order. The constructions use $8,16,16,32$ triples at the respective first integer rates. No sharpness claim for intermediate integer capacities follows from rounding.

## Direct check of the sharp counts

For $m>k=n$, each exact pair $(F,S)$ has a unique coefficient solving $Sz=F$. The two lows have $z=t/25,2t/25$ because $t^\top t=25$ and $w^\top t=Jt=0$. Highs give $f_j/\lambda$. These eight values are distinct. A private pair fixes $W^{-1}v$, so $hq\ge8$. Also $r\ge p$ by the distinct column spaces. Both inequalities persist under sufficiently small errors. Sharing a matrix forces a horizontal concatenation of second predictions to have rank at most $k$. Sharing a private pair forces the vertical stack of the augmented predictions to have rank at most $k$. For different spaces or coefficients the respective true ranks exceed $k$, and the rank-at-most-$k$ sets are closed. The approaching code meets $8p$.

Below $12p$ there are fewer than $3p/2$ matrix slots. Splitting every high group would need at least $2p-1\ge3p/2$, including the low. Normalize the sole matrix of one unsplit group to $H_i$ by a common basis change. It forces the two independent words $f_j$ and the three words $\lambda I$. Duplicate book entries may be merged. With $8\le hq<12$ the following cases exhaust the possibilities.

* For $h=2$ the lows cannot use any of those three second words by the coefficient test. A common low $U$ would send independent words to dependent nonzero vectors despite being injective. A common $W$ would force a common $U=S_\delta W^{-1}$. Thus $q=5$ and $r\ge p+1$. Separate senders see the same $X$ and the same $Y_2$ on both lows, ruling out this placement even after fixing shared coins.
* For $h=q=3$ the remaining first word must simultaneously equal $\lambda_1t/25$ and $2\lambda_2t/25$. The required ratio is absent from $\{1,3,5\}$.

The three-first-word construction gives $12p$ with local labels. For the joint alternative take $W_j=\operatorname{diag}(25/4,25s_j/(3a_j),1,\ldots,1)$ on low $j$. Then $W_j(a_jt/25)=f_j$ and $U_j=S_\delta W_j^{-1}$ works. This proves the joint minimum $\min(12p,10(p+1))$ and separate minimum $12p$. At $p=8$ the raw counts are $90$ and $96$, each seven packed bits. Rounding $(9,2,5)$ separately costs eight bits. The alternative $(8,3,4)$ still fits seven.

## Boundary checks

* Allow a zero first output at $k=2,m=n=3$. Take second targets $\operatorname{diag}(1,1,0),\operatorname{diag}(0,1,1)$ and first targets $0,e_2$. Distinct row and column spaces force $(2,1,2)$ at two bits. A shared first word cannot be killed by one injective matrix and survive the other. Factor the seconds by the first and last pairs of coordinate columns and their transposes. Scaling the first matrix by $\epsilon$ and its second word reciprocally while using first word $e_1$ approaches zero.
* Change the high modes to $\{1,2,5\}$. Use $v=2t/25$ on both lows and $W=2I,I$ respectively, with $U=S_\delta W^{-1}$. At $p=8$ this gives an exact joint $(9,3,3)$ code of capacity $81$. The mode change therefore lowers the joint capacity below 90. A follow-up is to classify the exact capacity for other finite mode sets.

## Reproduction

The [independent program](check.py) enumerates splits below each threshold and every nonempty graph of used matrix and second indices when all fields have size at least two. For powers of two $2\le p\le64$ it checks the low placements after the unsplit-group reduction. The rational examples verify positivity, local label consistency, book sizes and both products on 72 original draws and 44 changed-mode draws. The script uses $\delta=(120pm)^{-2k-3}$ for $n=k<m$. Nominal entries have denominator dividing $4p$ and magnitude at most 15. Every matrix in the recipe has Frobenius norm at most $30m$ and rank at most $2k+2$, so the note's minor bound permits this choice. The finite checks supplement the arguments above.

From the project root the following commands verify the inputs, [transcript](check.txt) and bundle.

```sh
d=artifacts/tc-overnight/reviews/shape-size
shasum -a 256 -c "$d/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
(cd "$d" && shasum -a 256 -c SHA256SUMS)
```

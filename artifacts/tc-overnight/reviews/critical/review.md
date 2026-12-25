# Critical paths for shared scalar products

**Verdict.** I support the [equivalence, coefficient test and one-sided budget law](../../shared/theory/critical-paths.md) under the stated finite scalar model. The [submitted replay](../../shared/theory/critical_paths.py) matched its [transcript](../../shared/theory/critical_paths.txt) byte for byte. I found no material gap. The [input hashes](inputs.sha256) identify the audited files and their [scale graph](../../shared/theory/scale-graph.md) dependency on checkout base `40977a9`. This is an independent AI proof audit and rational replay by OpenAI Codex.

The [settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) concerns general finite-rate matrix products. The result identifies a sharp effect of factor reuse for one transmitted weight index and real product decoders, fixed finite message alphabets and uncharged precision. It leaves matrix transforms, clipping, overload, rounding constraints that depend on the words, broader codebooks and the role of the nuclear norm open. I checked the local criterion and proof. I did not check the historical citation or the separate finite-cap note.

## Why the two directions work

Take a sequence of caps with all scaled losses bounded. Compactness gives a limiting admissible kernel. Each event of positive limiting probability has a uniform positive mass bound eventually. The predicted product there stays bounded, and its residual is $O(A^{-r_t/2})$ for a positive exponent. A single further subsequence suffices for all such products. This forces agreement at each pair with positive exponent. A pair with exponent zero has one prediction even when its events have distinct targets. Its ordinary cost includes every limiting event with that pair. Lost support can add cost to the sequence. The fixed limiting kernel is available for the construction because admissibility is independent of cap and words.

Dividing weights by their signed root and multiplying private entries by that root gives convergent nonzero factors along a spanning tree. This forces every remaining nonzero equation, including signs. For an active zero pair from $C$ to $E$, its magnitude is asymptotic to $|a_i b_{tj}|s_C/s_E$. Every arrow forces a vanishing ratio, excluding loops and cycles. Along a path of length $L$ the endpoint ratio is $O(A^{-L})$, improving to $o(A^{-L})$ if the path uses even one zero-length arrow. The first component has a private entry giving $s_{\rm first}\ge(\beta_{\rm first}+o(1))/A$. The last has a weight giving $s_{\rm last}\le A/(\alpha_{\rm last}+o(1))$. This rules out $L>2$ and explains the strict test at $L=2$.

At a vertex on a path of length 2, a longer prefix would concatenate with the suffix, since the graph is acyclic. The prefix of length $h$ gives $s_C=\Omega(A^{h-1})$ and the suffix of length $2-h$ gives the reverse order bound. Simultaneous limits of $A^{1-h}s_C$ therefore exist along a further subsequence, are strictly positive and obey both endpoint restrictions. A critical arrow gains exactly its length in height. Squaring its limiting scaled prediction and summing with the limiting pair masses yields (2) as a lower bound, with all omitted contributions nonnegative.

Conversely, if every arrow is critical the original heights suffice. Otherwise the smallest positive arrow slack divided by twice the number of vertices works for the proposed perturbation. Each path using a changed arrow has at least that original minimum slack and fewer arrows than vertices. A critical prefix cannot increase because its old suffix already exhausts the available length. This yields strict height gains above the required lengths for every noncritical arrow, including all zero-length arrows. The two endpoint constraints fit the potentially saturated words. Interior words fit eventually. Inactive vertices can use zero, so the construction also covers the empty active graph. Every nonzero label is realized exactly. The limiting scaled costs are precisely the proposed costs.

For fixed kernel **including masses**, fixed limiting labels and fixed exponents, writing $x_C=\log\gamma_C$ turns each critical term into a positive constant times $\exp(2(x_C-x_E))$. Sublevel tests are convex, with the ordinary costs constant. Discrete support choices and free predictions remain separate. The linear arithmetic count covers a supplied event list and certificate. It excludes optimization, bit growth and selection of the kernel. A single longest-path pass can test step 1 by breaking length ties in favor of paths containing a zero-length arrow. In the program the original forward and reverse passes find criticality, then a further forward pass constructs perturbed heights.

## Independent graph and coefficient checks

The [check](check.py) compares the submitted routines against exact height and loss calculations. For three vertices it tests every loopless directed graph with each ordered pair of distinct vertices absent or of length $0,1/3,1,5/3,2$. The oracle tries all $19^3$ height triples on a grid of ninths. This covers every pattern of strict and weak comparisons. In $3h_i$ keep the integer part and replace the fractional part by its rank among distinct fractional parts divided by three, starting at rank zero. All comparisons of differences to integers are preserved, as are the bounds $0\le h_i\le2$ after rescaling. An arrow is forced tight when no feasible triple gives it extra height. All 46,656 verdicts and all passing critical sets agreed. Separate cases include parallel arrows, a loop and a zero-length step between two positive steps summing to 2.

All additional tables can use distinct $x$ values equal to the state numbers starting from 1, with $y_t=z_t/x$. A signed example has 17 equal masses and exponents $(2,2,4,0)$. Two paths of lengths $1+1$ share a source and a destination with a direct length-2 arrow. Taking weights 0 and 3 as roots, the smallest permitted source scale is $2/A$ and the largest destination scale is $A/2$. These minimize both leading costs for fixed middle scales and labels. For middle scales $g,h$, the two first-task critical magnitudes times $A$ are $6/g$ with multiplicity four and $3/h$ once. The second task gives $6g,6h$. The direct third-task magnitude times $A^2$ is 4. Thus
$$
17^2 c_1 c_2=90^2+18^2(4h/g-g/h)^2 .
$$
The sharp product is $8100/289$ at $g=2h$. The first task also has a slack prediction of magnitude $60/A^2$, whose scaled cost vanishes. On the ordinary task a repeated pair has targets 0 and 2, giving limiting cost $4/17$ at prediction zero. Changing the sign of one root can change the finite residual while preserving that limit. Direct multiplication checked 24 witnesses over three row orders and two caps, including a logarithmic midpoint. The program also rejects invalid endpoints and conflicting labels.

## Exact second budget and changing support

At $(0,4)$ every active second zero arrow occupies the full length 2. Its source has no incoming arrow and its destination has no outgoing arrow. Any such extension would be too long or contain a zero-length arrow at equality. Taking the smallest permitted source scales and largest permitted destination scales minimizes every second cost for the fixed labels. All remaining second factors give exact predictions, so the construction has $A^4D_2=c_2$ even at a zero budget. For the reverse bound take cap minimizers along a finite lower limit. They exist by continuity on compact feasible sets. Necessity yields an actual limiting candidate at most that lower limit. This proves (3), including attainment when finite and divergence when the candidate set is empty.

For a separate check take three states of mass $1/3$ each. Two have targets $(1,1)$ and messages $(0,0,0)$ and $(1,1,1)$ respectively. The third has targets $(-1,0)$ and sends $(0,2,1)$ with probability $q$, otherwise $(0,0,2)$. Let $q$ range over $[0,1]$. The first-task pair $(0,0)$ used by the first state costs at least
$$
 f(q)=\min_m\frac{(m-1)^2+(1-q)(m+1)^2}{3}
     =\frac{4(1-q)}{3(2-q)} .
$$
The minimizing $m=q/(2-q)$ fits with
$$
 u=(1/A,A),\quad v_1=(mA,1/A,-A),\quad v_2=(A,1/A,0).
$$
These give $D_1=f(q)$ and $A^4D_2=q/3$. Conversely the two second diagonals under budget $b/A^4$ force $\min(A|u_0|,A|v_{2,1}|)\ge1-\sqrt{3b}/A^2$. For large $A$ the third state gives $3A^4D_2\ge q(1-\sqrt{3b}/A^2)^4$, hence $\limsup q\le3b$. Since $f$ decreases, the sharp limit is $f(\min(1,3b))$, including both support changes.

At $q=A^{-4}$ use the displayed words with 1 in place of $A$, keeping the same $m$. The disappearing event contributes $1/3$ to the scaled second loss and its limiting graph charge is zero. Removing $q=1$ from the allowed set would also expose the compactness requirement. Taking $q=1-A^{-4}$ with the original words reaches limiting allowances $(0,1/3)$ although every remaining fixed $q$ has positive ordinary loss. Finally, fix $q=1$ and change the second exponent to 2. Both limiting coefficients can be zero, yet the second diagonals force $u_0v_{2,1}\ne0$ whenever they are exact. A hard second budget of zero is then impossible at finite cap.

## Five-state boundary

The off-diagonal terms $u_0v_{1,1}$ and $u_1v_{2,2}$ give the direct inequality
$$
 25 A^4 D_1D_2\ge
 |(u_0v_{1,0})(u_1v_{1,1})(u_2v_{2,2})|^2
$$
by $|v_{1,0}u_2|\le A^2$. The right side tends to one when both losses vanish. This excludes positive exponents summing above four and gives the stated product bound at equality. The proposed middle scale attains the bound and smaller exponents can share the slack.

For the one-sided budget put $k=\sqrt{5b}$ and $t=1-k/A^2>0$. The second diagonals force $A|u_0|,A|u_1|,A|v_{2,2}|\ge t$, and the zero target on $u_1v_{2,2}$ forces $A|u_1|\le k/t$. Hence $k\ge t^2$, eventually impossible below $k=1$. Least squares on the first shared private word gives $D_1\ge t^4/(5(t^4+k^2))$. This tends to the value attained by the displayed construction for $k\ge1$. Direct products checked 66 upper-edge cases, 54 slack cases and 12 one-sided cases.

The distinction between a limit and a finite-cap optimum matters. At $A=2$, $b=1/5$, use
$$
 u=(1/2,16/31,2),\quad
 v_1=(2,1984/1985,1/2,0),\quad
 v_2=(2,31/16,961/2050,0).
$$
Then $D_2=64/5125<1/80$ and $D_1=961/9925<1/10$. This confirms the scope of the limiting claim. A follow-up is to determine the first finite-cap correction at the threshold $b=1/5$.

## Reproduction

Run from the project root in Bash or Zsh. I used Python 3.11.15 with assertions enabled. The [additional transcript](check.txt) records the finite tests.

```sh
set -eo pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
review=artifacts/tc-overnight/reviews/critical
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd "$theory" && python3.11 -B critical_paths.py | diff -u critical_paths.txt -)
python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
```

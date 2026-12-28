# Scalar product codes at zero error

**Verdict.** I support the [scale graph proof](../../shared/theory/scale-graph.md) and [exact faces](../../shared/theory/exact-faces.md) under their stated encoder and decoder contracts. Both transcripts reproduced byte for byte. I found no material gap. The [input manifest](inputs.sha256) pins the two notes, their programs and outputs, the [source family](../../shared/theory/attainment.md) and the [settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

The conclusions concern finite scalar sources, one shared index, fixed real product decoders and squared errors. The bit charge covers the fields. The cap limits magnitudes and leaves precision free. The criterion also asks for matrix products, transform and clipping choices, rounding couplings, general vector and nested codebooks, overload and the role of the nuclear norm. Those questions remain open from this evidence. I checked the supplied criterion locally. This is an AI proof audit and rational replay by OpenAI Codex.

## Fixed assignments and free encoders

Positive event mass forces convergence of each predicted product when the sum of losses vanishes. A pair cannot converge to two labels. On each nonzero component divide the weight words by the signed root weight and multiply the private words by it. The spanning tree determines finite nonzero limits, so every remaining edge must satisfy the same equations. This also determines products on missing pairs inside a component. On a zero edge between active vertices the ratio of root magnitudes must tend to zero, which excludes loops and directed cycles. Any such edge excludes finite exact words.

For a path of length $L>0$, the product of its predicted magnitudes is asymptotic to a positive constant times the first root magnitude divided by the last. A private word at the start bounds the numerator below by a positive constant times $1/A$. A weight at the end bounds the denominator above by a constant times $A$. Some edge therefore costs at least order $A^{-4/L}$ in squared error. The fixed kernel supplies a positive lower bound on these edge masses. Scaling a component of depth $d$ by a constant times $A^{-1+2d/L}$ gives the matching upper bound, including skipped levels. With no arrows, setting inactive vertices to zero works exactly.

The delicate local step preserves repeated observations. If every private index of a task is active, every original sink must contain one of them. A weight occurrence in that sink with a zero target for this task would itself give an outgoing arrow. Moving the observation $y_t=0$ to an inactive index or a sink leaves all nonzero equations intact. For $x\ne0$ this handles every zero target. Only $x=0$ can still create a zero edge into a nonsink.

An inactive weight can serve every occurrence of $x=0$. If all weights are active and there are at least two nonsinks, select one weight in each of two nonsinks and scale each component so that its selected weight is 1. Redirect **every** nonzero input using the second weight to the first. The two sets of private neighbors along nonzero edges are disjoint. Identifying those two weights preserves a simultaneous solution of all nonzero equations. No sink is identified, and the vacated index can serve all occurrences of $x=0$. With at most one nonsink the original height already suffices. Joint encoding can simply redirect the private assignment for each zero target. Random seeds fixed before the draw reduce the free sum objective to finitely many tables. The same reduction works on an exact face because the exact coordinate must vanish almost surely.

### A local example with no spare word

Use four equiprobable triples $(1,0,1),(2,2,0),(3,3,3),(0,2,3)$ with fields $(3,2,2)$. Assign weight indices $P,P,Q,R$ at $x=0,1,2,3$. Let first inputs $0,2$ share $v_Q$, with $3$ using $v_R$. Let second inputs $0,3$ share $w_R$, with $1$ using $w_P$. There are no spare words. The arrows include $P\to Q\to R$ and $P\to R$.

Move the first zero input to $v_R$, send $1,2$ to $P$ and send $0$ to the freed $Q$. At $A\ge3$ use
$$
(u_P,u_Q,u_R)=(4/A,0,A),\qquad
(v_Q,v_R,w_P,w_R)=(A,9/A,A/4,9/A).
$$
Each task has one nonzero residual $36/A^2$ and loss $324/A^4$. Exact local operation would force a zero word in each private book. The two remaining words must agree at $(3,3,3)$, forcing three distinct nonzero weights proportional to $1,4,9$ plus a zero weight. There are only three slots. Of 5,184 local maps the graph program rejects 5,112 and finds 24 at height one and 48 at height two. Separately, direct cycle checks on 9,216 signed tables selected 402 with height two. All 402 passed after reassignment, with both losses divided by 16 on doubling the cap.

## Leading coefficients and budget equality

Along a bounded scaled-loss sequence, pass to a convergent kernel subsequence. All events of positive limiting probability eventually have masses bounded below, so their residuals are $O(A^{-2})$. This suffices for the tree and path arguments on the limiting support. Height at least two contradicts the scaled bound. The internal missing-pair limits imply
$$
\liminf A|u_i|\ge |a_i|\beta_C,\qquad
\liminf A|v_{tj}|\ge \alpha_E |b_{tj}|.
$$
Summing nonnegative contributions gives (1) in the note. Vanishing masses can add cost. Every component with an outgoing arrow at height one has no incoming arrow, so source scales $\beta_C/A$ and destination scales $A/\alpha_E$ attain all coefficients simultaneously for sufficiently large $A$. This gives a feasible construction even at $c_2=b$, including $b=0$. Conversely a finite lower limit of capped optimal first coefficients yields a limiting admissible kernel with $c_2\le b$ and $c_1$ at most that lower limit. This proves existence of the right-side minimizer whenever finite, without assuming continuity across support changes.

### A signed test with missing pairs

Use weight factors $(2,-3)$ and private factors $(-5,7)$ in one component, $(-4,9)$ and $(-2,3)$ in another. The private factors in each component are for tasks one and two respectively. The first component observes products $-10,15,-21$ and omits $14$. The second observes $8,-12,27$ and omits $-18$. The missing products follow by division, for example $(-10)(-21)/15=14$. Take these six events and two zero events with mass $1/8$ each. Unused task outputs use an inactive private index. On the first zero event use the second component's first private word with first-component weight index 0 or 1 with probabilities $1-t,t$. On the other zero event use the second component's second private word with the reversed probabilities. The [check](check.py) verifies at five values of $t$, three row orders and two caps that
$$
(c_1,c_2)=\frac{1}{8}\left((1-t)252^2+t\,378^2,\ (1-t)567^2+t\,378^2\right).
$$
Within this prescribed segment $0\le t\le1$, $c_1$ increases and $c_2$ decreases. At budget $b=c_2(t)$ the sharp first coefficient is $c_1(t)$, including the two support changes at the endpoints.

Compactness and cap independence matter. Take two equiprobable inputs $(1,1,1),(1,2,1)$ with one weight and one second private index. The first private field uses index 0 in the first state and uses it with probability $t$ in the second, otherwise using index 1. Every $t>0$ creates a label conflict. For $A\ge2$, a weighted mean gives minimum first loss $t/(2(1+t))$ with second loss zero. If $0<t\le1$ is allowed, choosing $t=A^{-5}$ makes both scaled losses vanish with no passing kernel in this nonclosed class. If the allowed set is the singleton $t=A^{-4}$ at each cap, the limiting kernel has zero coefficients while the optimal scaled first loss tends to $1/2$.

## Exact faces and one-bit counts

On the whole local family, exact second products exhaust the $q$ private indices at one high weight. The two zero second targets need zero weights, giving first cost $c^2/N$. Exact first products force the high grid up to one gauge. The zero state needs weight zero and the low state must reuse $s a_r$. In scaled second coordinates the mass at zero is $a_r^2$ and each positive integer has mass $T=(h-1)\sum_i a_i^2$. A colliding positive pair costs at least $T/2$, and a pair containing zero costs at least $a_0^2T/(a_0^2+T)$. Since $T\ge a_0^2$, merging 0 and 1 at $r=0$ attains the latter, also for $q=1$. The check covers 4,592 choices of reused weight and set partition over 18 alphabets. The uncapped sequence drives both errors to zero, proving the positive-budget infimum and the failure of attainment for $0<B<B_*$ with $B_*=a_0^2T/(N(a_0^2+T))$.

A consistency check links the local family to (1). In a passing deterministic map every high weight pairs with all $q$ distinct second words. Thus $w(0)=w(r)$ for some $r\ge1$, and neither $x=0$ nor $x=1$ can use a high weight. They share the last weight. Identifying the low first word with a high private word would create a loop. With $a_*=a_{p-2}$, the resulting coefficients are $((c a_* b_0)^2/N,2(c a_* r)^2/N)$, checked on 63 maps. At $r=1$ these agree with the source construction. A natural follow-up is to compare this pair with joint encoding for larger fields.

On either joint one-bit exact face the three distinct target values $0,4,8$ imply that one weight is zero or that the weights are proportional to $(1,2)$ in some order. In the latter case the zero consumes one private word and the positive targets share the other. For each table and each possible normalized weight pair, the check separately minimizes each private entry by least squares. It confirms the first loss at exact second output and the second loss at exact first output as $(10/3,4/3)$ jointly and $(4,2)$ locally.

For vanishing losses both weight indices must be used on the three positive-first states because their second targets are distinct. Both first private indices are needed because the absolute first-over-second prediction ratios approach infinity, 2 and 1, counting a zero denominator as infinity. The first zero then requires distinct scales. Each scale needs its own first word on these positive-first states. Each scale therefore gives a single positive first target. The two high states share their weight since the low target differs. The high states exhaust both second words, forcing the low state to the smaller weight. There are eight index relabelings. The two zero second targets can select their second words separately under joint encoding and must agree locally. This gives the joint counts $8,16,8$ at $(256,128),(256,320),(256,512)$, with only the outside two groups locally. The direct two-weight calculation agrees with the graph checker on all 4,096 joint tables, including the 256 local ones. Drawing whole joint tables from a limiting kernel and using its common construction preserves the coordinate lower bounds under averaging. For $b<128$, the infinite scaled first optimum is consistent with feasibility of exact second output.

## Reproduction

Run in Bash or Zsh from the project root. I used Python 3.11.15 with assertions enabled. The additional [transcript](check.txt) records finite checks. The general claims rely on the arguments above. The check imports the submitted graph routines for comparisons and explicitly constructs the additional cases. It uses no previous review.

```sh
set -eo pipefail
review=artifacts/tc-overnight/reviews/scale-graph
theory=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd "$theory" && python3.11 -B scale_graph.py | cmp - scale_graph.txt)
(cd "$theory" && python3.11 -B check_exact_faces.py | cmp - check_exact_faces.txt)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```

# Independent review of the two-circle minimax law

**Verdict.** The sharp law holds for every second-task distortion budget under the stated joint encoder, fixed fields, public books and full product of unit circles. The five-bit example meets the optimum among all 32 paired outputs with the given plane and radius constraints. The proof also works for a zero radius, ties and nonconvex compact radius menus. I found no failing replay or mathematical blocker. The cardinalities count available labels, so several labels may give the same vector, for example at radius zero.

This is an independent Codex review using OpenAI GPT-6 and Python 3.11.15 on 24 December 2026 UTC. The precise model variant and client version were unavailable. I used local sources only. The reviewed files in `artifacts/tc-overnight/shared/theory/` have these SHA-256 digests.

| File | SHA-256 |
| --- | --- |
| `charged-circles.md` | `140fef7774db146845d5c799b9601a6b788840ebba20203e20d86d4e62cd4946` |
| `check_circles.py` | `0434711f1370f7353083e8e3b896d47912fff0ecf91c9f4d8ac9c3d8b2a46988` |
| `check_circles.txt` | `5daa2aa9da890d2d49f115abb65337f5256792a4bd4c03e5a36abcf59ba0ea17` |

## Proof audit

**From radii to arcs.** At angular separation $x$ the loss is $(r-\cos x)^2+\sin^2 x$. For fixed $r\ge0$ this loss is nondecreasing on $[0,\pi]$ by the cosine rule. Compactness gives a continuous minimum $J_t$ and a minimizing radius at every endpoint. For any allowed loss $D\ge J_t(0)$, a single fixed radius minimizing at the largest acceptable angle $x$ covers the whole closed arc up to $x$. No allowed word covers more than the fraction $x/\pi$. If $D<J_t(0)$ even one direction is impossible. When $0$ is allowed and $D\ge1$, a zero word covers the entire circle. For unrestricted radii a cap of one suffices because $\cos x\le1$.

**Necessity.** At limits on the two losses write $g,h$ for the two fractions after multiplying by the private label counts and capping at one. In each mode the accepted pairs lie inside the product of two unions of arcs, with measures at most $g,h$. Averaging mode multiplicities over the second circle produces a direction accepted by at most $\lfloor Mh\rfloor$ modes. All first directions paired with that point must be attainable. Interchanging the circles gives both inequalities
$$
\lfloor Mh\rfloor g\ge1,\qquad \lfloor Mg\rfloor h\ge1.
$$
This requires both fractions to be positive. Equivalently the least possible mode count, if the inequalities suffice, is
$$
\max\left\{\left\lceil\frac{\lceil 1/g\rceil}{h}\right\rceil,
             \left\lceil\frac{\lceil 1/h\rceil}{g}\right\rceil\right\}.
$$
For fixed $M,h$ this gives $g\ge\max\{1/K,q/M\}$ with $K=\lfloor Mh\rfloor\ge1$ and $q=\lceil1/h\rceil$. Monotonicity then gives the claimed lower loss even when $J_1$ has a plateau.

**Sufficiency.** A regular $m$-gon pulls back a single width-$g$ interval under $u\mapsto mu\bmod1$, and the second polygon does the same for $h$. When $Kq\le M$ a grid of spacings $1/K,1/q$ fits. Otherwise each closed second interval of length $h$ contains at least $K$ consecutive centers of the cyclic $M$-grid. For $p=\lceil M/q\rceil\le K$, the first coordinates of $p$ such centers have successive gaps $q/M$ and one closing gap $1-(p-1)q/M\in(0,q/M]$. No coprimality is required. The minimum is attained with one chosen radius per polygon. Empty extra modes can simply remain unused.

**Implementation.** With invertible $A$ the encoder can select $G=A^{-1}U_s$ after seeing both inputs. The right metric is exact because $\|c_t-U_sv\|^2=\|U_s^{-1}c_t-v\|_{U_s^\top U_s}^2$. Thus conditional nearest choices independently preserve both inequalities. Mode-dependent private books implement arbitrary output lists. In orthogonal planes simultaneous block rotations act on fixed private books, so the two outputs genuinely use one weight. In fact, if $P_1\cap P_2=\{0\}$ one can define $U_s$ by the two independent rotations on their algebraic direct sum and the identity on a complement. It is invertible and an isometry within each plane. Ordinary Euclidean nearest still works there, even if $U_s$ fails to be globally orthogonal. This extension requires a trivial intersection.

## Five bits and boundary cases

The eight weights and two signs per plane give the 32 phase pairs $((6s+16i)\bmod32,(2s+16j)\bmod32)/32$. At angular tolerance $3/32$ turn each has widths $6/32$ in both coordinates. The direct check covers every elementary cell. For **any** 32 allowed pairs, reducing the first width strictly below $6/32$ leaves some first point in at most five modes. Their combined second width is at most $30/32$ at the proposed second budget. This proves optimality even for the unrestricted joint code. The same argument applies with radius cap one, since $J(x)=\sin^2 x$ near $3\pi/16$ is strictly increasing there.

With unit radii and $h=3/8$, $M=8$ gives $K=q=3$ and $g_*=3/8$. Area alone would allow $g=1/3$, but $\lfloor8/3\rfloor(3/8)=3/4$. Just below that budget $K=2$, $q=3$, so $g_*=1/2$ and the first loss jumps to $2-\sqrt2$. Below $h=1/8$ even the second circle cannot be covered. Two independent fixed fields at total cost five have at most four labels in one field. Its angular radius is at least $\pi/4$, attained using the two-bit and three-bit regular polygons. Repeating the three shared bits separately raises the cost from five to eight.

A discontinuity in the radius choice also behaves correctly. Take $M=3$, $m=n=1$, $\mathcal R_1=\{1\}$ and $\mathcal R_2=\{0,1\}$. For $B<1$ each second arc is shorter than one third of the circle and the demand fails. At $B=1$ use the zero second word in every mode and an equilateral triangle on the first circle, giving worst first loss one.

## Information, precision and scope

The payload charges the common index once and the two private indices separately. Public real bases, radii and matrices belong to the preinstalled design. There is no per-message real side information. A design may depend on the agreed budget. An arbitrary compact subset of reals need not have an effective representation. The result is a mathematical optimum, with no general finite-precision guarantee for installation or endpoint decisions.

One can avoid using a possibly irrational $h$ in the design. Replace it by $h_0=\max\{K/M,1/q\}\le h$. Then $\lfloor Mh_0\rfloor=K$ and $\lceil1/h_0\rceil=q$, so the first bound stays sharp and $J_2(\pi h_0/n)\le B$. All required turns are rational. The radii for rational finite grids or rational caps and the rotation entries in the public bases are then algebraic. The input comparisons still require exact handling of ties.

For fixed words, scanning costs $M(m+n)$ distance evaluations and the breakpoint sort takes $O(M\log M)$ comparisons. This presumes precomputed outputs or separately charged matrix applications. For the direct lookup, lift the first compressed phase relative to the first eligible center, round its displacement divided by $q/M$, clamp to the index range, and test both end centers for wraparound. A bounded number of phase operations assumes access to phases and exact rounding. Computing both target products costs $O(k^2)$ dense arithmetic and explicitly forming the gauge can cost $O(k^3)$. The payload comparison gives no timing or storage advantage by itself.

If $s$ must be chosen from $A$ alone, fixing $A$ leaves one mode while both targets vary. Two labels per task then force worst unit-radius loss at least two. This distinguishes the result from the static calibration in `artifacts/tc-overnight/plans/shared.md`. Under the current GaugeFloors criterion in `records/0585605a-3177-413b-bb21-54c7ccb3eab2.md` (SHA-256 `6604f41b54b8110c2d62680f9845f556a04f2d1467188832aceee4ae2ca6ce92`), this establishes a sharp vector-quantization regime with reuse and an output radius constraint. This result leaves the general source, arbitrary fixed codebooks, correlated rounding and nested lattice problems unresolved. One follow-up is to characterize when fixed private books can still attain the bound on intersecting planes.

## Replay and independent checks

Run the first pipeline beside the supplied check and the second beside this review.

```sh
set -o pipefail
python3.11 -B check_circles.py | diff -u check_circles.txt -
python3.11 -B verify.py | diff -u verify.txt -
```

The supplied replay matched byte for byte with 576 grid, 432 step and 48 infeasible cases, the five-bit thresholds and 261 mixed-size polygon trials. The independent standard-library check imports none of that implementation. Its SHA-256 is `25c781b2fd4958ac77b84b292bd96a26dfd84f91def9814f8552b488940f72e1`, and its saved output has SHA-256 `349c3230291c5ad6ea9d0e593219f49faeeca61f319f7e293a69e9e59deff011`.

For sides $a/d,b/d$, all continuous covers give discrete covers. Choose a common offset in each axis so that the $d^2$ translated grid samples avoid every rectangle edge. Each rectangle then covers exactly $a$ consecutive columns and $b$ consecutive rows modulo $d$. Conversely, any such discrete cover gives a continuous one using closed grid cells. The search fixes one rectangle by translation, branches on all placements covering an uncovered cell and prunes by area. It found the claimed minimum in all 120 cases $1\le a\le b\le d\le8$, including 57 strictly above the rounded area bound. An initial slow search was interrupted and the cell order changed to keep the longer side contiguous. All cases then finished.

Exact turn arithmetic checked 15,680 phase lookups at arc endpoints and intervening midpoints in 121 designs. The 32 five-bit pairs covered all 1,024 elementary cells. Integer square-root enclosures of $\cos(3\pi/16)=\sqrt{2+\sqrt{2-\sqrt 2}}/2$ give worst losses between 0.3370607753 and 0.3370607754 for unit radii, between 0.3086582838 and 0.3086582839 for cap one, and between 0.4185303876 and 0.4185303877 for cap one half. The finite checks supplement the proof.

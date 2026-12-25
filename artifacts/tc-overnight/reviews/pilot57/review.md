# Independent review of the 57-inversion pilot

**Supports the three conditional bounds.** I checked the arguments and
replayed the pinned code on base
`40977a929f31b931c4372f2c9e1d462c6d3c5b1b`.
The [input manifest](inputs.sha256) identifies the exact evidence.
This is a Codex model review of mathematical and computational claims.

Fix the two total orders on 64 IDs before a uniform 32-ID draw. Break
ties consistently. A bad order has at least 505 disagreements since 504
gives Kendall $\tau=1/2$. Let $X$ count sampled disagreements and put
$D=\binom{64}{32}=1832624140942590534$.

| Sufficient population condition | Upper bound on $\Pr(X\le57)$ |
|---|---:|
| [Twelve deletions](../../t/theory/pilot-global.md) leave at most two edges | $91221158388108425/D$ |
| [Nine deletions](../../t/theory/pilot-residual.md) leave at most 31 edges | $91324341290165553/D$ |
| [Seven universal vertices](../../t/theory/pilot-swap.md) leave maximum degree at most three | $448317/8997500$ |

The largest bound applies throughout the union. Each fixed graph needs
only one certificate. The denominator exceeds twenty times the second
numerator by 6,137,315,139,279,474. The conditions must be justified
independently of the draw. These results leave the unrestricted 5%
cutoff and the exact maximum risk at 57 on this union open.

The [strict witness at 58](../../t/theory/pilot-cover.md) satisfies
both deletion conditions. Counting its samples directly gave
$96614758329996907/D>1/20$. Hence 57 is sharp for the union and for
each deletion class. The witness gives no sharpness claim for the
seven-universal class alone. Under the [pre-ranking assumptions](../../t/theory/prehead.md#information-and-an-extension-principle),
every witness restriction with at most 58 inversions extends to a
population with at most 58 by appending the unseen IDs identically.
This preserves the deletion conditions. Uniformly relabeling the
strict witness makes even padded adaptive probes see uniform positions.
Under the free numerical domains or comparison access, probability-one
approval of every such extension therefore forces risk above 5% for
some relabeling. The pilot is assumed to have no side information
about unseen IDs.

## Checks on the relaxations

**Twelve deletions.** Discard the at most two ordinary edges, then
trim to 503. Both steps can only enlarge the pass event. There are
$690-503=187$ missing pairs touching marked IDs. Write $d$ for the
third smallest ordinary degree of a marked ID. The average missing
ordinary count per selected core row is at most $52-d$, while the
average ordinary degree per selected auxiliary row is at most $d$
when any are selected. Thus even the two rounded-up
support sizes fit disjointly. Separating an overlap changes the
two site weights from $(r-k,0)$ to $(r,-k)$. This cannot decrease
the hinge sum on samples choosing exactly one site. For larger core samples,
subset sums of each concentrated vector are affine in that vector.
Convexity permits concentration separately. The increasing increments
in the missing-pair argument then justify sorting the two vectors
together. Clipping $u$ at $\lceil9M/2\rceil$ still allows all nine
rows' contributions.

I checked that [the implementation](../../t/theory/pilot_global.cpp)
allows cancellation in the small pair tables, charges each missing core
incidence eight times in the pair budget, and uses all auxiliary flags
in the refined branch. The preliminary branch permits all three missing
pairs while leaving the full budget available. The independent replay
counts the 17,746 surviving degree triples and recomputes the four
symmetry types at $(16,16,16)$ using two-point cost mixtures. All
three missing auxiliary pairs give the largest bound there.

For the direct example the ten positive sites have weights $3$ nine
times and $2$ once. The two remaining active sites each have weight
$-1$. Taking only the positive sites among these twelve gives $Z=29$.
Exactly $\binom82=28$ of the 84 core triples have the exceptional row,
giving $29+5\ge33$ instead of $29+3<33$. Counting all ordinary choices
gives 8,143,660,543,200 passes against an upper count of 124,370,623,104,000.

**Nine deletions.** First trim to 505 edges if needed. If $m\le5$
ordinary edges remain, deleting up to three endpoints leaves at most
two. If the residual maximum degree exceeds $m-5$, remove that vertex
to leave at most four edges, then remove up to two endpoints. This
covers the cases outside the square bound for $6\le m\le31$.

For two marked rows, $X=61-e-Z+R$ and a pass requires $R\le Z-4+e$.
The square is at least one on a pass and nonnegative elsewhere. In
the ordered pair expansion each $U_E$ occurs $2(m-1)$ times before
multiplication by $m$. The incident-pair cap is valid even when the
disjoint bound is larger, since the formula uses only the positive
part of the difference. Independent choices of endpoint labels and
overlaps enlarge the bound. The maximum nonnegative pair gain times
$u$ covers every assignment of the missing marked pairs. The triple
bound uses nested missing sets and rounds upward. I checked the sorted
profile recursion and the monotone zero cuts in
[the source](../../t/theory/pilot_residual.cpp). A separate partition
recurrence confirms 7,186,182 profiles. All 26 reported maximizing
profiles have $u=0$. Independent endpoint multisets and weighted subset
counts recover all 26 values.

**Seven universal vertices.** The ordinary graph has at least
$505-420=85$ edges and at most $\lfloor57\cdot3/2\rfloor=85$.
This forces a single degree-two vertex. Given one sampled universal
vertex, a pass means at most 26 ordinary edges. Each swap uses one of
31 deletions and one of the 26 originally unselected vertices.
Reversibility gives stationarity without any Markov assumption on the
two statistics. The candidate degree total after deletion is the
original crossing count minus $d-x$. All feasible indices survive
clipping. Rounding the lower means downward remains conservative.

I rebuilt [the swap table](../../t/theory/pilot_swap.py) using lower
convex hulls. On the resulting 80-step table I also minimized over
integer lists of the prescribed lengths by discrete convolution.
Both calculations give a minimum gap of 48,650 on the 94 states.
Charging every sample with at most one universal vertex would instead
give $375/7198>1/20$.

## Integer ranges

For the global calculation put $h=69\binom{52}{26}$. Unscaled hinges
are bounded by $h$. Interpolation and adding both half-step terms use
at most $36h$ before widening. The wide subtotal is at most
$36\cdot126h$, and division leaves at most $126h<2^{63}$. Products
of ordinary binomial factors are bounded by $2^{55}$. The two-row
envelope is bounded by $36\cdot8\binom{52}{26}$. Capped sample
classes in the final sum are disjoint.

For the residual square, $j\le24-3=21$, so $b_j\le22S$ and
$|\lambda_j(\lambda_j-2b_j)|\le44S^2$. With
$$
 q=(22^2+31\cdot44+930)\binom{55}{30}
   =8572494176561250936 < 2^{63},
$$
the absolute numerator is at most $2\cdot930 S^2 q<10^{33}<2^{127}$
and the rounded quotient before capping is at most $q$. Even charging
36 extra pair gains, all 84 triples and the two smallest sample classes
fits signed 64-bit arithmetic. Both C++ runs also passed undefined
behavior sanitization with assertions enabled.

## Strict examples and the coverage gap

The [independent script](check.py) builds each disagreement graph from
two permutations, conditions on the marked subset, and convolves the
ordinary components. The [output](check.txt) counts all $D$ samples
for each example.

* For 52 ordinary rows and blocks $A,B$ of sizes seven and five, take
  $H=O_{1:15} A O_{16} B O_{17:52}$ and $F=O_{1:52} B^R A^R$.
  Twelve deletions suffice. The maximum degree is 48, so nine deletions
  leave at least $505-9\cdot48=73$ edges. The pass count is
  27,787,097,393,988,783.
* The residual note's six disjoint edges give 54,578,428,334,886,051
  passes. Every twelve deletions leave at least three edges. The swap
  note's example gives 77,121,067,061,744,475 passes and lies outside
  both deletion conditions.
* Start with increasing IDs from 0 through 63. Move the last seven to
  the front in descending order. Among the ordinary IDs, reverse eight
  successive blocks of five, then five pairs. Leave the last seven
  ordinary IDs in place. The ordinary
  graph has $8\cdot10+5=85$ edges and maximum degree four. Even twelve
  deletions leave at least $85-12\cdot4=37$ ordinary edges. The
  [projection statistics](../../t/theory/pilot-projection.md) are
  $V=282671/16$ and $H=-203530$, also outside the two linked ranges.
  This uncovered example has 68,326,830,543,273,659 passes, about 3.73%.
  Can the swap calculation accommodate degree four while tracking the
  sampled degree sum as well as the edge count?

## Reproduction

Run from the project root with Python 3.11 and a C++17 compiler with
signed 128-bit support. I used Python 3.11.15 and Apple clang 21.0.0.
The full profile searches use the supplied C++ programs. The independent
standard-library checks recompute the selected profiles described above.
The projection theorem itself was outside this review.

```sh
set -eu
r=artifacts/tc-overnight/reviews/pilot57
p=artifacts/tc-overnight/t/theory
out=$(mktemp -d)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
(cd "$r" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
for name in pilot_global pilot_residual
do
  clang++ -std=c++17 -O2 -Wall -Wextra "$p/$name.cpp" -o "$out/$name"
  "$out/$name" > "$out/$name.txt"
  cmp "$p/$name.txt" "$out/$name.txt"
  clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all \
    "$p/$name.cpp" -o "$out/$name.checked"
  "$out/$name.checked" > "$out/$name.checked.txt"
  cmp "$p/$name.txt" "$out/$name.checked.txt"
done
python3.11 -B "$p/pilot_swap.py" > "$out/pilot_swap.txt"
cmp "$p/pilot_swap.txt" "$out/pilot_swap.txt"
python3.11 -B "$r/check.py" > "$out/check.txt"
cmp "$r/check.txt" "$out/check.txt"
```

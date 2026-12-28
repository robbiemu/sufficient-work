# Audit of the shared quantization guide

**Supported at the revised scope.** This internal Codex review checked the [guide](../../reports/op4.md) at SHA-256 `6cd5dcb8f74dd878a65691e385a21477fcd2fdc9e9e82b5ea576b061362dcf72`. The original revision `96878e7f1b9d2cdbf25a579e52fc915754792d380e37372685c041f7d6dcaf13` left the fixed-axis and minimum-weight-rank hypotheses implicit. Both affect the answer.

## Two changes of hypothesis

For two unit lines at angle $\pi/4$, a single basis has a folded angle of at least $\pi/8$ on one line. Its loss is at least $\sqrt{1+1/\sqrt2}-1>0.30$. A fair choice of the two aligned bases gives both losses $(\sqrt2-1)/2<0.21$. The revised entrywise program requires a fixed design at each ceiling and simultaneous attainment of the two entrywise bounds at a minimizing orientation for that ceiling. In the reducing-plane theorem each plane receives projection mass two. At equality the rows projecting on a first-task line belong to a common group with the same ordinary angle and both priced amplitudes. Counting those rows makes the total contact cost a whole-plane cost. A basis can still mix members of a group. The four-plane control gives three different contact budgets at price $3/2$ and excludes the stated midpoint from their set. The split-plane deterministic formula requires all activity to lie on the planes. [Manuscript](../../papers/shared.md) · [Weighted proof](../../axes/weighted-global/README.md) · [Earlier check](../weighted-global/review.md)

In the overlapping-triangles example, every ternary row in the supplied hyperplane vanishes on the two special second-task coordinates. The forced correction in the column for edge $24$ is $(-1,1,0,0,0)$. This excludes every finite correction list when the weight has joint rank 14. The same private hyperplane permits a rank-15 weight at width 20. Use an identity weight with five zero columns, put all 15 target rows in the private factor and complete them to span the hyperplane. Independent rounding now copies every target entry adjacently. The guide states both rank branches. The positive gap for the obstructed source concerns each fixed width, and its proof uses failure of the relaxed list even before private rank completion. [Supplied-source proof](../../axes/threewise-source/README.md) · [Earlier check](../threewise-source/review.md)

## Sizes, costs and scope

At width 14 the original incidence pair gives $(P,N_2)=(10875/4096,495/256)$ for 980 bits. In the lower-bound contradiction at most four channels can have zero second private row. The triangle estimates give coefficients $501/8,430/7,52$, each below 64, against a total surplus below $b/64$. With $b=1/128$ this gives the reported $1/8192$ lower bound. Summing the ten absolute edge differences on each of four normalized contrasts gives a feasible upper excess below $0.008130$. [Quantitative proof](../../axes/dependence-gap/README.md) · [Earlier check](../dependence-gap/review.md)

The six-cycle control exhibits the need for the prescribed scalar marginals in the cycle formula. Two positive edges meeting at a row force a disagreement whenever their input signs differ. If both columns serve task two and their signs must be independent, its minimum loss is $1/2$. With just the fair scalar marginals its minimum is zero. The vector-code plateau uses a joint encoder on the full circle–sphere product. The rotation-table coefficient fixes joint spectral multiplicities. The full-coset theorem assumes both senders know the instance and receive independent uniform fine-cell dithers. [Cycle proof](../../coupling/relaxation.md) · [Covering audit](../cover/review.md) · [Table theorem](../../axes/paid.md) · [Sender contract](../../lattices/menus.md)

I recomputed the seven row-run totals, checked the original 50-million allowance separately for each, and read both bank charges and penalty extrema from the archived receipts. The native summaries give 119 and 168 relative-test passes, 168 passing brackets per rule and 83,668,608 bits for either rule. The trained comparison measures squared error against exact products of BF16 operands. The [controls](check.py) and [transcript](check.txt) use local proof files and archived measurements. The six proof and review replays below matched byte for byte. Acquisition, new trained-model measurements and external source verification fall outside this local review.

These checks support sharp answers for the specific encoders in the guide. General finite-rate converses for clipping, correlated rounding, optimized vector and lattice codebooks, and reuse remain open under the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). A further stored-weight result would need to specify what the encoder knows about a later request when it selects the common weight.

Run from the repository root with Python 3.11 and assertions enabled.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
d="$x/reviews/op4-guide"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
for name in weighted-global threewise-source dependence-gap
do
  for prefix in axes reviews
  do
    bundle="$x/$prefix/$name"
    shasum -a 256 -c "$bundle/inputs.sha256"
    (cd "$bundle" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
  done
done
~~~

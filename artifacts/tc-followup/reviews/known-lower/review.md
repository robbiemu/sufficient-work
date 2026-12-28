# Fourteen full probes are necessary with the readout order known

**Supported.** This internal Codex audit covers the [lower bound](../../probes/known-lower/README.md)
at [manifest](../../probes/known-lower/SHA256SUMS) SHA-256
`280d21d29e24e9b4e35d48bea134b4101539e8b23b72c47e8039f6d23e72300f`.
At cap 13, any adaptive rule approving each identical order pair almost
surely approves some fixed failing panel with probability at least
$231449819300/4611371862904>1/20$. The same bound holds in the
[finite classifier](../../probes/same-function.md) with the common
observations specified there.

## Counting the misses

With 2,016 pairs, 504 inversions still give $\tau=1/2$. For head ranks
$i<j$, the pair flips precisely when $i$ is marked in the first half or
$j$ is marked in the last half. Reversing both moved blocks ensures this
also holds for two marks in the same half. The overlap correction is
therefore $ab$ for $a,b$ marks in the respective halves. In the eight-row
example the doubly counted pairs are $(2,7),(3,7)$, leaving 15 inversions.
The [unit-vector formula](../../../tc-overnight/t/theory/prehead.md#information-and-an-extension-principle)
has $1/4<2f-h<3/4$ and unit candidate norm. Its head and full cosines
are $h,f$, so inserting marks past either extreme preserves all other replies.

The [independent check](check.py) minimizes the sum of distances on each
half by mark count and bin sum, then combines the halves and subtracts
$ab$. The five actual minima are **508, 506, 508, 507, 510** in table
order. Direct inversion counts on minimizing permutations confirm each.

For the avoidance count I split the bins into $0,\ldots,3$ and $7,\ldots,4$.
With $n$ probes in a bin, choosing $m$ marks there contributes
$\binom{8-n}{m}$. If the first block supplies $u$ marks of sum $v$,
the reflected second block must supply $t-u$ marks of sum $7(t-u)-s+v$.
This integer convolution reproduced all five class sizes and the total
weight. Among 74,880 histograms only $(5,0,0,0,0,0,0,8)$ minimizes the
weighted misses. The source replay also passed. Its divisions remove
available factors, so each quotient has nonnegative coefficients bounded
by $2^{64}$ and its base-$2^{65}$ digits remain separate.

Run on one perfect panel first. Even after conditioning on the entire
private seed, its padded set of 13 IDs is independent of the marks.
Avoidance preserves the full transcript by induction, including any
early decision. Only the perfect panel's null set of refusal seeds needs
exclusion. Averaging over the finite law gives the fixed-panel claim.

## Extension to one classifier function

Use the zero-logit version. The head cosine increases with $a_i$, putting
IDs in order $16,\ldots,1,64,\ldots,17$. At **rank** $r$ choose slot $81-r$.
Keep all unmarked slots. In increasing rank order assign the first-half
marks slots $1,\ldots,a$ and the last-half marks $81,\ldots,80+b$.
The 16 slots at each end suffice since $a+b\le14$. For slot $k$ use
level $j=8k\le768$ out of 1,064 available levels.

Now let $b$ denote the classifier's query vector on the hidden coordinates.
Only the variable block of each marked matrix row changes. The forward
graph evaluates $A\theta=\ell\delta\mathbf1$ and $b^\top\theta=0$ before
contracting with the input, so all its activations, the function on every
input and the labeled inputs stay fixed. The signed input, multiplier two
and loss derivative $\eta/2$ give unit scale. Differentiating in order
$(u,\theta,A)$ yields $(H_i,A_i^\top,e_i\theta^\top)$ or $(H_q,b,0)$
at the query. Thus every readout gradient, the query and every unmarked
reply agree. Each variable block has length $R$, preserving unit norms.
Put the row differences divided by $\ell$ into a matrix $S$ supported on
private rows and variable columns. Then $S^2=0$, $S\theta=0$, $b^\top S=0$
and $\|S\|_F\le16R/\ell=2^{-12}$. The direct shear right-multiplies $A$
by $I+S$ and left-multiplies $\theta$ by $I-S$. The private columns
$\ell I$ insert precisely the desired differences.

The stride of eight also makes the full dot exact in binary32 with the
original query. The three terms $a_i/2,-a_i/2,3j2^{-34}$ and every
subset sum use fewer than $2^{24}$ units of $2^{-31}$ in absolute value.
With known norms $1,3/2$, division gives the exact level $j2^{-33}$.
I checked all 6,144 ID and slot pairs. This uses the supplied head order
and exact gradients. Exposing $A$ or $x^\top A$ directly would reveal
hidden levels.

## Boundary and replay

For 14 uniform probes, weighting $\binom{50}{t}/\binom{64}{t}$ by class
mass gives mean avoidance $0.03886718\ldots$. This leaves sufficiency at
14 open for the [known-order question](../../plans/known-order.md).
The [deterministic cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
also remains open.

Run from the repository root with Python 3.11.15.
[Inputs](inputs.sha256) · [Output](check.txt) · [Manifest](SHA256SUMS)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
p="$x/probes/known-lower"
r="$x/reviews/known-lower"
for d in "$p" "$r"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
done
python3.11 -B "$p/check.py"
python3.11 -B "$x/probes/same_function.py" | cmp - "$x/probes/same_function.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

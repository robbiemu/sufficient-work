# Supplement on returning whole gradients

This separate deduction uses the [scalar lower bound](review.md) on the
same open family. Keep deterministic preprocessing before the request,
exact answers and the same fixed public data. Give the service even the
fixed candidate blocks $P$ and the query vectors. The full candidate rows
are $[P,H]$ with $HH^\top=G-PP^\top$ positive definite of rank $n$. There
are $n$ free hidden coordinates, orthogonal to every query and readout.
All common orthogonal rotations of the hidden rows are allowed. The
service sees hidden coordinates only in returned vectors. These hypotheses
hold for the constructed family, including the model with hidden feature
tables unavailable for direct inspection.

Let one return be the whole gradient sum with any chosen real row
weights $w_j$. For $q$ adaptive returns a scalar simulator buys at most
$q(q+1)/2$ linear replies. At step $j$ it obtains
$$
w_i^\top G w_j - (P^\top w_i)^\top(P^\top w_j),\qquad 1\le i\le j ,
$$
by measuring each first term. These are the inner products needed to
construct the hidden vector for the new return. The dots with prior
vectors fix its projection onto their span. The remaining squared length
is nonnegative by Gram compatibility. Place that residual along the
first available orthogonalized coordinate axis, using zero for a zero
residual. This handles repeated or linearly dependent weights.

For each transcript prefix and actual $G$, choose any factor $H$ above.
The list $H^\top w_j$ has exactly the simulated Gram, so the map from
that list to the simulated vectors is a well-defined isometry on their
span. Extend it to a single orthogonal map of the hidden space. Rotating
the factor accordingly realizes **all** simulated replies together.
Induction gives exactly the same adaptive weights and stopping on that
realization. It has the original $G$, public data and correct answer
string. A correct vector algorithm would therefore give a correct
scalar algorithm.

* For arbitrary sums, $q(q+1)/2\ge\binom n2$ forces $q\ge n-1$. The
  $n-1$ differences from a reference row determine every centered update.
* For individual rows, the diagonal terms are free. The bound becomes
  $q(q-1)/2\ge\binom n2$, forcing all $n$ rows in the worst case.

Both counts hold with the existential common gap. They charge vector
returns only. The cost of computing a weighted sum can depend on every
row used. Side access to the hidden table or restrictions on admissible
rotations require a separate argument.

For a direct check, the [four-row example](check.py) changes only the
symmetric dot $G_{03}$ by $\pm1/64$ about the threshold realization.
Rows 0 through 2 have equal hidden Grams across the pair, so a rotation
can make those rows identical. In mask-edge order $01,02,12$ the answers
are $111$ and $101$, all gaps exceeding $1/1024$. This illustrates a
fixed missing row. Adaptivity is covered by the simulator.

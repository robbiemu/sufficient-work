# When a supplied private space permits independent rounding

**Supported.** This internal Codex review checks the [supplied-source theorem](../../axes/threewise-source/README.md)
at [manifest](../../axes/threewise-source/SHA256SUMS) SHA-256
`1489df1f544b2ecc899391c12ed85075e0f93b064ed83ebb03128c5299468866`.
For the stated simple diagonal and complete incidence family, three-wise
and full independence permit the same sources at $(P,N_2)$. The inner
gauge may change. I checked both directions of the finite list and
arbitrary padding tests and reproduced the transcript.

## Restoring the two spaces

Under the [conditional contract](../../../tc-overnight/shared/theory/nuclear-axes.md#model),
the operator norms $\sqrt{a^2+nb^2}$ and $\max c_j$ are below one.
At $N_2$ the nuclear dual forces matching support. Simplicity fixes the
top and second private axes up to signed permutations. For first private
turn $R$ and bottom isometry $W$, each column of $WDR$ has absolute sum
at most $n$. Expanding $WD=(WDR)R^\top$ and using the
[simplex inequality](../../axes/simplex-price.md) leaves an excess of at
least $(a-nb)(\|R\|_{1,e}-s)$. Equality forces signed inclusion on the
centered space, a signed permutation for $R$ and adjacent output laws.

After restoration the simple singular lines of $C_2$ allow only equal
signs on paired top and private coordinates. The top $aI$ transfers
those signs to the first private block. Incident columns of $D$ have
nonzero inner product, so an orthogonal bottom map preserves it only if
their signs agree. Connectivity gives one global private sign. The
remaining freedom on the bottom constant line preserves the joint image.
This also controls limits. If the private turns tend to $R_i$, multiplying
the private centers back by their turns gives rows in the closed space
$S$ at every step. The restored limiting rows thus lie in $S$.

## Removing collisions

At a zero output the covariance with either letter detects its own
variance times the partner mean. Three-wise independence kills every
other term. At an adjacent output a unit partner makes the two conditional
means differ by one, exhausting the support interval. The output then
depends on that single letter, and pair independence kills its covariance
with every other letter. A second active term would have a nonzero
covariance. Thus every active pair in a collision is fractional on both
sides.

For a top collision with a bottom-free active channel, its private
fraction forces all other top weights there to vanish. Exchanging its
private row for the whole target row is invertible on the row list
because its old coefficient was nonzero. This clears both top entries
without affecting the bottom. Every remaining top collision now activates
both endpoints in each participating channel. At a bottom collision the
fractional private letter confines the bottom to that pair, and zero sum
forces opposite weights. The two fractional weights in turn isolate the
first private edge coordinate. Applying the same argument from either
endpoint gives identical groups. Any nonzero top contribution of such
a group is active, so replacing the group cannot collide with an outside
top contribution. Splitting each aggregate coefficient into units and
one possible remainder fits in the original slots and keeps the private
line. The product and bottom sums force the weight image at rank $m-1$.
Independent rounding now gives the required adjacent laws.

## Width and padding

Each nonzero channel contributes its private line. A zero product adds
at most one private direction. Hence the extra $\dim S-\dim H$ slots in
(1) are necessary for that list. A largest entry in absolute value
provides bounded rank-one factors and a scaled basis with zero weights
fills the deficit. Equal private kernels identify $Yv$ with $Bv$.
This identification respects the weight kernels on their overlap by
$XY=AB$. Extending on the kernels and lifting any remaining image basis
gives the [invertible gauge](../../axes/network-width/README.md#contract-and-orbit).
For weight rank $m$, identity copying and completion fit by
$\dim S-r=\dim(\operatorname{im}B\cap\ker A)\le k-m$.

For (2) an integral endpoint weight meeting a fractional private letter
supplies a signed incidence column and leaves only integral private
entries elsewhere. A fractional endpoint weight requires a second
fractional weight. Together they isolate the private coordinate. Both
endpoints are then active, and subtracting $bD_j$ leaves integer multiples
of a coordinate row in $S$. Unselected bottom products are ternary rows
in $S$. Conversely, representing the first $n-1$ residual rows in the
integer span and pairing each term with a signed $e_i-e_n$ realizes the
whole residual deterministically by the zero column sums.

## Exact controls and scope

The [separate check](check.py) sums the independent support extrema and
variances entry by entry. The successful width-19 list costs 1,330 bits
and has losses $10875/4096$ and $776209638477371/632321316000000$.
Adding a zero-weight private direction completes the full space at 20.
Two further width-20 checks use edge 45 in the successful hyperplane.

* With a unit first private coordinate use bottom $bD_{45}+D_{14}$
  and correct by $-D_{14}$. The fractional weights sum to $-1$.
  The off-edge unit is essential for zero sum.
* With bottom $D_{45}$ add a second-task unit to the fractional private
  row and remove its contribution with $-D_{45}$ and that unit alone.

In the other hyperplane, exhausting $3^{10}$ ternary assignments on the
five supported labels forces the second coordinates at 23 and 24 to vanish
on every ternary generator. Even relaxing the diagonal restriction on
$L$ forces column 24 of $DM$ to be $(-1,1,0,0,0)^\top$. Thus the relaxed
list fails at every width. At fixed width compactness of turns, bounded
centers and finite laws gives the strict gap since adjacency and triple
independence are closed. This leaves the size of the gap across widths
and the effect of failure solely at completion open.

For the collision on 45, the conditional probability of both weight hits
is $2p^2$ when the private bits differ and zero otherwise. Summing over
all eight bits gives 93 matching binary moments through order three.
The three affected losses sum to $2175/8192$ and rise by $2049/16384$
under full independence at unchanged centers. This endpoint test uses
free real axes and charges every scalar. Paid transforms, clipping and
general vector or lattice codes in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
remain open.

Run from the repository root with Python 3.11.15 and its standard library.
[Inputs](inputs.sha256) · [Output](check.txt)

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/threewise-source" "$x/reviews/threewise-source"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~

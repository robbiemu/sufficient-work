# Review of the finite-width conditional curve

**Supports (W1) under each of the three sufficient tests.** I checked
[finite-width.md](../../axes/finite-width.md) at SHA-256
`864cae1a09ece14da5621d5ffb6dccdfb99afbe07b0b46b11e0d9c0bd7dfaf2d`.
This is an independent Codex proof check and exact computational replay.
The [model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
fixes deterministic axes before rounding, allows arbitrary coupling of
adjacent scalar draws and requires both product means. Each product has
operator norm at most one. Both inputs are available to the sender.

## Converse and feasibility

For integer output $Z$ of mean $t$, the loss is $\mathbb E Z^2-t^2\ge |t|-t^2$.
The entrywise norm dominates the nuclear norm by the triangle inequality
on single-entry matrices. Thus $s<N_2$ is impossible. For $s\ge N_2$
the frame program is feasible by choosing singular axes for task 2 and
extending its left axes inside the joint image. A minimum exists by
compactness. All frame choices extend to ambient rotations because the
two output Grams specify the products up to separate right isometries.

For positive squared row lengths the cost along any weight perturbation
preserving the frame identity is a sum of nonnegative multiples of square
roots of affine functions. With more than $r(r+1)/2+1$ common rows one
can preserve the symmetric matrix and set the initial slope of task 2
to zero. The trace forces both signs
in the perturbation. Orient it so $dF_1/dt\le0$. Both tangent bounds hold
through the first zero by continuity. Each private deletion only needs
one cost, hence one fewer equation. At dimension $d\le3$ the
[reflection](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection)
works because its normal has a coordinate $a\ge1/\sqrt{d+1}\ge1/2$,
giving $d(1-a)/(1+a)\le1$. Rank zero uses empty frames.

The replay uses twelve rows $(e_i\pm e_j)/\sqrt6$ in dimension four.
The ten frame equations and two cost gradients together have rank twelve.
Preserving only the second slope and decreasing the first removes four
rows while strictly reducing both costs. This illustrates the tangent
step without establishing minimal universal widths.

## Lifts

In [the orbit argument](../../../../drafts/gauge-floors.tex), $Yv\mapsto B'v$
is well defined and invertible on the indicated images by equality of
kernels. Their intersections with the weight kernels both have dimension
$b-r$. After extending across the kernels, $a-r$ more lifts complete the
map. This proves sufficiency of (W2) for one common gauge.

1. The prescribed joint image sits inside the first $p\le a$ axes.
   Extend inside the image of the weight and use the partial identity.
   A common finite kernel scaling covers all remaining input entries.
2. In each block the row-space inclusion and dimension bound let us extend
   the private frame so that the rotated $E_i$ contains the first $w_i$ axes.
   The zero extensions are mutually orthogonal across blocks. After
   completing the input rows, the weight complement fits because
   $a+b-r\le k$. Every completion multiplies a zero factor.
3. The four fair switches per image basis vector carry exactly its
   real product with zero decoded product. The four slots for a row
   have zero real product. Input activation implies $Z<|t_j|\le h$,
   so both weight pairs select the same position. Only the first pair contributes on
   the chosen row. Repeated draws elsewhere cancel even for negative
   entries. The fair position gives activation probabilities $h/2$ on
   the selected weight row and $|t_j|/2$ on each corresponding input.
   Transposing this step uses only the entry bound. The first step uses
   the separate operator bounds. Its centers already span both product
   spaces, so disjoint complements require just $a+b-2r$ more slots.
   This argument uses dependence across the factors. Without a successful
   test the converse still holds and attainment requires a separate argument.

## A sharper boundary for the example

The [example](../../axes/two-product-obstruction.md#one-budget-and-two-products)
attains the stated price even at **$k=14$**, the smallest width permitted by
rank. Keep the original products as $T$. Put $P=[e_1-e_5,\ldots,e_4-e_5]$
in five dimensions, take
$X=\operatorname{diag}(I_{10},P)$ and let $Y$ contain the first fourteen rows
of $T$. The last incidence row is minus the sum of the preceding four,
so $XY=T$. Rank fourteen forces both exterior spaces in (W2) to agree
with those of the proposed padded factorization. Use deterministic $X$.
Multiply all four bottom incidence rows by the same Bernoulli variable
of mean $1/128$ in place of their common scale. Every decoded edge then
retains its two opposite signs or vanishes. Round the top rows adjacently.
Zero padding extends this construction to every $k\ge14$.

For the reverse bound, $D_2=N_2$ pins ten distinct left eigenlines to
axes by equality in the nuclear dual estimate. I checked the four-axis
interpolation and the [five-axis length argument](../../axes/simplex-price.md)
used on the remainder. The former gives $20.05$. In five axes a row of
length at most $4/5$ can be deleted by reflection. Otherwise the turning
penalty dominates the quadratic length deficit in (34). This gives 20,
attained by inclusion. The signed permutation comparison survives private
rotations since $1/2>3\sqrt{10}/128$ and
$(\sqrt2-1)/2>20.05/128$. The losses are exactly
$(10875/4096,495/256)$. Test 3 first passes at 116. The scalar payloads
at widths 14, 115 and 116 are 980, 8050 and 8120 bits respectively.

## Replay and scope

Run from the repository root with Python 3.10 or later. The replay uses only
the standard library.

```sh
shasum -a 256 -c artifacts/tc-followup/reviews/frame-width/inputs.sha256
cd artifacts/tc-followup/reviews/frame-width
shasum -a 256 -c SHA256SUMS
python3 -B check.py | diff -u check.txt -
```

[The script](check.py) partitions one shared uniform variable at every
draw threshold and enumerates both fair positions. It checks real products,
exterior spaces, every scalar marginal, output support, product means and
losses. The first three nonzero examples isolate one test each on the same
target, with losses $(43/12,89/48)$. The [output](check.txt) also covers the
other lift direction, rank zero and the 14-slot simplex policy. The checks
at 115 and 116 evaluate the tests and payloads. The universal optimization
claim relies on the proof.

This addresses one correlated rounding regime of
[GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
Real axes are free and all scalar fields cost two bits. Clipping, vector
and nested-lattice codes, priced axes and streaming remain outside the
argument. A follow-up is which joint images admit a deterministic ternary
basis with coupled input rounding at width $r$.

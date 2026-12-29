## Two refinements and sharp examples

The unsigned bound of three is attained even away from the exceptional
parameters. At $q=67,c=13$ the labels $23,39,43$ have key
$(7,8,7,8,-5)$ and restored slots $(-4,4,-4,4,-4)$ in omission order.
The maps $(x-1)/12$ and $(x-23)/(x-13)$ send the first five-set to
the other two. A moving nonzero slot is necessary. At $q=23,c=7$
the labels $3,8,10,21$ have key $(3,2,2,2,-1)$, hence slots
$(0,0,0,0,8)$. The three Klein maps at $c$ take $3$ to the other labels.
This is a four-choice list in a nonuniform history, without a claim of
minimum degree four on the opposite side.

**Generic triples.** In the nonzero moving case a generic parameter
can supply three extensions from one orbit only when all five absolute
moments agree. Indeed one deletion class gives at most two. For two
classes repeat the rank test on three target vectors. Of $16\binom83=896$
systems, 60 are consistent and permit a nonzero moving vector. In each
of these, every coordinate equals either the first or its negative
throughout that system, by testing both equations for rank increase.

**Same signs.** In any history, including the uniform one, a fixed sign
class contains at most two labels from one orbit unless
$c^2-c+1=0$, when the bound is three. Even the root signs alone suffice.
The target signs at $0,1,c$ are
$mT_{fi}T_{fz}T_{iz}$, where $i$ runs over the three corresponding
preimages and $z$ here denotes the preimage of the target extension.
Group compatible maps by these three signs. For one deletion class use
the Klein four for a generic parameter, its union with the coset of a
transposition for a harmonic parameter, or $A_4$ for an equianharmonic
one. The three transpositions exchanging the first mark with another
represent all possible order-eight enlargements since the quotient
$S_4/V_4$ is $S_3$. For two classes use the previous eight maps. The
maxima, in that order, are $2,2,3,2$. The calculations for both refinements
are in `orbit_refine.py`.

In particular a signed subgraph of minimum degree three requires multiple
orbits. On either side, any three neighbors must have different field
labels and at most two can have equianharmonic parameter. Thus each side
has a nonexceptional vertex. Every such vertex must use several orbits.
At $q=151,c=33$, the three labels $15,28,142$ have key
$(18,17,17,17,15)$ and common signs $(-,-,-)$. The affine symmetry
$x\mapsto 1+32x$ cycles the three finite anchors and also these three
labels. This realizes the exceptional bound.

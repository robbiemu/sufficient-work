# Why the fixed centers can all fail

This is a boundary for the **early-exit implementation** of Step B in the [supplied review](../../records/26ba8d24-c1bc-4b06-9195-07695e2f8237.md) when arbitrary permutations are allowed on the exceptional blocks. It uses the last physical representative at each label and tries only the first differing row per quartet. It does not apply to the original single-displacement promise or to [small-bias centers](grid.md#the-fourth-corner). This is a symbolic example at large width.

Use the [two-layer family](grid.md#statement) at $m=2032=127\cdot16$, $k=2m$. Keep the clipping example's $f,E,g,F,\sigma$ from [the two-dimensional obstruction](feedback.md#a-closed-two-dimensional-space). We change only $\pi_b$ on 127 selected unit blocks. Put $b_*=15$ (four low bits set). Dephase using row $(0,0)$ and column $(b_*,0)$. All the permutations we choose fix zero.

## Force the first panel

Index the $m$ coordinate words $e_j$ cyclically. Place the zero row first, then
$$
  (e_j,e_j+e_{j+1})\quad(0\le j<m),\qquad
  (0,e_j)\quad(0\le j<m)
$$
in that order. All these rows have $a\in E$. Put all other such rows before every $a\notin E$. On ordinary columns the retained binary map is
$$
 (b,v)\mapsto (b+b_*+Tv,v),\qquad (Tv)_j=v_j+v_{j+1}.
$$
Put the ordinary preimages of zero and the $k$ consecutive unit labels first. They exist because the required changes in $b_*$ have weight at most two. Each time the first two columns with zero current tag are the anchor and the next unit preimage. The first distinguishing row is the next listed row. All these bits pass the independence test. After $k$ pivots the ordinary columns give more than $7n/8$ occupied labels, so the early exit occurs. List the 127 selected blocks last.

## Cover every tested label

Give the $k=127\cdot32$ panel positions colors in the nonzero seven-bit vectors, each repeated 32 times. Assign one selected unit block $b$ to each nonzero seven-bit $h$. In that block let $I_h$ include all positions of colors orthogonal to $h$ and the support of the offset $(b+b_*,0)$. There are $63\cdot32=2016$ positions of the former kind, so $|I_h|\le2021$.

The actual labels on this block have that offset plus the vector of pairings of $v$ with the $\pi_b(a)$ for the $k$ panel indices $a$. These indices are distinct and nonzero. Prescribe distinct unit images for the indices at positions in $I_h$. Give every remaining panel index a distinct nonzero image in the unused coordinates. For $s=|I_h|\le2021$ this is possible since $2^{m-s}-1\ge k-s$ (at $s=2021$ the counts are 2047 and 2043). Thus all labels supported on $I_h$ occur by varying just the corresponding coordinates of $v$.

Every corner tested by centers of weight at most four has weight at most six. For the at most six colors of its support some nonzero $h$ is orthogonal to them all. Hence all four last representatives in every trial are selected exceptional columns, possibly from different blocks.

## Arrange that the first witness is useless

Choose $m$ independent nonpanel indices in $E$ fixed by all $\pi_b$. This is possible greedily. The largest proper subspace has size $q/2$, while $|E|=(q+\sqrt q)/2$ and only polynomially many positions or images have been used. For each selected block $b$ and bit $i$ choose a further distinct index $a_{bi}\in E$. Send it to $a_{bi}+e_i$ at that block and fix it elsewhere. At each choice avoid all assigned sources and conflicting images, again only polynomially many. Complete the partial injections to permutations.

If a quartet product agrees with the anchor on all rows with $a\in E$, consider first the rows $(u,0)$. They force the sum of its four $b$'s to vanish. The fixed independent rows at $u=0$ force the sum of its four $v$'s to vanish. The additional rows $(0,a_{bi})$ force the sum of $v$ within each selected block to vanish bit by bit. Now the product agrees on **every** row. Indeed for $a\notin E$ the outer permutation is identity, the graph bit vanishes on unit blocks, and the inner terms cancel within each block.

Consequently any differing row encountered first has $a\in E$. Its ideal bit is affine in the retained bits and it fails the independence test. Trying every listed quartet leaves the width at $k$. This explains why an abundance of ordinary columns alone cannot justify these particular representatives and centers.

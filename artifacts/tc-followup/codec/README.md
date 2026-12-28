# Indexing a 15,928-bit optimal packet without enumerating the gains

The [fixed-bank upper bound](../reviews/price/upper.md) covers 76 tile switches at width 896. A direct implementation could visit a set with more than $2^{7858}$ vectors **per task** before it found one packet address. Here is a different assignment of addresses with the same certified capacity. The encoder and decoder both use polynomially many bit operations given the public bounds. The [Python implementation](codec.py) actually encodes and decodes the given size. Optimization over masks **after** decoding has its own cost.

Use the public cells, weights, products, units, signed gains $G_i$, baseline $E_7$, and the two enclosing intervals of the upper proof. Let $g$ count tiles, $n$ the private alphabet size, $C$ the last shift. Write $v_i=s+r_i$ for a normalized gain with first covering shift $s=\max(0,\max_i v_i-n+1)$. At $s=0$ use the full alphabet cube. For $s>0$ require at least one $r_i=n-1$. Public data determine the residue of $E_7$ modulo 256.

## Turn an average length into consecutive packet indices

In each of the 25 groups, freeze **one** upper affine expression and **one** lower affine expression chosen to be tightest at that group's mean. Write $U(v),L(v)$ for them, bounding $32^2 E_7$. Allocate rational mass
$$
 b(v)=1+\frac{U(v)-L(v)}{256\cdot32^2}
     = b_0+b_1s+b_2\sum r_i+b_3\min_i r_i .
$$
The coefficient $b_3$ is zero on the first cube. These lines hold on the entire group. Even formally enclosed vectors without BF16 preimages have nonnegative width by the continuous-cell argument in the [upper proof](../reviews/price/upper.md#bounds-on-one-public-rectangle). Their masses are at least one. Because of how the two lines were chosen, the sum of these masses is **exactly** the rational bound before rounding in that proof.

After ordering the vectors, start each block at $\lfloor\sum_{u<v} b(u)\rfloor$. Its length is at least $\lfloor b(v)\rfloor$ by superadditivity of floor. That covers the number of aligned baseline sites, since consecutive sites differ by $256\cdot32^2$ on this scale. Use the tightest bounds at the individual vector to find the first aligned site for its baseline ordinal. Unused addresses need no source and a decoder may reject them. This floor is taken on cumulative mass. Independently rounding each capacity upward needlessly spends bits.

The pair of single-task radices therefore has the same product as before. The byte string is the big-endian mixed-radix index of the two blocks plus their respective ordinals, padded to 1,991 bytes. A decoder receives that string and the fixed public data. It needs no trained dictionary of actual source vectors.

## Four prefix sums suffice

Order by $s$, then for positive $s$ by the minimum digit $a$, then lexicographically. Compute integer mass in units $1/(256\cdot32^2)$. In each bin only count, sum of shifts, sum of all digits, and sum of minima are needed.

1. Complete shifts in a bin sum by an arithmetic progression. The first cube uses $n^g$ words and their ordinary digit sums. Each positive shift has identical statistics.
2. At a fixed positive shift the tail $\min r_i\ge a$ has
   $$
     J=(n-a)^g-(n-a-1)^g,\qquad
     S=\tfrac g2[(a+n-1)(n-a)^g-(a+n-2)(n-a-1)^g]
   $$
   words and total digit sum for $0\le a<n$. This just removes words missing the top digit. The sum of minima is $aJ+(n-a-1)^g$ by summing the tail counts above $a$ and telescoping. A tail at $a=n$ is empty. Subtraction gives any initial interval in minimum order. No sums of high-degree polynomials are needed.
3. At fixed minimum, words must hit both $a$ and $n-1$. A prefix may already contain one or both. For a next digit below a trial bound, use inclusion-exclusion on the still missing endpoints. This takes at most four boxes. Equal endpoints are a single requirement. The count of each box is the product of its lengths. Its digit sum is the count times the sum of its coordinate midpoints, including the fixed prefix. At shift zero omit both requirements.
4. Ranking follows these sums. To unrank a zero-based address $j$ find the last prefix start whose unrounded cumulative mass is strictly less than $j+1$. Descend by binary search on bin, shift, minimum and each digit. At the leaf, recover the aligned baseline by the remaining ordinal. The actual measured baseline always has a site in the leaf.

For fixed public menus and bins, decoding takes $O(\log(1+C)+g\log(1+n))$ evaluations of prefix masses. Each requires a constant number of integer powers of degree at most $g$, multiplications and additions on numbers of bit length $O(\log(1+C)+g\log(1+n)+p)$ for $p$ bits of public bound data and a logarithmic term for counts. Ranking uses $O(g)$ such evaluations. Building the public bounds and computing the true and decoded products still precede these steps. The proof of the fixed-fiber bit count supplies no near-matching lower bound on the time for that preparation or for arbitrary-ceiling search.

## Checks

Run from the repository root on one CPU.

```sh
q=artifacts/tc-followup/codec
python3.11 -B "$q/check.py" | cmp - "$q/check.txt"
```

The [test](check.py) checks every enclosed word and consecutiveness of both ends for one through three tiles against direct enumeration, including 10,826 aligned sites. It checks first and last allocations at 18 full-size vectors and round-trips three actual pairs of 76-tile loss tables through a 1,991-byte packet. These include cell extrema, unequal private labels, and compensated common components. [Transcript](check.txt) · [Underlying price audit](../reviews/price/review.md)

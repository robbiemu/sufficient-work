# Minimum storage for a gradient depth chosen later

The [single-depth gate](../cutoff/README.md) and [direction pilot](../angle-bits/README.md) request the three-bit field at a depth chosen **after** data acquisition. For six or twelve possible depths, the exact minimum record sizes for returning the requested field are **10 and 14 bits per candidate** when the projection reveals its earlier blocks. The [progressive allocation](../progressive/README.md) needs every future field too. That takes **11 and 16 bits** with simple combinatorial coding. Charging each depth separately gives 18 and 36 bits.

[Plan](../plans/angle-menu.md) · [Exact capacity values](counts.txt) · [Round trips](replay.txt)

## Observation contract

Write $d_1,\ldots,d_L$ for the squared norms observed on nested orthogonal projections of one candidate, from the head to the last proper suffix. Assume $0<d_1\le\cdots\le d_L\le D$ with $D$ the full squared norm. Each increment, including the unseen tail, has at least one available real coordinate. The lower bound permits arbitrary such sequences. Fix a common menu
$$
 0=a_0<a_1<\cdots<a_{m-1}<a_m=\infty,\qquad
 j_i=j \quad\Longleftrightarrow\quad
       a_j\le\log D-\log d_i<a_{j+1}.
$$
For the three-bit equal-angle grid use $m=8$ and $a_j=-\log\cos^2(j\pi/16)$. Ties go to the larger angular index. The encoder sees the entire candidate before the query and may use all its directions. There is no query at encoding. All depths may be requested. In the prefix model the decoder gets the index, depth $i$ and the candidate's first $i$ blocks, hence $d_1,\ldots,d_i$. It must output $j_i$ with no further purchase. All depths can be selected by the 90% query-energy rule by concentrating the query in the desired block.

If the reader instead needs every field at the head, there are exactly
$$
                  W=\binom{L+m-1}{m-1}
$$
possible words. They are nonincreasing, and every such word is possible **with the same head**. Fix its length and direction, choose $D$ in the first cell and increase $d_i$ at each drop of index until that cell is reached. Keep it fixed at repetitions and complete the final hidden block. The full word therefore requires $W$ messages even given the head. Reverse the word and add consecutive offsets $0,\ldots,L-1$ to get a strictly increasing subset. For subset elements $h_1<\cdots<h_L$ the rank is $\sum_i\binom{h_i}{i}$, numbering from zero. This follows by first grouping subsets by largest element. [Encoder and inverse](replay.py) check every rank at both lengths. Giving the decoder only the selected block's total norm, without the earlier block boundaries, is a different contract from the prefix model below.

## Exact alphabet in the prefix model

Let $b_k=a_{k+1}-a_k$. Work in log coordinates for the proof. Given the earlier symbols and prefix norms, the remaining possible $x=\log D$ form a left-closed right-open interval $[A,A+w)$ in the last cell $k$ at current $\log d=s$. It has $0<w\le b_k$, allowing infinity. Let $F_r(k,w)$ be the required alphabet for the next $r$ depths. The exact answer for $L$ depths is
$$
                         N=\sum_{k=0}^{m-1}F_{L-1}(k,b_k).          \tag{1}
$$
The initial largest possible interval after the first symbol has width $b_k$. Use $F_0=1$. To obtain $F_r(k,w)$ take the largest of $F_{r-1}(k,w)$ and the following quantities. Choose $0\le i<j\le k$, positive $u\le b_i,v\le b_j$ satisfying
$$
               u+(a_j-a_{i+1})+v\le w ,
$$
and include
$$
           F_{r-1}(i,u)+\sum_{i<t<j}F_{r-1}(t,b_t)+F_{r-1}(j,v).
                                                                    \tag{2}
$$
This rule works for arbitrary cell widths. In particular it is not necessary for them to increase with $k$.

**Proof.** At a new observation $s'\ge s$, intersect the old interval with the translated cells $[s'+a_i,s'+a_{i+1})$. Empty intersections are impossible replies. Distinct cells at this same observation require disjoint sets of labels. Within a cell use its new interval and one fewer remaining step. Distinct observations may reuse labels since the decoder sees them. Thus a maximum over observations and a sum over the surviving cells suffice. Allocate child label ranges consecutively in order of index. Unused indices at this observation need no assignment.

The same recursion is necessary. Fix one next observation attaining the largest sum, use a fixed coordinate direction for its increment, and continue the construction separately in each surviving cell. At the leaves choose any compatible full length. Every two different leaves agree in all visible vectors through their first distinct symbol. A single label for these two candidates could not give the correct answer at that depth. This supplies a family requiring as many messages as the construction uses. The lower bound works even if other visible candidate information accompanies the norms. For $n$ candidates needing answers at one common requested depth, the exact **joint** alphabet is $N^n$. Use the Cartesian product of the families. At the earliest differing symbol across rows, all visible prefixes still agree across the two panels. The product code attains the bound. The same argument at the head gives $W^n$ for the entire word.

It remains to eliminate the continuum of observations. Once $s'$ is fixed, indices can only decrease. When at least two cells survive, all intervening cells are complete. This gives the upper bound (2). For the reverse, align the right edge of cell $i$ to $A+u$, using
$$
                        s'=A+u-a_{i+1}\ge s
$$
because $A\ge s+a_k$ and $i+1\le k$. This realizes the first width and gives the last at least $v$. A single surviving index cannot improve on $F_{r-1}(k,w)$, which is attainable by repeating $s$. Indeed the recursion is nondecreasing with width, and with $k$ at common legal widths by induction since all earlier splits are still available. For a singleton of width $w'\le w$ at a smaller $i$, compare first at $w'$ in cell $k$. These arguments prove that position within the current cell is immaterial. They also give attainment, since all possible sums are bounded integers.

**Finite computation.** Represent a function by pairs $(t,n)$ meaning at least $n$ labels when $w>t$. Initially store $(0,1)$. Combining end pairs $(t_i,n_i),(t_j,n_j)$ gives threshold $t_i+a_j-a_{i+1}+t_j$ with count (2). The inequality on $w$ is strict because both end cells need positive slack beyond their thresholds. Child thresholds have already been restricted to $t_i<b_i,t_j<b_j$. Drop any pair whose count is covered at a smaller or equal threshold, and discard thresholds at or above $b_k$ for the answer at $k$. The [recursion](menu.py) keeps uncropped options for subsequent $k$. For any current prefix, compute the counts on its actual surviving intervals by binary search and assign consecutive labels. At acquisition descend to the leaf containing the known $D$ and transmit its offset. Decoding can stop as soon as the requested prefix is reached. No lookahead is used.

For fixed $m$, the advantage over sending the whole word has a limit. In any positive width a split between cells $k-1,k$ can give both a positive width. Pascal's identity yields
$$
 \sum_{j=0}^{m-1}(m-j)\binom{L-1}{j}\le N\le W .
$$
Indeed $F_r(k,w)\ge\sum_{j=0}^k\binom rj$ for every positive legal $w$. The two bounds have equal leading term in $L$, so $N/W\to1$.

## Example and measured costs

Take four cells starting at $0,1,2,3$ in log coordinates and two depths. For initial cell 2, width one, the next field can never take all of $0,1,2$ at the same observed norm. It would need two nonempty end intervals and the entire middle width one. Any two adjacent bins can be attained. The four initial cells thus need $1+2+2+4=9$ messages. All ten nonincreasing words remain possible. Ignoring open edges would incorrectly credit a zero-width end interval. With two cells, all $L+1$ words require distinct labels already in the prefix model.

For the saved three-bit grid, exponentiate the log quantities. Every required comparison uses products of squared cosines or their reciprocals. The [scalar code](scale.py) works in the basis $1,\alpha,\alpha^2,\alpha^3$ where $\alpha=2\cos(\pi/8)=\sqrt{2+\sqrt2}$. Its polynomial $x^4-4x^2+2$ is irreducible by Eisenstein at two. Hence coefficients decide equality and refining rational intervals decides every strict comparison. The inner root in the enclosure is floored in units $1/d$, then the outer root with $d=2^b$. The outer root changes by less than $1/d$ from the first rounding and its own floor adds less than another $1/d$. No logarithms are evaluated. The Python entry points require the squared norms as **positive Python integers in a common scale**. Convert exact dyadics using a shared denominator before acquisition and replay. An [earlier revision](../angle-menu-first/menu.py) allowed floats. At `d=0.9619397662556435` and `D=1.0` it returned 1 instead of 0. For the exact dyadic ratio $x/y=2166095786430889/2251799813685248$, the positive number $(4x-2y)^2-2y^2$ has square greater than $2y^4$. This puts $d/D$ strictly above the first cosine-squared edge. The revised entry points reject the floating input and the integer call returns 0. Reciprocals use $1/\cos^2 z=4\sin^2 z/\sin^2(2z)$ away from zero.

| Depths | Symbols available | Labels per candidate | Fixed bits | Joint bits for 64 |
|---:|---|---:|---:|---:|
| 6 | Requested with prefix | 596 | 10 | 591 |
| 6 | All at the head | 1,716 | 11 | 688 |
| 12 | Requested with prefix | 12,297 | 14 | 870 |
| 12 | All at the head | 50,388 | 16 | 1,000 |

At 12 depths the shared lookup tables retain 2,275 threshold and count pairs with 975 distinct thresholds. Five signed 64-bit fields per threshold for four polynomial coefficients and denominator, plus two unsigned 16-bit fields per pair for index and count, would take 48,100 bytes before offsets and any derived acceleration tables. Numerators and denominators took at most 49 magnitude bits. Actual Python memory was not measured. The table can also be reconstructed. The prefix code needs up to $m$ intersections with a table search per cell per visited depth. The full-word rank uses a small binomial table and avoids this dependence on norm arithmetic. Joint packing also needs base conversion and may complicate individual access. Compared with reading just one three-bit field these are real costs.

The [replay](replay.txt) encoded and decoded all 47,616 suffix fields on 6,656 candidates in the [104 panels](../cutoff/README.md#fixed-depth-results), with no mismatches to the original encoder. The 99,840 requested three-bit fields for the 15 validation mixtures would require 393,984 prefix steps without caching. The compact messages give the identical requested symbols for every one. This check compares fields. The underlying decisions and cost of full acquisition remain those of the original policies when the decoder passes on only those symbols. The prefix code does **not** promise simultaneous access to future fields, even if its particular index reveals extra information. In particular use the full-word code for the 154-full-row allocation result. These lower bounds concern faithful symbol recovery, not the minimum space for cutoff predictions alone.

There are also 8,463 weakly increasing integer examples and a near-contact control at $D=2^{251}$. The older fixed-precision encoder stops at that control. The algebraic encoder resolves the three neighboring cases to $4,4,3$. The observed panels do not establish runtime or generalization. Under finite known data, a dictionary could do better than these worst-case counts, with its cost and identification requirements charged.

## Reproduce

Use the [Gram validation](../cutoff/README.md#reproduce), then Python 3.11 with assertions. One local run took 0.12 seconds for table construction and 6.34 seconds for the revised round-trip checks including reading the summaries.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/angle-menu
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/menu.py" | cmp - "$d/counts.txt"
python3.11 -B "$d/replay.py" | cmp - "$d/replay.txt"
~~~

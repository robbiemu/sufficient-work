# Independent review of joint allocation at width two

**Verdict.** I support the [budget table, alphabet costs and two-bit boundary](../../shared/theory/rectangular-rate.md) at the revision in [inputs.sha256](inputs.sha256). For each integer $b\ge3$ the stated finite law has first infimum zero for every nonnegative budget. At $b$ bits the infimum is achieved exactly for $B\ge 2\delta^2/p$. Approaching both errors zero costs at least $4p$ Cartesian triples and exact decoding costs at least $6p$, with both bounds sharp. The guarantees include stochastic joint encoding and the specified local classes. The opening phrase “full-rank second products” means rank two, the maximum possible at width two. Each second product is a singular $3\times3$ matrix.

This is an independent Codex proof audit and rational replay on project base `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The supplied replay also tests capped constructions. My primary verdict covers the uncapped assertions and their boundary.

## Why the budget threshold survives randomization

The weights of the $2p$ draws are all $1/(2p)$. If the first error is zero, every positive-probability message on each draw gets the first target exactly right. Select one such message minimizing the second loss on that draw. These choices can exploit joint information, so they also give a lower bound for local encoders. Their total second loss before averaging is below $4\delta^2$ if $B<B_*$. Thus each norm is less than $2\delta=1/50$, within the entrywise $1/40$ margin.

I checked the three rank obstructions using a separate argument. The determinant is affine in each entry separately, so the extreme values on a rectangular box occur at corners. Enlarging the $(3,1)$ interval of $M_3$ to cover every $u\in[2,3]$ still gives the following bounds for all perturbations through $1/40$.

| Minor | Minimum determinant | Maximum determinant | Forbidden sharing |
|---|---:|---:|---|
| $M_1$ | $9687/800$ | $254659/16000$ | low and high use one $W$ |
| $M_2$ | $2027/800$ | $55779/16000$ | both high types use one $(v,W)$ |
| $M_3$ | $-37719/16000$ | $-31/40$ | low and high use one $U$ |

The first two tests stack rows in a space of dimension at most two under the proposed sharing. The third stacks columns and dividing the low column by $a_j\ge1$ preserves the error margin. The nonzero determinants exclude all three possibilities.

Distinct first targets consume $2p$ cells $(U,v)$. The low and high second matrices require $q\ge2$, exhausting $rhq\le4p$ and filling every cell. The two high types then use different $v$ labels because they share the high $W$. Any row containing a low can contain only lows. There are just two such draws, forcing $h=2$ and $r=p$. The two nonparallel outputs of any high row certify that its two $v$ words form a basis. The low row maps that same basis to multiples of $g$. Projecting its second target onto the line of $g$ leaves squared loss $\delta^2\|c\|^2=2\delta^2$ per low. The average is at least $B_*$.

Both matching assignments are deterministic and local. The source change of basis preserves the products and puts all inputs in $[1/10,20]$ by direct substitution. On the approaching path the numerator columns of the transformed low word are $g-\epsilon^2 z/10$ and $\epsilon(z-g/10)$, both strictly positive through $\epsilon=1$. The path has exact second outputs and first loss $14(1+9)\epsilon^2/(2p)$. At budget $B_*$ use $U=[g,0]$ and $W$ with first row $t^\top$ and second row zero. These finite real words attain the projection bound.

## Why extra messages help

For convergence to simultaneous zero, one can select a message minimizing the sum of losses on each draw. Both errors then vanish draw by draw. For each fixed $p$ the minimum separation of the first targets is positive. Eventually $rh\ge2p$ and $q\ge2$ again, proving the approaching lower bound.

At exact zero, each used shared word has the same two-dimensional range as its second target. The high planes are distinct since no high plane contains the third coordinate axis, while $x_i-x_{i'}$ lies along that axis. No high plane contains $g$. This gives $r\ge p$. With $h=1$, distinct first outputs require $r\ge2p$ and the first two rank tests give $q\ge3$. With $h\ge3$, $r\ge p$ and $q\ge2$ suffice for the lower bound. With $h=q=2$, the unique low $W$ has a right inverse, forcing the same injective $U$ on both lows even if different indices are available. This makes the two first words dependent. The two high draws from one group force independence by the same argument. The remaining splits cost at least $6p$.

The upgraded $(p,3,2)$ construction uses $P^{-1}N$ with columns $(3,-1)^\top,(-2,1)^\top,(1,0)^\top$. It costs $b+1$ bits with either packing or integer field sizes. The charge for the full Cartesian alphabet is essential. A joint sender paying only for distinct selected triples with a free public lookup could index the $2p$ triples used by this exact construction in $b-1$ bits.

## Small case and boundary

For $b=3$, the low first pair is $g,2g$ and the high pair is $(2,3,7/2)^\top,(5,8,8)^\top$. The [independent check](check.py) enumerates all $15^3$ partitions of these four draws among the three books up to relabeling. It tests minors of the actual paired targets and consistency of the first vectors under forced common matrices. It imposes no candidate split in advance. At capacity eight, two near-target patterns survive, both $(2,2,2)$. Each incurs the projection bound $1/10000$ when the first predictions are exact. For exact targets four patterns survive through capacity twelve, all at twelve with $(2,3,2)$. These are necessary tests. The explicit constructions certify feasibility.

Through two bits some field is a singleton. For a finite law, freeze a split and an assignment along a subsequence. A local randomized encoder can be frozen by presampling all its choices and selecting a deterministic rule with combined loss at most its mean. In a connected graph of used $(U,W)$ pairs, a fixed nonzero limiting product minor allows normalization of two rows of one $U$. Its adjacent $W$ words converge by reading those rows. Each next factor converges by inversion on a nonsingular minor of a known neighbor. Rank two of the incident limiting product guarantees the recovered factor has rank two as well. Each incident first word converges by left inversion. This suffices whenever $r=1$ or $q=1$. If $h=1$ and the graph has several components, the single first vector in every component has a nonzero limit, so each component can send that vector to $e_1$ in its own basis. The frozen assignments now decode exactly.

The nonzero assumption matters. As a boundary test outside the positive family, take two equally likely pairs $(0,\operatorname{diag}(1,1,0))$ and $(e_2,\operatorname{diag}(0,1,1))$. Put $C=[e_1,e_2]$, $D=[e_2,e_3]$ in three dimensions. These are actual products with shared inputs $C,D$, first inputs $0,(1,0)^\top$ and second inputs $C^\top,D^\top$. Decode using $\epsilon C,D$, one first word $(1,0)^\top$, and $C^\top/\epsilon,D^\top$. The losses are $\epsilon^2/2$ and zero. Distinct row and column spaces force $r,q\ge2$ for exact decoding. Four triples then force $h=1$. Injectivity on the first draw requires that sole first word to vanish, contradicting the second draw.

## Scope and reproduction

This supports an impossibility of universal attainment for fixed, freely chosen real product books and one allocation with $rhq\le 2^b$. The law changes with $b$. At [width at least four](../../shared/theory/bit-allocation.md#joint-access) both outputs here fit side by side in one shared word, eliminating this obstruction for joint access. The [current project criterion for Open Problem 4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remains open. The argument leaves general positive distortion, other decoder contracts and finite representation costs unresolved.

I ran both scripts with Python 3.11.15 and compared stdout to the [supplied](../../shared/theory/check_rectangular_rate.txt) and [independent](check.txt) transcripts. Both comparisons passed. The independent check uses only the standard library and tests local consistency, positivity, target spaces and all three constructions at $p=2,4,8,32,128$ and $\epsilon=1,1/101$. The proofs supply the quantifiers over all rates and stochastic encoders. From the project root run

```sh
d=artifacts/tc-overnight/reviews/joint-rect
t=artifacts/tc-overnight/shared/theory
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/check_rectangular_rate.py" | diff -u "$t/check_rectangular_rate.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```

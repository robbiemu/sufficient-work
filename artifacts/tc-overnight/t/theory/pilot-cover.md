# The 57-inversion cutoff when nine rows account for the disagreements

Take the same [uniform 32 of 64 pre-ranking pilot](prehead.md#information-and-an-extension-principle).
Let $X$ count the discordant pairs among the 32 sampled IDs. Ties use the
same fixed priority as the final scoring. The population orders are fixed
before drawing the pilot. Bad orders have at least 505 inversions, or
equivalently Kendall $\tau<1/2$.

**Unconditional obstruction.** An explicit bad order has
$\Pr(X\le58)=21540077/408580074\approx0.05271935$. This puts the largest
valid unrestricted 5% count cutoff between the
[known sufficient 48](../../plans/selection-supplement.md#two-more-single-task-kendall-gates)
and 57 inclusive. It also rules out 5% risk for every adaptive 32-probe
pilot in the pre-ranking oracle that must approve with probability one
on all orders with at most 58 **population** inversions.

**Exact result with an additional hypothesis.** Suppose deleting at most
nine IDs from both population orders leaves identical orders. Equivalently
the inversion graph has a vertex cover of size at most nine. The identities
of such rows need not be known. Then

$$
 \max_{\text{bad orders under the hypothesis}}\Pr(X\le57)
 =\frac{3637169}{82346418}\approx0.04416912 .
$$

The obstruction at 58 satisfies this same hypothesis. The cutoff 57 also
works if at most two disagreements remain after those nine deletions, with
an upper risk of $28825194571/597752648262<0.04823$. Both guarantees are
per fixed bad order. They require a population hypothesis established
independently of the pilot. Finding nine suitable deletions in the sample
does not establish it.

The nine-row case is the first nontrivial one. Eight rows touch at most
$\binom{64}{2}-\binom{56}{2}=476$ pairs, fewer than 505. Thus a bad
order meeting the nine-row hypothesis must use almost all the available
pairs.

## Counting the missing comparisons

Mark nine special rows, including every row whose deletion was needed.
The other 55 rows are ordinary. Pairs touching at least one special row
number $531$. Among them at most 26 are concordant, or at most 28 with
the extra two residual disagreements allowed. Make a graph by dropping
all edges between ordinary rows and deleting further edges touching
special rows until the budget of 26 or 28 missing pairs is exhausted.
Dropping edges can only increase the pass count. For the exact nine-row
case this reduction allows all simple graphs with the specified cover.

Write $u$ for the number of missing special-special edges and $a_i$ for
the number of missing edges from special row $i$ to the ordinary rows.
Then $u+\sum_i a_i$ equals the chosen budget.

* Sampling zero or one special row gives a total contribution
  $B=\binom{55}{32}+9\binom{55}{31}$ passing samples.
* Sampling three or more gives at least $90-28=62$ inversions. Indeed
  with exactly three, the 32-set has $3\cdot29+3=90$ pairs touching
  them. This count only increases with more special rows.
* With exactly two special rows, there are 61 possible inversions. To
  pass at 57 we need at least four missing incidences from the two rows
  to the 30 sampled ordinary rows, or three if the special pair itself
  is missing.

For a particular pair write $a,b$ for their missing counts and $w$ for
the overlap between their two sets of missing ordinary neighbors.
There are $w$ ordinary rows worth two missing incidences each and
$c=a+b-2w$ worth one each. The count of selections yielding at least
$t$ missing incidences is

$$
 F_t(a,b,w)=\sum_{2x+y\ge t}
 \binom wx\binom cy\binom{55-w-c}{30-x-y}.
$$

To upper-bound the total, sort the nine $a_i$ and enumerate every
nonnegative choice with $u+\sum_i a_i$ equal to the budget. Write
$M_t(a,b)=\max_{0\le w\le\min(a,b)} F_t(a,b,w)$. Start with
$B+\sum_{i<j} M_4(a_i,a_j)$, then add the $u$ largest values of
$M_3(a_i,a_j)-M_4(a_i,a_j)$ over the 36 pairs. This allows a separate
overlap for each pair and assigns the missing special edges wherever
they help most. Compatibility across different overlaps is unnecessary
for an upper bound.

The [integer replay](pilot_cover.py) computes these maxima.

| Missing budget | Sorted profiles including $u$ | Maximizing $u$ | Ordinary missing counts at a maximum | Upper pass count |
| ---: | ---: | ---: | --- | ---: |
| 26 | 8,424 | 0 | one 2, eight 3s | 80,945,399,641,888,747 |
| 28 | 12,463 | 0 | eight 3s, one 4 | 88,373,924,551,862,347 |

The denominator is $\binom{64}{32}=1,832,624,140,942,590,534$.

## Two strict orders attaining the boundary

Use ordinary rows $O_1,\ldots,O_{55}$ always in increasing order. Write
$O_{i:j}$ for the inclusive run and $A^R$ for a block $A$ reversed.
Juxtaposition means concatenation.

**Attaining the upper bound at 57.** Take eight more rows in a block $A$
and one row $x$. Use

$$
 H=O_{1:3}\, A\, O_{4:54}\, x\, O_{55},
 \qquad
 F=O_1\, x\, O_{2:55}\, A^R .
$$

Every special pair is inverted. Each row of $A$ misses precisely the
first three ordinary rows, while $x$ misses only the first and last.
There are $531-26=505$ inversions. The pass count is exactly
$B+28F_4(3,3,3)+8F_4(2,3,1)$, matching the first upper bound.

**Exceeding 5% at 58.** Take blocks $A,C$ of four rows each and one
row $x$. Use

$$
 H=A\, O_{1:55}\, C\, x,
 \qquad
 F=O_{1:2}\, x\, O_3\, C^R\, O_{4:52}\, A^R\, O_{53:55}.
$$

Again all special pairs invert. Rows in $A$ miss the last three ordinary
rows, rows in $C$ the first three and $x$ the first two. The population
has 505 inversions. At 58, three missing incidences suffice. The passing
sample count is

$$
 B+12F_3(3,3,3)+16F_3(3,3,0)+4F_3(2,3,0)+4F_3(2,3,2)
 =96{,}614{,}758{,}329{,}996{,}907.
$$

The different overlaps matter. Sampling two rows whose missing sets are
disjoint gives six chances to miss one incidence each. When the sets
coincide, each of three rows removes two incidences at once.

## Adaptive scope and checks

The [extension principle](prehead.md#information-and-an-extension-principle)
applies if only existence of such deletions is known, with no side
information about unprobed IDs. Any observed restriction with $X\le g$
extends to population count at most $g$ by appending the unprobed IDs
in identical order. This preserves the deletion hypothesis whenever
the sample inherits it. Conversely every restriction of a population
with at most $g$ inversions has $X\le g$. Uniformly relabeling the
positions of a fixed bad pair makes even padded adaptive probes sample
uniform positions without replacement. On every extendible history,
probability-one coverage of the promise forces approval. For numerical
replies this uses the free score domains of the pre-ranking oracle.
Hence at $g=57$ the first maximum is also the exact minimax risk under
the nine-row hypothesis and that coverage promise. At $g=58$ the second
witness alone rules out 5% risk, even without any deletion hypothesis.

Run `python3.11 -B pilot_cover.py` here and compare with
[the transcript](pilot_cover.txt). It enumerates the integer profiles
and checks each witness a second way by grouping the 49 ordinary rows
with identical neighborhoods, then enumerating subsets of the other
15 rows. The tabulation is offline. The pilot still requires 32 probes
returning both scores and the validation query, with $O(b\log b)$
inversion counting for $b$ probes. As in the pre-ranking model, the keys
must be consistent across batches. On approval finish the other heads.
On abstention reuse the probes and finish the other full scores. No
model outcomes or registered decisions were used to choose the rule.

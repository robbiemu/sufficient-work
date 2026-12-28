# Minimum storage for a depth chosen after acquisition

**Supported for exact symbols.** I checked the [revised argument and implementation](../../angle-menu/README.md) against [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md). For six and twelve depths, the minimum worst-case fixed widths are **10 and 14 bits** for one requested field with visible prefix boundaries. Returning every field at the head takes **11 and 16 bits**. The [input hashes](inputs.sha256) cover both revisions and the saved evidence. The original implementation had a floating-point failure. The revised guard passes the regression.

The encoder sees the full candidate before any query. Use the eight angular cells with left endpoints $j\pi/16$. Let $N$ denote the required number of messages with the requested prefix available and $W$ the number of whole words.

## A separating family with one integer per block

[clique.py](clique.py) generates 596 candidates at six depths and 12,297 at twelve. Each has head $2^{24}$ and one nonnegative integer below $2^{52}$ in every block including the final tail. The search packs branching trees into intervals on an approximate geometric grid, then rounds each increment to a square. Only the resulting integers enter the verification. Each [digest](checks.txt) hashes the scalar coordinates in generation order, one space between decimal integers and a newline per candidate.

For prefix and total squared norms $d,D$, compare $(4d-2D)/D$ with
$\pm\sqrt{2+\sqrt2},\pm\sqrt2,\pm\sqrt{2-\sqrt2},0$ by squaring twice and keeping signs. Equality at zero goes to field 4. Every resulting word is distinct. For each proper symbol prefix, including the empty one, the next visible squared norm is constant across all descendants. Taking the nonnegative square roots of successive differences therefore fixes the entire visible vector through the first differing symbol. Any two candidates need different messages at that request. This certificate is independent of the encoder and of optimality of the search.

For $n$ arbitrary rows, take the Cartesian product. At the earliest differing symbol anywhere, the visible vectors of **all** rows agree, while at least one requested field differs. A query concentrated in that block selects the depth. This proves $N^n$ even with one common request. Separate row codes packed in base $N$ attain it. The argument requires independent choices of complete candidates and the ability to request every depth.

## Upper bound and arithmetic

At any fixed next norm the possible values of $\log D$ split into consecutive half-open cells. One child may keep its old width or shrink. With multiple children, only the two outer ones can be partial. Their required widths exceed their thresholds strictly. The total width must exceed the sum of those thresholds and all intervening cell widths. Conversely, put the first boundary just beyond the first threshold from the lower endpoint. This never decreases the visible norm since that endpoint was in cell $k$ and the first boundary has index at most $k$. The last child has enough width for its own threshold. Extra feasible children can be ignored for this lower bound. Repetitions handle the single-child witness. All smaller-index singletons are covered inductively since every earlier split remains available at a common legal width.

[check.py](check.py) treats the tables as proposed bounds. For every child combination, it finds a parent entry with at least the required count and no greater threshold, or checks that the threshold is outside the parent cell. Each retained entry also has a matching split or repetition. This checked **63,298 splits and 2,682 singleton transfers**, including 2,747 options outside the legal width. The base entries are all one. Equality at every stored threshold selected the preceding count. Consecutive label ranges suffice because observations are shared at decoding.

The comparisons use the basis $1,r,s,rs$ for $r=\sqrt2$, $s=\sqrt{2+r}$. When $A,B$ have opposite signs, the sign of $A+sB$ is the sign of $A$ times that of $A^2-(2+r)B^2$ in the quadratic field. This bypasses the code's root enclosures. I checked both sides of every internal angular edge at denominators $2^{64},2^{251},2^{601}$. Each separating family used every label once and decoded correctly with one norm supplied at a time.

For a whole word, assign percentages $100,90,80,60,40,25,10,2$ to fields 0 through 7. Scale all percentages together to give head squared norm 3,600. This realizes each nonincreasing word with that same head. Enumeration in descending lexicographic order verified all 1,716 and 50,388 ranks and their inverses. The same panel argument gives $W^n$.

**Boundary examples.** At $D=100$ the prefixes $(60,60)$ and $(60,100)$ share message 6 and head, with second fields 3 and 0. For $(d_1,d_2,D)=(1,2,2)$ and $(2,2,4)$, message 9 and current norm 2 agree, with second fields 0 and 4. This decoder needs the earlier boundaries. The all-field allocation needs the whole-word guarantee.

**Regression.** The [original encoder](../../angle-menu-first/menu.py) gave field 1 on a single visible squared norm 0.9619397662556435 and total 1.0. The exact ratio $2166095786430889/2251799813685248$ lies strictly above the first cosine-squared edge, giving 0. Five such errors replayed. The [revision](../../angle-menu/menu.py) rejects floating inputs and returns all five correct answers on common-scale integers. The abstract theorem allows real vectors. The implementation requires exact integer inputs.

## Replay and charges

[panels.py](panels.py) reads the triangular Grams directly. On 104 panels it recovered all 47,616 symbols and all 15 depth choices per panel. Serving the 99,840 fields separately costs 393,984 prefix steps without caching. The first-query strict quarter unresolved masks matched at every depth. The two saved path files are byte-identical.

For $m_j$ unresolved rows at depth $j$ the hindsight restart bill is $64j+Lm_j$, with direct cost $64L$. Ten panels tied only at head and direct, with all 64 rows unresolved at the head. The shallower tie-break therefore pays **6,656 partial comparisons**. The [old 6,016](../../progressive-first/README.md) would require preferring direct on those ties. The [correction](../../progressive/README.md) preserves 94 improving panels, 1,731 full rows, 30,409 resumed and 33,320 restarted block visits.

| Message | Bits per row at 6 / 12 | Bits per panel of 64 at 6 / 12 | Row codes across 104 panels | Joint codes across 104 panels |
|---|---:|---:|---:|---:|
| Requested field with prefix | 10 / 14 | 591 / 870 | 8,960 bytes | 8,396 bytes |
| Whole word | 11 / 16 | 688 / 1,000 | 9,952 bytes | 9,724 bytes |
| Separate fields | 18 / 36 | 1,152 / 2,304 | 17,856 bytes | 17,856 bytes |

These are packed payloads with byte alignment per panel, 84 short and 20 long. The proposed shared prefix table alone adds $975\cdot40+2275\cdot4=48{,}100$ bytes before offsets if stored. Rebuilding it costs work. Charge encoding on full acquisition, identifiers, exact arithmetic and searches, binomial tables where used, joint conversion and any repeated reads. No timing, memory measurement, network-gradient guarantee or generalization follows. This establishes storage for faithfully reusing T's fields. The minimum information needed for the cutoff decisions alone remains open.

## Reproduce

Run at the repository root with Python 3.11.15 and assertions enabled.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
p=$x/reviews/prefix-code
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
for d in angle-menu-first angle-menu progressive-first progressive
do
    (cd "$x/$d" && shasum -a 256 -c SHA256SUMS)
done
shasum -a 256 -c "$x/angle-menu/inputs.sha256"
python3.11 -B "$x/angle-menu/menu.py" | cmp - "$x/angle-menu/counts.txt"
python3.11 -B "$x/angle-menu/replay.py" | cmp - "$x/angle-menu/replay.txt"
(python3.11 -B "$p/check.py" && python3.11 -B "$p/panels.py") | cmp - "$p/checks.txt"
~~~

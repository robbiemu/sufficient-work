# Checking the corrected row reader

**Reproduced.** This internal Codex review supports the [correction](../../information/access.md) at the [pinned revisions](inputs.sha256) under the [fixed-mask contract](../../plans/common-probes.md). The original scale and visit objections both hold. The [corrected reader](../../information/observed.py) preserves the archived decisions and row costs.

## Two separate defects

In the [scale example](../common-replay/boundaries.py), the two hidden residuals have squared length 15. Their sum has squared length $H$ at most 60. The cosine $H/(16+H)$ reaches $4/5$ at 64. With four unit queries, table multiplier $s$ scales the determinant-cleared squares by $s^5$. The old outer bound is
$$
4\\lceil\\sqrt{15s^5}\\rceil^2/s^5.
$$
Changing only the unobserved mutual dot from zero to $1/4$ gives $s=1,4$ and bounds 64 and $961/16$. Only the first run buys row 20. The new reader uses $2^{64}$ unconditionally and stops after rows 0 and 1 both times.

The earlier tests can genuinely leave this example open. In the original boxes let both residuals equal $r$ and replace each common winner $e_4$ by $e_4-r/128$. The only paid changes are diagonal increments $15/16384<1/1024$. The switch norm squared stays 2 and the hidden square becomes $15(2+45/128)^2>64$. Thus the boxes permit either outcome. After the exact entries are supplied the original two tables force failure. The [check](check.py) also applies the actual switch cutoff formula to these boxes.

Separately, with orthogonal unit visible updates, zero hidden offsets and zero radius, the old search visits three cells at cap two. The new loop counts the initial cell and every pruned cell. It returns unresolved at two and closes at three. At squared radius 3 even the new scalar search alone reaches depth 48 without deciding. The direct comparison now gives failure at 3 and success at 4, including equality. The sign guard rejects a negative dot at squared equality. A switch cutoff equal to the measured squared norm still falls through.

## What the reader saw

[The replay](check.txt) recovered the distinct ordered pairs from the four rays and checked every verdict directly from the measured Gram after the decision. It used the [prior constant labels](../rank-menu/review.md) and [verified cutoffs](../single-switch/review.md). The policy receives those precomputations, masks and 330 exact readings per panel. Each new row supplies only dots with prior returns on that request. The comparator alone sees the reference verdict and saved chain. The initial entries required fewer denominator bits than the full table on 17 of 22 panels reaching common probes.

Queries 64 and 65 coincide on `moral_scenarios`. All 11 requests there are constant. A change in candidate 63's second query dot triggered rejection. Every reduced block has positive leading minors. The reader assumes compatible observations in advance. A positive determinant alone would be insufficient to validate arbitrary inputs. Both paid and acquired off-grid tests raised errors. The fixed grid governs exact replay inputs. The geometric proofs still allow arbitrary real completions.

| Stopping stage | Requests | Returns | Pairwise dots |
| --- | ---: | ---: | ---: |
| Constant | 798 | 0 | 0 |
| Switch | 594 | 4,070 | 13,215 |
| Common | 648 | 28,970 | 664,989 |
| Total | 2,040 | 33,040 | 678,204 |

There were 1,730 approvals. The 648 orders, stopping indices and 22,572 prefix results matched the [independent geometric audit](../common-replay/review.md). Two-sided length bounds agree with the [order audit](../order-law/review.md) on all 33,777 horizons, including 25,150 covered and 446 stops within coverage. The search used 406,234 visits in 88,638 calls, peaking at 31 per call and depth 10. Three direct comparisons replaced five calls and 65 visits in the earlier [fixed-scale replay](../common-replay/gated.txt).

Each request pays for its own returns and all pairs among them. The 8,580 initial readings, score acquisition, setup, proof verification and update execution are separate. This retrospective comparison addresses [centered alignment](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md) on supplied lists. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) still needs cutoff decisions and saved exact scoring work. LESSER membership, training effects and runtime savings remain open.

## Replay

Run from the repository root with Python 3.11.15 and its standard library. The following four transcripts matched byte for byte.

~~~sh
set -e -o pipefail
x=artifacts/tc-followup
r="$x/reviews/observed"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/information/observed.py" | cmp - "$x/information/observed.txt"
for t in boundaries gated
do
  python3.11 -B "$x/reviews/common-replay/$t.py" | cmp - "$x/reviews/common-replay/$t.txt"
done
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

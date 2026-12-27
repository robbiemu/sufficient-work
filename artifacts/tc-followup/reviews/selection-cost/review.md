# What the first-query prices establish

**Supported after clarification.** This internal Codex review covers the
[synthesis](../../reports/selection-cost.md) at SHA-256
`e3ab69fa165e3ac6c2fab1ee8546a3ade9273b243b591a1d267e4f306d7e138a`.
The [input list](inputs.sha256) pins the [first version](../../reports/selection-cost-first.md),
the revised report, local sources and earlier checks. I checked the scope of the
arguments, reconciled the receipts and reconstructed the two illustrated
decisions from the packed Gram components. All eight cost rows agree.

## Which guarantee applies

* The [62-probe cap](../selection-audit/review.md) gives certain approval on
  perfect panels with defined updates. All identical nonzero rows can make
  both centered sums zero even with identical selections. Requiring approval
  there while counting undefined as bad would violate the risk limit.
  With the full query, readouts and whole-row probes, substitution in the
  finite lower bound gives at least $5/96$ risk at 61. Reading all 16 insiders
  and 46 random outsiders gives at most $1/24$ at 62. These are per-panel
  risks for fixed inputs. The cap covers the decision before fallback.
* In the ordered model, at a proper prefix the upper score limit is open
  for $a\le0$ and $v>0$. At $a=v=0$ the score is identically zero.
  With positive tail energy, independently movable rows on opposite sides
  can switch signs. This forces one complete side for exact membership.
  The $4/3$ and $243/209$ factors range over panels and queries with
  continued charges. For the randomized bound fix the input before drawing.
* Joint prices require nonzero projected centered sums. The two possible
  verdicts use common and rescaled opposite displacements respectively.
  For approval alone, the [pair obstruction](../entry-price/review.md#an-instance-requiring-a-pair)
  gives squared lengths 80 and dot 48. A lone entrant changes the
  difference by less than $16/3$, the safe limit at visible sum 8.
  Two can change it by 8. The bank converse uses positive seventeenth
  scores, room for a perpendicular direction and full payment on refusals.

## Comparing the same requests

The [check](check.py) joins first queries by cohort and task. I counted
each row's unresolved quarter masks to obtain its stopping depth.
All 912 positives survive. The 5,576 saved full scores answer
[T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
conditionally on the ordered access and numerical contract. The single
eligible check with restart cost 82 more visits than direct on the extra cohort.
[Lean](../angle-lean/review.md) covers the positive-cutoff Gram guard and
scan under its input hypotheses.

For mandatory depth $b$ and final depth $h$, restarting at each extension
costs $\sum_{j=b}^h j$. Applying this to the membership and joint depths
gives 121,368 and 121,844. The one-sort serial policy repeats $b$
once per continuing lane, adding 19,552 visits across 5,168 lanes.
The three-bit comparison assumes prior acquisition. [Fixed widths](../prefix-code/review.md)
cover one field with prefix observations or all fields including the readout.

The refined readout saves one visit relative to its original rule. Deeper
priority and refinement agree at every final depth. Combining the two
lower bounds per request raises 36,247 to 36,351. The screen pays 326
more and saves 350 against the joint service. All 76 early approvals pass.
At `hellaswag4-text` I counted 77 possible sets including the incumbent.
At `70-math` I found 201 discordances and 14 hits. The centered cosine
rounds to .765907. The first case illustrates the direction guarantee
under ambiguous membership requested by
[T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md).
The second shows why overlap alone falls short.

I used the cited audits for general proof and full-bank replay evidence.
I did no new Lean build, model run, timing or external verification.
Each request pays independently. Memory, activation recovery, score
arithmetic and producing updates could change the practical comparison.

## Reproduce

Run from the repository root with Python 3.11 and assertions enabled.
The standard library suffices to reproduce the [output](check.txt).

~~~sh
set -eo pipefail
r=artifacts/tc-followup/reviews/selection-cost
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

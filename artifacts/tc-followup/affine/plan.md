# A strict zero test after acquisition

25 December 2026, before running this replay or timing the comparison. Base
`8e0069e1566e73d77940a5c363b619a09b0ceaa7`. Retrospective follow-up to the
[review posted by robbiemu and credited to ChatGPT 6.3 Pro](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428),
findings 1 and 2 and “A smaller strict-cutoff index”. The reviewer supplied the
two witnesses, the mismatch counts and the sparse index. Use only saved compact
receipts and study material from [the earlier sprint](../../tc-overnight/).
Preserve all capped and original outcomes. No new model or gradient work.

* Check all 26 final panels in original order, all four rays per panel, and
  strict positivity on the 64 full rows. Compare exact mixtures of the four
  stored dots with exact mixtures of the corresponding four binary64 quotients
  by the binary64 candidate length. Exclude the singleton control. Verify the
  division and square root against rational rounding cells. Check the positive
  query Gram condition on the rays. Check the supplied international_law
  witness on the original normalized ranking definition, draw, and limits for
  56, 60 and 64. Use direct sorts with ID priority and a pairwise cross-check.
* Rebuild the original request sets, including endpoints and midpoints. Also
  test every root and intervening cell midpoint of the common refinement.
  Separate the 257-point grid and the center and pure requests from root tests.
  For disagreement cells, account for exact representable binary64 parameters,
  the coarsest dyadic grid hitting any mismatch, and the length of the union
  with rational bounds. These stress cases and finite counts estimate no
  deployment frequency.
* Reuse the five [frozen builders](../../tc-overnight/t/cut_cached.py) and add
  sorted switch IDs with an initial mask. Check every mask against exact
  endpoint interpolation. Charge preparation, source probes, materialization,
  logical fields and numerical comparisons separately. Test shared crossings
  of both orientations, endpoint zeros, constants, omitted switches and the
  all-switch case. Check whether the two banks can share the switch order.
  Test an exact per-row division-error guard for transferring normalized
  answers to raw decisions with raw fallback. Count both sorts of probes.
* For each convention, time a **single** serial run of all six methods over
  the same resident integer rows and the original grid, three rounds, rotating
  the six methods by path index plus round. Alternate convention order by
  panel. Include the first round. For each path and round record nanoseconds
  on the monotonic performance clock for fresh preparation including method
  checks, one request at one half, then all 257 grid answers. Require actual
  64-bit answers. Exclude the half call from setup plus grid. Compare sums,
  paired median ratios and win counts against direct, plus a hypothetical
  strict break-even assuming pooled grid-average costs. Record common
  coefficient preparation per convention once, outside the method clocks,
  and elapsed and process CPU for the whole run. Exclude file reads and
  digest checks from method clocks. Preserve each grid digest and half mask,
  verify them in a separate replay and report failures. If a run fails, record
  why before correcting and retrying. No host isolation, prospective sample,
  or end-to-end speed claim. The margin guard is a separate untimed control.

# PR 22 reading copy

Start with the [research summary](../README.md), [proposed opening](../reports/pr-text.md), [corrections](../reports/review-response.md) and [resolution criteria](../reports/closure.md). This local review copy includes proofs, internal audits and a selection of exact replays. It is independent of a checkout for the commands below. Unpack it in a new directory. Run from the unpacked root with Python 3.11, assertions enabled. No network or model is needed.

~~~sh
python3.11 -B artifacts/tc-followup/checks/portable.py
python3.11 -B artifacts/tc-followup/fixed-menu/query.py separate 1 mean 102700
~~~

The first command checks the files against `REVIEW.sha256` and runs the selected mathematical controls, including both sides of the 14-probe bound, the audit of the pilot decisions and resident timing totals, the four-letter cancellation, the choice-only calibration count, the scalar codebook checks, both saved configuration curves and the cost of one address bit. The second returns a distribution on two whole W4A8 configurations. See the [query contract](../fixed-menu/README.md).

The [opening audit](../reviews/pr-opening/review.md) includes a short replay for both strict-sign witnesses and the four weighted-sum exclusions. All its inputs are included. The reading copy omits larger numerical inputs and supporting files outside these checks. Links and input digests in individual studies can refer to that larger archive. Use the [complete overlay instructions](../checks/README.md) for the empirical and Lean replays. The local reading copy makes no change to PR 22 or the research map.

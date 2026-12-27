# Completing a ranking after a zero proxy norm

The [second review of PR 22](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490) found a gap between the [query policy](../../tc-followup/plans/query-policy.md) and the [timed driver at 3b75e7ed](../../tc-followup/selection/fresh.py#L69-L117). A candidate may be entirely outside the chosen readout or suffix. Its full cosine can exist even when the proxy has zero norm. The archived driver asserted positivity in both cases.

## Corrected driver

[The patch](fresh.patch) implements the policy while preserving the exact source of the earlier timings. It applies to the single archived file with SHA-256 `8b79455ec95d9db909e7313797463109670dba2b10f54faa0385b7372771d03c`. Generate a corrected copy from the repository root before any reuse.

```sh
out=$(mktemp -d)
patch -s -o "$out/fresh.py" artifacts/tc-followup/selection/fresh.py < artifacts/pr22-review/selection/fresh.patch
shasum -a 256 "$out/fresh.py"
```

The corrected `fresh.py` has SHA-256 `e6decc00f5d94b03a12951329a41812bd3d3c09e9e97ff851de0eeeecb2ec7ec`. For use in a copy of the original acquisition environment, place this file beside the original helper modules and draws. Before loading a model the runner compares the executing source and the exact draw bytes it parses with the recorded fingerprints. It writes to `receipts/fresh-checked`. The archive includes the [input-preparation code](../../tc-followup/worker/fresh_prepare.py) and [machine guard](../../tc-overnight/checks/night_guard.py) in separate directories. It provides offline receipts, without the original model installation or raw prompts.

- In the pilot, a full score is stored **before** the proxy is checked. An invalid proxy ends the pilot immediately. The recorded sample is the visited prefix.
- After a provisional pass, an invalid proxy revokes the release. The completion loop scans all 64 IDs and reads exactly those missing from the full-score dictionary. This includes every earlier partial-only row and the failed row. The receipt retains the failed ID and the ordered list of partial attempts. They all cost work. There is no second draw.
- An undefined full query or an undefined full candidate cosine encountered during scoring raises `UndefinedFullCosine`. A released proxy cannot detect nonfinite components confined to unobserved coordinates. The reference ranking must be defined. A defined zero cosine is a valid score. A nonfinite proxy also triggers completion.

## Regression

```sh
python3.11 -B artifacts/pr22-review/selection/check.py
```

The [seven tests](check.py) apply the patch in a temporary directory and execute the original and corrected request functions with synthetic vector blocks. The test double supplies gradient extraction, scalar products and a direct inversion counter. It never loads a checkpoint. For a pilot in odd-ID order, the last even row tests failure after 31 earlier partial-only rows. Every invalid-proxy position must return exactly the direct scores and ranking, with one full evaluation per candidate and one query. The tests also cover a deeper suffix, an ordinary refusal, full-depth selection, nonfinite partial output and a truly undefined full cosine. The provenance test changes the driver and the draw separately while holding the recorded fingerprints fixed.

This is a control-flow regression. The [positive-norm timings](../../tc-followup/reviews/fresh/review.md) belong to the archived driver. No latency measurement for the corrected path is claimed. The [old receipt verifier](../../tc-followup/selection/verify_fresh.py) still checks those frozen runs. A new timing study would need its own verifier covering truncated pilots and the partial attempts on revoked releases.

# Directional mixed-state re-scoring

The reader keeps per-page bounds on the change in mass and on the numerator residual about a shared value anchor. Opening a page gives the actual mixed numerator and denominator. For each head, the distance from the represented output to the anchor then changes the score of every remaining page. The bounded updater can choose a different set of pages from its initial-only forecast. The [directed guard](certificate.md) certifies the emitted BF16 output separately for all six heads at 5% of the largest true value-row norm.

## Held-out results

The policy was frozen on the earlier expanded panel. The two held-out panels each contain 128 groups at layers 0 and 27 of a pinned Qwen2.5-1.5B checkpoint. The newer panel contains eight further PG-19 and RULER prompts, with four predetermined positions sampled from each captured 64-token window and both KV groups. The guard passed all groups. Sixteen separately directed references checked three outputs each. [Policy freeze](holdout-freeze.json) · [Earlier holdout](../validation/holdout-compact-final.json) · [Additional holdout](../validation/terminal-holdout-captures.json)

| Comparison | Earlier holdout | Additional holdout |
| --- | ---: | ---: |
| Adaptive saving vs best single fixed order, staged waves | 291,776 B | 529,664 B |
| Adaptive saving when fixed plan staging is waived | 176,064 B | 408,320 B |
| Adaptive saving with free prefix checks available to both arms | −258,112 B | 198,144 B |
| Adaptive p95 of packed dense with staged waves, prefill, and new seals per 64 queries | 94.32% | 90.25% |

The same-layout fixed portfolio includes mass and output-norm forecasts, snapped proxy keys, alternative reserves, and one-shot orders. All fixed arms can finish early when the true certificate passes. The free-prefix comparison additionally permits a check after any page within an issued wave at no transfer cost. It uses the same possible checkpoints in every tested adaptive and fixed wave. With that access and fixed staging waived, the best fixed policy chosen separately by workload, layer, and KV group spends fewer bytes on both panels. The adaptive reader changes 36 and 41 final page sets relative to its same-prefix virtual forecast. [Earlier charged waves](compact-wave-summary.json) · [Additional charged waves](fresh-wave-summary.json) · [Earlier resident comparison](compact-resident-summary.json) · [Additional resident comparison](fresh-resident-summary.json)

The ledger includes line-aligned sidecars, coefficient and candidate tapes, 4 KiB or 8 KiB checkpoints in both directions, exact suffix and expansions, plan staging, query input, append, outputs, and charged dense completion. A separate prefill price reads all raw pages and writes the sidecars. The page-seal allowance prices raw reads and both precisions where the recent tier promotes a page. Exact suffixes are retained during each measured window. Static forecast arithmetic and any extra forecasting data are granted free in the byte matrix. [Accounting and input scope](scope.md)

On a reused PG-19 group, the observed direction moved the sixth head's projected pressure from 0.050205 to 0.057157 after 150 shared openings. The updater finished in 157 reads, the direct forecast in 170, and the strongest pooled fixed order in 166. The independently enclosed relative error was at most 0.001033. [Causal example](diagnostic.json)

## Direct exact suffixes

A configuration chosen on development opens the last 32 or four layer-0 pages and the last four or one layer-27 pages directly, depending on the KV group. At equal within-wave prefix checks it reduces the overall adaptive bill on both held-out panels. It also preserves the fixed policies' lower bill in the tougher comparison. With fixed staging waived, the best fixed order saves 141,248 bytes on the earlier panel and 195,376 on the additional panel. The layer-only eight/two-page setting gives the adaptive policy a 19,072-byte saving on the additional panel. [Group profiles](aperture/compact-direct-by-group-summary.json) · [Additional-panel profiles](aperture/fresh-direct-by-group-summary.json) · [Layer-only profile](aperture/fresh-direct8-summary.json)

## Extensions tested on development traces

An earlier probe opens four to 32 pages with high initial uncertainty before selecting the main wave. The cheapest tested probe policy used 71,680 more bytes than the best fixed order with free prefix checks across the 128 development groups. The directional terminal policy used 668,608 fewer bytes against the same control there. [Probe screen](earlier-checkpoint-screen.json)

The [split reader's rounding-feedback variant](terminal/README.md) isolates a different signal. Its strongest fixed controls kept the lower bill on the two held-out panels.

## Reproduction

From the repository root, rebuild the [first panel](../README.md) and [additional panel](../validation/reproduce_terminal.py) from the pinned checkpoint and token sources. The additional panel uses PG-19 books 3608, 5734, 7987 and 8197 and RULER multikey seeds 10, 11, 18 and 19. The public source URLs and digests are in the underlying 16K manifests. The compatible NumPy, MLX, tokenizers, NLTK and Wonderwords versions are pinned in the preparation guide and manifests.

```sh
src=artifacts/rekv-solve
validation="$src/validation"
python3 -B "$validation/reproduce_terminal.py" prepare --checkpoint "$checkpoint" \
  --sources "$sources" --output "$out/terminal-tokens"
python3 -B "$validation/reproduce_terminal.py" capture --checkpoint "$checkpoint" \
  --tokens "$out/terminal-tokens" --output "$out/terminal"
python3 -B "$validation/reproduce_terminal.py" verify --output "$out/terminal"

matrix="$src/directional"
sha=2073b7f3afa34621178a065bf6ea8a631109ddad520715f84b82e3bfa71d4824
python3 -B "$matrix/reader.py" "$out/terminal" --manifest-sha256 "$sha" --direct 0/2 --trace
python3 -B "$matrix/reader.py" "$out/terminal" --manifest-sha256 "$sha" --direct 0/2 \
  --trace --prefix-check fixed --modes "$(cat "$matrix/free-controls.txt")"
python3 -B "$matrix/report.py" "$matrix/fresh.jsonl.gz" --prices "$matrix/fresh-dense.jsonl.gz" \
  --free "$matrix/fresh-free.jsonl.gz" --resident "$matrix/fresh-resident.jsonl.gz"
```

For the direct-suffix sensitivity, use `--direct 8/2` or `--direct '32/4;4/1'` with `--prefix-check all` and the fixed controls plus `QU_50_0_2`. Use `--prefix-check all --modes QU_50_0_2,VU_50_0_2` to reproduce the adaptive resident sensitivity. Use `--audit` with the desired indices and policies to compare issued output directly against the integer-dot and Decimal dense reference. The standalone reader caps a passing rounded pressure report at the tighter proven tolerance endpoint. The arithmetic and the frozen choices on the recorded panels agree with the original run. [Numeric edge receipt](numerics.json)

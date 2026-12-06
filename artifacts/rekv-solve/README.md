# ReKV follow-up

The [ReKV question](../../investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md) asks whether mixed-state re-scoring repays its cost. Comparisons use a common page format and stopping rule for the adaptive reader and its fixed controls. A fixed plan may simulate future expansions from initially available coefficients. That control matters when a new score can be predicted from the initial summaries. Compare against dense BF16 and a losslessly packed exact scan as well.

## Independent decoder panel

The [held-out receipt](holdout-layer0.json) pins PG-19 book 3340 and RULER multikey seed 04 at the original 8K and near-32K contexts. The panel has four teacher-forced positions for each of two six-head KV groups in each cell. It uses layer 0 and differs in prompts and capture schedule from the earlier 96-group continuation panel. At two 64-token prefixes, the capture functions reproduced the Transformers attention hook's Q, K, and V words bit for bit.

Run from the checkout root with the small pinned model configuration, the original BF16 checkpoint, and the public token arrays reconstructed under the [context ladder manifest](../kv_decoder_context_ladder_manifest.json). The saved capture used Torch 2.8.0, Transformers 4.56.2, and NumPy 2.0.2 on CPU. The script checks the checkpoint, token digests, and query tokens before saving raw operands in the requested scratch directory. Only the digests and recipe are stored here.

```sh
python3 -B scripts/capture_kv_rekv_holdout_layer0.py \
  --config "$checkpoint/config.json" --weights "$checkpoint/model.safetensors" \
  --tokens "$tokens" --output "$out/rekv-holdout" --threads 4
```


## Comparison panels

The generated-token development panel has 96 six-head groups. The capture sources and replay procedure are documented with the [earlier summary sprint](../kv-summary-sprint/README.md). The first teacher-forced panel above was available when several later controls were designed.

The [second layer-0 panel](validation/holdout-layer0-second.json) contains 32 groups from PG-19 book 5770 and RULER multikey seed 12 at 8K and near 32K. The [deeper panel](validation/holdout-deeper.json) uses layers 4, 13 and 27 of those four prompts and contains 96 groups. The [expanded panel](validation/holdout-expanded.json) uses eight other near-32K prompts and contains 128 groups at layers 0 and 27. All comparisons within a group use the same BF16 operands. The first two layer-0 panels use Torch. The deeper and expanded captures use MLX 0.32.5 and NumPy 2.5.5 on Metal. Two separately run deeper captures produced identical layer-archive and operand digests.

Use the source setup described for the [context ladder](../kv_decoder_context_ladder_manifest.json) and its [capture script](../../scripts/capture_kv_context_ladder.py). The tokenizer and model files are verified by digest. For the second layer-0 panel and its deeper counterparts, rebuild the ladder token arrays and pass their directory to the two capture commands.

```sh
validation=artifacts/rekv-solve/validation
python3 -B "$validation/capture_second.py" --checkpoint "$checkpoint" --tokens "$tokens" --output "$out/second"
python3 -B "$validation/capture_deeper.py" --checkpoint "$checkpoint" --tokens "$tokens" --output "$out/deep"
```

For the expanded panel use the pinned public source directories and NLTK 3.9.1 and Wonderwords 2.2.0. The generator also reproduces the existing 16K RULER source pins before accepting the near-32K inputs.

```sh
python3 -B "$validation/prepare_expanded.py" --checkpoint "$checkpoint" --sources "$sources" --output "$out/expanded-tokens"
python3 -B "$validation/capture_expanded.py" --checkpoint "$checkpoint" --tokens "$out/expanded-tokens" --output "$out/expanded"
```

## Reproduction packages

- [Signed K/V and head-mask refresh](joint/README.md)
- [Absolute-bit split keys, centered and midpoint guards](absolute/README.md)
- [Independent exact K and V actions](split/README.md)
- [Directional mixed-state guard and matched fixed-prefix replay](directional/README.md)
- [File-backed covariance guard and resident re-scoring](directional/resident/README.md)
- [Full remaining-page RefineKV re-scoring and threshold floor](mixed-selection/README.md)
- [Grouped fixed controls and local search headroom](directional/terminal-headroom/README.md)
- [Smaller exact reads and sibling-conditioned residuals](directional/subpages/README.md)
- [Live short-list selection on Spark](spark/live-selection/README.md)
- [Progressive joint bit planes](progressive/README.md)
- [Packed proxy and repair on Spark](spark/README.md)

[Published mixed-state re-scoring question](https://arxiv.org/html/2611.28171v1#S7)


The [final compact-reader panel](validation/holdout-compact-final.json) has another eight near-32K prompts and 128 groups at layers 0 and 27. It uses PG-19 books 4047, 5396, 6941 and 7412 and RULER multikey seeds 08, 09, 16 and 17. Independent captures and a full run of the public reproduction recipe produced matching token and represented BF16 archive digests. Use [the final panel recipe](validation/reproduce_compact_final.py) with the same public sources and package versions as the expanded panel.

```sh
validation=artifacts/rekv-solve/validation
python3 -B "$validation/reproduce_compact_final.py" prepare --checkpoint "$checkpoint" --sources "$sources" --output "$out/final-tokens"
python3 -B "$validation/reproduce_compact_final.py" capture --checkpoint "$checkpoint" --tokens "$out/final-tokens" --output "$out/final"
python3 -B "$validation/reproduce_compact_final.py" verify --output "$out/final"
```

# Terminal selection from observed rounding

The split K8/V4 reader commits its main order, opens the early pages and uses the mixed BF16 rounding residual to choose from a small set of remaining key and joint actions. The forecast selects actions. The signed split guard independently certifies the actual BF16 output. The [directed development witness](directed-witness.jsonl) saves three 10,880-byte key reads when changing only the observed rounding residual. Nearby opened pages and cross-head regressors added no predictive power for individual signed corrections on the reserved development prompts. [Correction tests](cross-page-regression.jsonl)

On the earlier holdout, the best wider fixed order used 252,864 fewer modeled bytes after waiving fixed selection transfers. On the additional holdout, the best fixed control was an initial-only value retriever with free prefix checks. It used 85,312 fewer bytes with its dictionary and decision traffic waived. This retriever is a stress comparison using values from four development prompts and visible proxy codes at inference. [Held-out ledger](holdout-summary.json)

Run the standalone evaluator using the two pinned assessment panels and the existing expanded training panel.

```sh
matrix=artifacts/rekv-solve/directional/terminal
python3 -B "$matrix/evaluate.py" "$holdout" --manifest "$sha" --dictionary-training "$expanded"
```

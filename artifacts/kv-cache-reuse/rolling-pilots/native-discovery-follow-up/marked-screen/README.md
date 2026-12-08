# Keeping the score and mark together inside a region

This retrospective screen grants the paid reader's final thresholds, true pivots and the fixed original marks. At each row use the same trained projected upper score, then add `−log(mark)` before or after taking the respective block maxima. The joint bound preserves same-row dependence. An oracle grants true live marked scores at the same width. The comparison measures the number of blocks that remain eligible and uses nominal binary64 arithmetic and dense input. [Screen](screen.py)

| Capture, offset | 16-row blocks | Separate caps | Joint trained cap | Exact marked oracle |
| --- | ---: | ---: | ---: | ---: |
| 64K mixed, 0 | 4,064 | 3,037 | 2,672 | 277 |
| 64K mixed, 383 | 4,088 | 2,588 | 2,006 | 116 |
| 16K RULER-only calibration, 0 | 992 | 992 | 989 | 302 |
| 16K RULER-only calibration, 383 | 1,016 | 1,006 | 977 | 137 |

A persistent envelope over frozen score and mark pairs would have to price its sketch and account for mark independence on each input. Li's autoregressive discussion makes reuse across feedback-dependent queries a separate problem. [The fixed-mark caveat in Li §F.4](https://arxiv.org/html/2610.24991v1#A6.SS4) · [Mixed 64K receipt](64k-mixed.json) · [RULER-only calibration ladder](ruler.json)

Use the verified native captures and interpreter as in the [cohort recipe](../cohort/REPRODUCE.md). From the research checkout set CONTROL to this directory.

~~~sh
rtk proxy "$PY" -B "$CONTROL/screen.py" "$REPO" "$RULER" "$CFG" \
    "$OUT/64k-mixed.json" --lengths 65536 --external all
rtk proxy "$PY" -B "$CONTROL/screen.py" "$REPO" "$RULER" "$CFG" \
    "$OUT/ruler.json" --external ruler
~~~

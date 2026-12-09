# Reproduce the archived reference gate

The fixture and receipt are frozen with the original [Bernstein proof](proof.md).
The [revised manuscript](../../../../../drafts/shared-mark-retrieval-fixed-bf16-v2.tex)
uses a second-moment gate on the same shared-mark sampling model.

## Clarifications to the archived proof

A dyadic exposure cutoff can give a rational threshold. With $B=1$ and
$t=3/4$, the threshold $B/t$ is $4/3$. The sampled ratio uses exact
rational coefficients.

Clip a directed dense proposal or approximate exact-window proposal
coordinatewise to the interval between the negative and positive largest
finite BF16 values before rounding to FP32. The original mean lies in this
interval, so clipping preserves the error bound and keeps rounding finite.

## Replay the receipt

From the parent directory, validate the pinned source and inputs with
`rtk proxy shasum -a 256 -c SHA256SUMS`. From this directory, use Python
3.9 or later.

```sh
rtk proxy python3 -B fixture.py output.json
rtk proxy python3 -B check_replay.py output.json
```

The checker allows one adjacent binary64 step per
`queries[*].dense_observer_RMS` entry. These diagnostics are computed after
the certificate decides. Mask digests, decisions, FP32 words, guard bounds,
traffic, forced fallback, and all other fields must match exactly. On macOS,
CPython 3.9.6 matched the archived JSON byte for byte. CPython 3.15.2
produced six one-step observer differences.

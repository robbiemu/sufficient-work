# Review-response verification

This revision answers [the critical PR review](https://github.com/robbiemu/sufficient-work/pull/18#issuecomment-7643883940) on base `270138c483359d419b4f6c293ce26c0d62b91a5b`. It preserves the old proof and historical review notes, adds the complete growing-precision argument, prices exact-key dictionaries, corrects measured fixture metadata, and implements the equally packed split control.

Three GPT-6.2 Astra author contexts and three different fresh GPT-6.2 Astra review contexts handled the three repairs. The review notes pin the exact artifacts:

- [Precision](precision.md): supports the corollary under a correctly published matching prefix.
- [Dictionary](dictionary.md): reproduces both exact encodings, the corrected historical fixture and the one-axis duplicate-free comparison, including writer costs.
- [Split packing](split.md): reproduces the generated four-arm comparisons and independent packet, fallback, transition and authentication checks. [Independent executable](split_check.py)

## Integrated gate

From the repository root, the full available fixture suite passed with assertions enabled on CPython 3.12.16, NumPy 2.3.5, and zlib 1.3.2:

```sh
python3 -B artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/verify.py
```

This includes the three new author checks, the original geometry and numerical checks, the short-path boundary and codec checks, and reconstruction of the deposited original-layout reports. Native model operands were absent; the gate did not regenerate those captures or the new native packed-versus-packed comparison. The [native replay instructions](../../split-packing.md) give the required authenticated archives and command.

The manuscript was rebuilt locally with ReportLab 4.4.9 and pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), shell escape disabled. The revised sections, comparison tables and final page were visually inspected; the eight-page build reported no overfull boxes. [Current manuscript digests](../../paper-note.md)

The new result and review records add evidence to K. They do not adopt an editorial resolution or change K3 or Li's missed-sample question.

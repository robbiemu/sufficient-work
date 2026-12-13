# Independent review of the prior-work correction

**Verdict: supports the corrected contribution claim and additive-to-RMS transfer.**
An Astra reviewer in a fresh context checked the primary theorem statements and
the complete transfer, then checked the exact revised companion and manuscript.
The reviewer did not edit either author file. The integration thread prepared
this extract from the frozen broader scope review, whose SHA-256 is
`1d5f2b78fccb3ae250ad2ebac5156c3338d68ea782486ed8fa806f2096586129`.

The checked files are:

| File | SHA-256 |
| --- | --- |
| `related-work.md` | `882c86eb8534f50afff3194de538577a4197623ef4a9f3229223e45f42c76a71` |
| `drafts/certified-attention-from-integer-halfspace-sums.tex` | `72b6b426aef9195c6fc57bbcc066c52328c963a9cff6d3a34694d3ff4bea1eb6` |

## What the review established

Gupta and colleagues' ICLR proceedings Theorem 3.1 and Lemmas 3.5 and A.4 give
the direct fixed-dimensional predecessor: preprocess keys and value-weighted
moments, find a maximum-score window, and query weighted halfspaces. The weights
in the published structures depend on keys and values. They can therefore be
reused for later supplied queries within the algorithm's numerical bounds.
[Proceedings](https://proceedings.iclr.cc/paper_files/paper/2026/hash/8a01099096c85890b1d1aff3c6b4ea56-Abstract-Conference.html)

Huang and Chen's Theorem 1.1 charges bit complexity and has stronger batch bounds,
with factors polynomial in encoding length and polylogarithmic in magnitudes and
inverse error. Its additive input-size term remains when the number of queries
is one. It is a relevant predecessor without becoming a sublinear preprocessed
single-query theorem by that substitution alone.
[Theorem 1.1](https://arxiv.org/abs/2611.06055)

For finite BF16 values, the reviewer independently derived
\(\|o\|\le M^2/2^{-133}\) and the nearest-FP32 error bound
\(2^{-17/2}M\). With absolute Euclidean error \(\delta=2^{-145}\),
clipping to the BF16 coordinate box and returning zero when
\(\|y\|\le2\delta\) gives error at most \((\sqrt3/64)M\) in
that branch. Otherwise rounding the approximation gives error less than
\((1/32+2^{-17/2})M\). Both constants are below 0.036. The proof covers
arbitrarily small positive RMS, cancellation, ties, subnormal outputs and
\(M=0\). Coordinatewise error \(\delta/16\) suffices at dimension 128.
[Complete transfer](../../related-work.md)

The full manuscript check concluded:

> I independently checked the corrected deterministic manuscript's abstract,
> statement scope, related work and two new citations, and the companion's full
> transfer proof. The ICLR proceedings theorem and lemma numbers match the source.
> The Huang–Chen comparison separates its batch bound from a preprocessed single
> query and preserves its polylogarithmic dependence on magnitude and inverse
> error. The zero guard, componentwise clipping, nearest-word comparison and both
> strict \(0.036\) numerical bounds check.

## Scope

This review corrects the novelty assessment. It does not invalidate the existing
explicit index, extend the current measurements to unavailable native inputs,
or provide Li's sampled row identities. The earlier numerical, geometric,
dictionary and layout reviews remain the evidence for those unchanged parts.
The K research-map status is unchanged.

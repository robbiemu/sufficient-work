# Sharpening the compact reader's key certificate

The integer reader already fetches the per-channel BF16 key slopes \(\sigma\). For a sealed tile, write \(E=K-K'\) for its key reconstruction residual and \(w_c=\max(\sigma_c,2^{-34})\). Each page stores two further upper bounds for \(E\operatorname{diag}(w)^{-1}\). One bounds the largest row norm and the other bounds the spectral norm. Four pages add 32 bytes per sealed 128-row tile.

The identity \(Eq=(E\operatorname{diag}(w)^{-1})(q\mathbin{\odot}w)\) gives a second valid product for each key reconstruction term. The guard takes the smaller product separately for the infinity and Euclidean bounds. A tile's query–slope products are already available during integer query encoding. The extra geometry is query independent. [Arithmetic proof and seal margins](../device/packed-guard-proof.md) · [Scaled geometry construction](slope_scaled.py)

## Larger admitted logit differences

The former guard rejected a head with any packed-page logit error bound above one. The new envelope uses \(1+d/2+d^2/3\) for logit error bounds \(1<d\le2\). The affected pages now contribute a finite term priced by their shifted weights. The original range keeps its tighter polynomial. The producer uses one rounded reciprocal per tile and head to form integer query codes and checks the actual residual of those codes. [Arithmetic proof](../device/packed-guard-proof.md) · [Device producer and guard](../device/packed_variants.py)

## Development comparison

The two changes helped on the 16 sixth-panel early-layer, group-zero poses that included the largest original pressures. At a cap of four sequential restores, the old reader certified 9 groups and the combined reader certified 14. At a cap of eight, the counts were 13 and 16. The combined cap-eight replay used 33 restores across the 16 groups, down from 61. An additional entrywise infinity bound changed none of these decisions. Every accepted output passed the independent directed dense comparison. [Four-restore receipt](slope-wide-0-0-cap4.jsonl.gz) · [Eight-restore receipt](slope-wide-0-0-cap8.jsonl.gz)

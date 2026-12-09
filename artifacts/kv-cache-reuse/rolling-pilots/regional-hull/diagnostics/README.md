# Regional bound controls

Directional postings in a head-specific transported frame recover the original tapes and exhaustive \(2^{-18}\) high lists. Their paid query K is 18,571,520 B cold and 17,408,256 B at seal. An optimistic coordinate-box threshold floor with a granted pivot still costs 4,067,496 and 3,478,588 B at cutoff \(1/16\), above split on both calls. Granting true score support inside rank intervals leaves substantial address budget for exact recovery. The bound applies to the tested posting and raw reveal rule. [Posting measurements and bounds](postings/README.md)

Reusing the previous query's complete high list misses newly qualifying rows at all 383 subsequent PG-19 64K calls. At the final endpoint, transferring by relative RoPE phase and granting each 128-row region its true live residual maximum still costs at least 3,526,912 B in the tested terminal screen, before acquiring the residual maxima. A width-16 oracle uses less there, with a flat pass and unpaid live bounds. This diagnoses the residual acquisition cost for the tested chronological summaries. [Temporal replay](temporal_profile.py) · [Phase transport](phase_reuse.py) · [Terminal cutoff](temporal_exact.py)

Convex log-sum-exp interpolation across transported anchors can upper-bound any fixed complement with an outward residual support bound. On the tested fixed 9,500-row retention profile, the nominal full-population cutting-plane control uses true residual support and still inflates the ordinary complement mass by 8.78–14.84 cold and 6.84–7.83 at seal. This screen uses offline information and floating-point optimization. Its result concerns that anchor bank and profile. [Control](convex_mass.py) · [Receipt](convex-mass.json)

From the repository root, set the capture inputs and single-thread settings from the [regional reader protocol](../hull/protocol.md), and set CONTROL to this directory. The mass interpolation screen additionally uses SciPy and HiGHS.

~~~sh
rtk proxy "$PY" -B "$CONTROL/temporal_profile.py" "$RAW/pg19-65536/layer_17.npz" "$OUT/temporal.json"
rtk proxy "$PY" -B "$CONTROL/phase_reuse.py" "$RAW/pg19-65536/layer_17.npz" "$CFG" "$OUT/phase-reuse.json"
rtk proxy "$PY" -B "$CONTROL/temporal_exact.py" "$PWD" "$RAW" "$CFG" "$OUT/temporal-exact.json"
rtk proxy "$PY" -B "$CONTROL/convex_mass.py" "$RAW" "$CFG" "$OUT/convex-mass.json"
~~~

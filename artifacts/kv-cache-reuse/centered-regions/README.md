# Centered value certification with paid key intervals

The same certificate can use a mass interval from a whole-key regional synopsis or from partially read pre-RoPE BF16 keys. The whole-region reader leaves exact key records unread and loses at paired p95 against the complete-key sparse-value controls. The staged key reader scans every coarse code and leaves many low-bit lines unread. With the centered value certificate it wins all 128 fourth- and fifth-panel warm calls and cuts the paired tail in both workloads and panels.

## Certificate for the emitted vector

For one query head, give each exact value class and exact-tail row a mass interval \([L_i,U_i]\) with the same positive score scaling. Define \(Z=\sum_i m_i\), \(N=\sum_i m_i v_i\) and \(Q=\sum_i m_i\lVert v_i\rVert^2\). The error of the actual emitted vector \(x\), in original attention-weighted value RMS, is \(\lVert N-Zx\rVert/\sqrt{ZQ}\).

For each paid value choose the clipped midpoint \(a_i\) of its mass interval and bound its radius by \(r_i\geq \max(a_i-L_i,U_i-a_i)\). Use \(U_i\) as the nominal mass and zero as the nominal value of each unpaid class. The residual is the nominal residual plus known-value terms \((m_i-a_i)(v_i-x)\) and unpaid-value terms \(m_iv_i+(U_i-m_i)x\). The known-value radius is at most the Euclidean norm of the coordinate radii \(\sum_i r_i |v_{ik}-x_k|\). The per-row triangle radius is also available. If \(c_i\) caps the unpaid norm and \(s\) caps \(\lVert x\rVert\), the unpaid term is bounded by \(\max(U_i c_i,L_i c_i+(U_i-L_i)s)\). Both endpoint terms are needed. Outward reductions include the nominal sum and quotient rounding, and divide by a lower bound on \(\sqrt{ZQ}\). The gate requires a usable positive scale and a finite outward error of at most 5% for every head. A valid regional layout whose gate becomes unusable pays the exact fallback. A malformed input can abort before emitting a result. [Certificate](certificate.py) · [Proof and exact examples](examples/README.md)

The 128-coordinate witness has true worst-case error 4.5077984753% at a BF16 completion. The new coordinate radius certifies 4.5077984754% for the same emitted vector. Summing Euclidean radii per row gives 5.9502939875%. A scalar example attains residual \(37/4\) with the second unpaid mass at its lower endpoint. Using only the upper-mass allowances would give 7. [Exact rational witness](examples/witness.json) · [Numerical and retry check](examples/implementation.json)

## Whole-key regions

Use 128-position singleton and short-pair exact-value regions, with pairs in group 1. After paying the mandatory exact bulk keys, rank new key and value purchases by estimated residual reduction per billed byte. The reader chooses using its paid intervals and observed values. Native scores are used separately to audit the returned vector and ordinary unopened mass. Both arms buy sparse raw V with the same directed gate. The stronger exact-key reference takes the cheaper of the measured complete packed exact reader and the complete split-plane exact reader with either sparse value rule.

| Panel | Workload | Regional wins against packed exact K | Paired p95 | Wins against cheapest exact K | Paired p95 |
| --- | --- | ---: | ---: | ---: | ---: |
| Development | PG-19 | 28/33 | +0.03707 pp | 14/33 | +0.18487 pp |
| Development | RULER | 27/33 | +0.01205 pp | 10/33 | +0.13098 pp |
| Fourth | PG-19 | 21/32 | +0.15657 pp | 4/32 | +0.32117 pp |
| Fourth | RULER | 21/32 | +0.05210 pp | 7/32 | +0.16702 pp |

Paired percentages are nearest-rank percentiles of the difference on each invocation divided by the original joint BF16 bytes, \(1024n\) for \(n\) visible rows. The table charges both groups together. Fourth-panel joint reads left 43–120 two-position exact-key records unread and certified all heads with a maximum bound of 4.9997%. The median fourth-panel value premium was 156,800 B on PG-19 and 102,656 B on RULER. Across both workloads the marginal p95 was higher than the packed exact control. After one publication the regional route lost on all eight fourth-panel histories. It saved 862,208 B across the warm queries against the packed control and added 9,697,152 B in publication writes. A separate post-RoPE K source reread costs another 512 B per sealed row. The maximum dense-audited ordinary unopened mass was 14.55% on development and 9.26% on the fourth panel. [Frozen transfer](transfer-plan.md) · [Development comparisons](compare-development.json) · [Fourth comparisons](compare-transfer.json) · [Publication ledger](transfer-summary.json)

## Staged key planes with the centered value certificate

Apply the value reader to mass boxes produced after the same paid key-line policy. The complete control chooses the cheaper complete key bank per group. The staged route buys that same complete bank in group 0 and uses the protected-pair low-bit layout in group 1. The position stream, norm intervals and exact tail are fully charged. Exporting the mass boxes makes the fixed key policy reproducible. The second pass validates the complete mass boxes against exact native keys, buys each selected V prototype once, and audits the actual output. All composed calls reached the gate on their paid first mass boxes. [Paid key format and fallback](../key-planes/README.md) · [Composition replay](reprice_planes.py)

| Panel | Workload | Warm wins against cheapest exact K | Paired p95 | Marginal p95, exact to staged | Lifetime saving |
| --- | --- | ---: | ---: | ---: | ---: |
| Development | PG-19 | 32/33 | −0.08026 pp | 12.09086% to 12.05663% | |
| Development | RULER | 32/33 | −0.04233 pp | 9.15122% to 9.08373% | |
| Fourth | PG-19 | 32/32 | −0.07606 pp | 10.16473% to 10.05122% | 1,892,480 B |
| Fourth | RULER | 32/32 | −0.02070 pp | 7.14132% to 7.12254% | 1,416,960 B |
| Fifth | PG-19 | 32/32 | −0.02824 pp | 9.60808% to 9.45543% | 1,355,904 B |
| Fifth | RULER | 32/32 | −0.07455 pp | 7.28282% to 7.20827% | 1,575,424 B |

The fourth-panel combination uses independently frozen component rules after measuring their individual behavior. At offset 36 the earlier value rule bought 61 and 67 extra V prototypes for RULER seeds 25 and 26. Centering reduces those premiums to 27 and 25 extra prototypes for the same key bills. The resulting invocation savings are 6,912 B and 6,272 B. A one-time transcode and all eight warm invocations saved 3,309,440 B across the eight histories, charging the 64,512 B exact-tail append per history. The first cold call won on three of eight histories and cost 56,320 B more in aggregate. [Fourth composition and full ledger](composed-fourth-summary.json)

The fifth panel froze the full composition before replay. Its four books and four seeds were disjoint from the training choices and fourth-panel cases. The RULER seed generators share their essay corpus across panels. All 768 emitted head vectors certified at a maximum of 4.9984%. The maximum dense-audited error was 3.2318%. Five of the eight first cold calls saved bytes, with an aggregate saving of 17,920 B. With one transcode, eight warm calls and the full exact-tail append, every history saved bytes and the total saving was 2,931,328 B. The first stage always read IDs and coarse keys, so these savings apply to low-bit key records across all 64 queries. [Frozen fifth plan](freeze-fifth.md) · [Fifth composition and full ledger](composed-fifth-summary.json)

## Reproduce

Use Python 3.12.10, NumPy 2.5.5, zlib 1.2.12 and the matching MLX 0.32.5 environment for native projection regeneration. Obtain the native greedy inputs and physical `JOINTKV2` development stores from the [layer-zero replay guide](../layer0/README.md). Follow the [fourth-panel](../../rekv-solve/directional/resident/fourth/README.md) and [fifth-panel](../../rekv-solve/directional/resident/fifth/README.md) capture recipes to obtain the native captures. The wrapper regenerates pre-RoPE projections from the pinned Qwen checkpoint, checks CPU re-rotation against every native BF16 K word, verifies V and token hashes, then builds the aligned physical stores. The wrapper regenerates the mass boxes from the paid key routes.

```sh
rtk proxy bash "$REPO/artifacts/kv-cache-reuse/centered-regions/reproduce.sh" \
  "$REPO" "$PYTHON" "$DEV_CAPTURES" "$DEV_STORES" \
  "$FOURTH_CAPTURES" "$FIFTH_CAPTURES" "$CHECKPOINT" "$OUT"
```

The frozen repricer’s standalone `mandatory_key_bytes` diagnostic used the complete-packed keys even when the composed arm had replaced their costs. The published repricer recalculates that field from the billed key route. A structural comparison on all three panels verified that the correction leaves every output digest, certificate, decision, canonical component bill and total identical. `frozen_reprice_planes.py` reconstructs the original bytes using the same inputs and arguments. [Frozen source](frozen_reprice_planes.py) · [Correction check](ledger-metadata-check.json)

The warm byte model assumes a resident workspace. The source reads, publication and observed exact-tail extension are priced for the sealed-prefix comparisons. The replay covers recorded native operator inputs and keeps CPU accumulator scratch, kernel latency, changing-generation quality and later reseals outside its claim. The staged route scans the ID stream and the coarse bank, so its low-bit savings leave ordinary missed mass and Li’s sublinear index criterion open. The next K3 experiment is to combine a cheap whole-region layout with page-local value geometry and compare it directly with this staged sparse reader, charging whatever additional value associations the certificate needs.

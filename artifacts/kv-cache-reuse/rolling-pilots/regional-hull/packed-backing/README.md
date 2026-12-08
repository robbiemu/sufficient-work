# Conditional hull with lossless BF16 backing

The reader purchases 16-byte subblock summaries before accessing the corresponding 16-row fine codes. On the two SmolLM3 64K development calls it buys 3,054,848 B and 2,320,256 B of K, against 3,609,984 B and 3,418,240 B for split-prefix. Exact pivots, all 298 head visits, shared sample and heavy sets, and all 1,024 emitted FP32 coordinates agree with the original tapes. The largest directed error ceilings are 4.8771% and 4.8756% of original weighted value RMS under the ideal-mark model. Sampled and suffix V remains common at 148,224/97,536 B. [Paid native replay](paid64-final-center.json) · [Conditional summaries](../conditional/protocol.md) · [Independent audit](../review/packed/review.md)

Each 128-row exact-backing page stores one sign-and-mantissa line per row, a 128-byte length array and a packed exponent stream. A paid directory line gives the lengths' page offset. The exponent alphabet uses a modulo-256 shift per coordinate and a canonical Huffman table trained only on RULER keys. It occupies 384 B. Records that would take at least 128 B store the original exponent bytes. A requested exact row buys at most one sign-and-mantissa line, one offset line, one length line and two exponent lines after the alphabet. These bounds hold for all native word patterns. A regression covers every possible BF16 word and tests an old exact reader across append. [Backing](packed_backing.py) · [Wire inputs and hashes](paid64-final-center.json)

The fused ledger charges both initial publication and three seals. It retains common exact raw writes, writes compressed new pages at each seal and decodes the older packed rows used for the one overlapping region rebuild. After the two measured queries it saves 368,640 B over split-prefix and 19,456 B over signed selective. At the cold endpoint alone it costs 699,520 B and 2,151,040 B more with publication. The publication advantage therefore depends on reuse and the measured sealed-query cost. The RULER-only 64K pair saves 248,448 B over split and costs 100,736 B more than signed. The ledger gives the incremental input reread cost for an unfused publisher. [64K lifecycle](paid64-final-center.json) · [Independent calibration and shorter lengths](ladder-final-center.json)

The geometry still needs 48,928 and 41,536 fine rows on the development calls. In the RULER-only ladder it opens all 15,872 cold 16K fine rows, 16,128 at the 16K seal, 31,616/31,872 at 32K and 50,544/42,480 at 64K. It loses to split on the 16K calls and wins query K at 32K and 64K. The complete native cohort and serving latency remain unmeasured for this reader. Ordinary unopened mass uses a distinct certificate from exact sampling. The worst ordinary cap is 33.1174% cold and 22.0145% at seal on the development calls, against realized 1.9153% and 1.3068%. [Native ladder](ladder-final-center.json) · [Ordinary mass](../conditional/ordinary64.json)

## Exact growth on the same storage reader

At four powers-of-two lengths, the same conditional index and compressed BF16 reader receive a published grid \(\tau_j=2^{\lfloor(\log_2 m)/2\rfloor-j/4}\) through \(j=8\). The keys have eight active coordinates at steps of \(1/8\) in \([-1,1]\), except for row zero which holds 16 on those coordinates. Four fixed native queries \(e_h+e_{h+4}/8\) give row zero an unscaled dot of 18 while all ordinary rows have dot at most \(9/8\). The templates equal these four queries and the residual maps are identity. This geometry stays inside the int16 support format. Exact suffix length is 64. Original values occupy a certified ball of radius at most \(\sqrt{5}/128\) up to outward rounding around the BF16 vector \(e_{16}\).

The reader buys row zero and the exact suffix. Every ordinary frontier region is below that pivot even after directed support rounding. The one sink region can charge at most \(O(W)\) refinements, exact keys and fine rows at width \(W=\Theta(\sqrt m)\). Setup reads \(O(m/W)\) growing-width regions, giving \(O(\sqrt m)\) total deterministic pivot and metadata cost. For the recorded family, one 16-row fine block sufficed at each length.

After funding the earliest true pivot, each normalized weight is at most one. A shared mark above \(t=2^{3-\lfloor(\log_2 m)/2\rfloor}\) cannot enter any scheduled sample because \(t\tau_j\ge 2\). The reader uses directed geometric gaps and exact interval refinement with the same shared conditional mark for all heads. The number \(X\) of low addresses is binomial with mean \(\Theta(\sqrt m)\). Each low address costs at most five exact K lines and one V row, and refinements take expected polylogarithmic work. The benchmark reports actual acquired bits. A polynomial sparse byte budget of order \(m^{3/4}\) and a binomial tail give exponentially small dense fallback probability beyond a fixed length. The dense fallback incurs a separate full exact K/V reread and retains all sunk acquisitions. In the unbounded proof, addressing and accumulation can use growing integer widths and blocked directed sums. [Prior exact mark proof](../growth/growth-proof.md) · [Combined growth receipt](growth-final-center.json)

For any actual FP32 word \(x\), a certified centre \(c\) and radius \(r\) give the deterministic normalized error ceiling \((\|x-c\|+r)/(\|c\|-r)\). The current gate checks the sampled word and can certify the representable center as a replacement. On this family the gate stops at level zero, where every reported membership uses the exact original value of the normalized BF16 dot weight and the shared mark law. For example, with 4,096 sealed rows the schedule starts at \(\tau_0=64\) and \(t=1/8\). Marks above \(1/8\) cannot hit even at \(\tau_8=16\). A mark below \(1/8\) still needs an exact weight comparison. This exclusion keeps the region proof from buying every row's mark or fine prefix. The same storage reader on the decoder ladder has a much less separated pivot and the full original first-entry guard. Its observed fine traffic limits how far the structured growth result transfers.

| Sealed rows | K bytes | V bytes | Low-mark addresses | Fine rows |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 332,544 | 19,968 | 514 | 16 |
| 16,384 | 486,272 | 24,576 | 1,015 | 16 |
| 32,768 | 792,960 | 32,000 | 2,050 | 16 |
| 65,536 | 824,320 | 28,160 | 2,038 | 16 |

The largest directed word bound across these sixteen vectors is 2.039% of original weighted RMS. The packed construction processes each new row once and can reread older exact words when a dyadic level is enabled. Total construction through \(m\) rows is \(O(m\log m)\) under the stated append accounting, with \(O(m)\) retained index and backing. Charging bit supply as memory traffic adds an expected \(O(\sqrt m\log m)\) bits on the sparse path. The asymptotic paid-read statement assumes ideal bits and fixed-width cache records, with growing address width accounted for separately.

## Boundary fixtures

A retained fine reader originally kept exported mutable page buffers across a seal. That prevented the writer from appending. The corrected reader pins the paid native rail snapshot, acquires a rail record at first use and keeps an unexported code window between calls. The reference fixture certifies an old fine cap after the seal and keeps that snapshot's word and addressing semantics. It exercises interleaved calls on one writer and reader. A centre at the smallest odd half-precision increment previously fell between native \(2^{-23}\) lattice points. The writer now rounds the stored half centre onto that lattice and forms the certified offsets from the resulting word. The repaired small fixture keeps the caps above every original score. A separate case overflows the signed conditional support record on finite BF16 input. The exact words still publish, partial summary traffic is charged, and a dense read proves the issued result. A deliberately exhausted structured byte budget likewise buys the entire packed K plus V and retains prior purchases. [Native boundaries](paid64-final-center.json) · [Structured dense bill](growth-final-center.json)

## Reproduction

Use the [authenticated capture, model configuration and Python setup](../hull/protocol.md). Set PACKET to this directory and run from the repo root. Use the assertion-enabled interpreter and one BLAS thread. The two derived sources are checked against the independently reviewed conditional reader and geometric-mark issuer.

~~~sh
rtk proxy "$PY" -B "$PACKET/derive.py" "$PACKET/../conditional/conditional_hull.py" "$OUT/paid_hull.py"
rtk proxy "$PY" -B "$PACKET/derive_growth.py" "$PACKET/../growth/exact_growth.py" "$OUT/paid_exact_growth.py"
rtk proxy cmp "$OUT/paid_hull.py" "$PACKET/paid_hull.py"
rtk proxy cmp "$OUT/paid_exact_growth.py" "$PACKET/paid_exact_growth.py"
rtk proxy "$PY" -B "$PACKET/replay_backing.py" "$PWD" "$RAW" "$CFG" "$PACKET/../conditional/final64.json" "$OUT/packed-64.json"
rtk proxy "$PY" -B "$PACKET/replay_backing.py" "$PWD" "$RAW" "$CFG" "$PACKET/../conditional/ladder.json" "$OUT/packed-ladder.json" --lengths 16384 32768 65536 --external ruler
rtk proxy "$PY" -B "$PACKET/grow_packed.py" "$PWD" "$CFG" "$PACKET/../growth" "$OUT/packed-growth-final-center.json"
rtk proxy cmp "$OUT/packed-64.json" "$PACKET/paid64-final-center.json"
rtk proxy cmp "$OUT/packed-ladder.json" "$PACKET/ladder-final-center.json"
rtk proxy cmp "$OUT/packed-growth-final-center.json" "$PACKET/growth-final-center.json"
~~~

# Independent audit of packing both readers

**The four-arm comparison is supported in its matched-grid backing-byte model.** At revision `b3a6ba60f6f811e4a20c93291d3d989868f46d88`, I reproduced the 15 generated calls and independently rebuilt all 412 split packets from the seven authenticated key archives. I applied those physical sizes to the archived primary and redraw decisions. The original native comparison against unpacked split remains reproducible. Packing split materially narrows the margins.

| History | Calls | Packed candidate fused B | Packed split fused B | Saving | Strict wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six separate | 2,304 | 5,238,918,272 | 5,347,993,216 | 2.04% | 1,922 |
| One carried | 1,152 | 2,571,432,832 | 2,703,378,432 | 4.88% | 1,109 |

Each 384-call window takes its 365th ordered price separately for each arm. The packed candidate has the lower p95 in all nine primary windows. The PG-19, RULER and carried 16K margins are 11,264, 18,688 and 22,400 B. The first additional PG-19 seed schedule leaves only 1,152 B. These schedules use the same inputs and stay outside the primary totals.

## Charges and checks

[The independent packet builder](native_packets.py) checks the published manifests and archive and key hashes. It obtains two-bit symbols from the three quarter cuts, counts possible BF16 words inside each outward three-bit bin by searching a sorted alphabet including both zeros, and computes exact byte-aligned row widths and padded rank-page extents. It has a separate 512-lane rANS encoder, a fresh zlib stream per segment, a 16-byte header and 128-byte alignment. Neither audit script imports the reader, writer or their pricing functions.

At PG-19 16K the cold split base is 124 pages at 4,608 B each. A 47,173 B metadata stream and 472,472 B string stream with the header round to 519,680 B. Adding the directory gives 519,808 B against 571,392 B, saving 51,584 B. Every later one-page packet here still costs 4,608 B. The carried history retains its own 388 seals, including all intervening pages. Only its cold segment is large enough for the 512-lane code. Its saving stays at 52,480 B per query through 64K.

[The ledger check](native_ledger.py) rebuilds both writers, including the carried width change, partial directory writes, separate companion publications and resident sizes. At each split seal the extra builder buys the new base pages, a source line and any earlier companion directory, then writes the packet and new directory. Each query replaces the entire logical first pass with one paid directory and its packets. A dense exit retains all sparse purchases, including fourth-plane lines. The reported fallback increment on an issued call is hypothetical. The candidate pays for its line-rounded forward random source. Split gets the completed tape and reached grid free. The common norm costs 128 B per call in lifetime totals and is omitted from both p95s.

## Why PG-19 at 64K reverses

The candidate wins 193 of 384 calls and its p95 is 14,848 B lower. Its 383 issued calls save 8,987,904 B in total. I replayed offset 230 directly through `split_pack_walk.py`. The four heads stopped at levels 3, 3, 2 and exhaustion. The candidate consumed 751,744 source bits, billed at 94,080 B. Split retained 328,320 B of fourth-plane lines and bought another 8,656,640 B of keys and 16,504,320 B of values. Both layouts emitted the archived FP32 words. The candidate paid 36,718,336 B and packed split 29,080,320 B. The 7,638,016 B loss leaves 1,349,888 B in net query savings. The candidate writer costs 4,046,464 B more, so **the candidate loses 2,696,576 B over the history** under both writer models.

## Verification scope

On macOS with CPython 3.12.10, NumPy 2.5.5 and zlib 1.2.12, all generated fields matched apart from the compressor version label. The independent builder matched the live packet hashes and rank extents for PG-19 16K and 64K and the carried history. I checked 17 live call receipts, including the fallback above and the four seal offsets of the other four windows. The full-panel figures in this audit reprice archived decisions using independently built native packets. The comparison measures backing transfers under fresh query-local staging. It leaves scratch bandwidth, latency and generalization to new histories open.

Run from the repository root. Set `R` to the directory containing the two audit scripts, `P` to the paid-query directory, and `RAW` and `NEST` to the authenticated capture directories. The last two commands check a complete live four-arm output directory including both redraw schedules.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B "$P/check_split_packed.py"
python3 -B "$R/native_packets.py" "$RAW" --nested "$NEST"
python3 -B "$P/split_pack_walk.py" "$RAW" "$SPOT" --case pg19-65536 --offsets 230
python3 -B "$R/native_ledger.py" "$SPOT" --case pg19-65536 --offsets 230
python3 -B "$R/native_packets.py" "$RAW" --nested "$NEST" --receipts "$OUT"
python3 -B "$R/native_ledger.py" "$OUT" --redraws
```

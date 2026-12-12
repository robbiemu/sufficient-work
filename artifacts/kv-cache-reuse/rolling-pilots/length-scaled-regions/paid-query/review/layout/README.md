# Independent review of packed short prefixes and additional seeds

I support the 16K layout comparison in [the compressed replay](../../short.md) for the [reviewed files](inputs.sha256). For [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md), this changes the price of [the same short reader](../short/README.md). It buys every first prefix and skips no sealed regions. For a fixed call with fresh independent bits, the [inherited guarantee](../../../dyadic/proof.md) bounds the chance of any head missing its tolerance by 5%. That tolerance is 5% of original weighted value RMS in Euclidean error of the emitted FP32 vector against dense attention. The seeds establish no history-wide guarantee. Ordinary unopened mass remains separate.

## A history mismatch caught and retested

Use the identity basis and 192 rows with only one nonzero coordinate. Row zero and the suffix have zero keys and value \(+1\). The 127 other sealed rows have value \(-1\), with keys all \(-24\) in one history and \(+24\) in another. Query 16 on that coordinate. The two dense means are \((65-127e^s)/(65+127e^s)\), \(s=\pm384/\sqrt{128}\), with RMS one.

[The original API](crossed.json) accepted the negative companion with the positive keys. The page count matched. At seed 3 all heads issued \(+1\) against a dense mean near \(-1\), with reported guard below 0.030. [The regression](snapshot.py) checks that revision `a12863b8` rejects cross-history publication, view and query. Removing only the owner checks and initialization restores the previous source digest. Both valid pairings still issue the correct signs. The measured calls use matched writers. Serialized access and intact published bytes remain assumptions.

## Physical check

[wire.py](wire.py) rebuilt all twelve native images and parsed one flat byte stream per image. In-band lengths suffice. A scalar decoder reconstructed every 256-bit string. All bases, bit allocations, rails, radii and first strings agreed byte for byte.

In [packed.py](../../packed.py), with \(L=65536,M=4096\), the encoder emits a low digit exactly when \(x\ge fL^2/M\) for frequency \(f\). After any emission and division, \(fL/M\le y<fL^2/M\). The encoded state \(s=M\lfloor y/f\rfloor+c+(y\bmod f)\) stays in \([L,L^2)\). Its residue identifies the unique frequency interval starting at \(c\), recovering \(y=f\lfloor s/M\rfloor+(s\bmod M)-c\). Exactly when \(y<L\) one digit must be restored. Reversing symbol groups preserves ascending lane order within each group. Every digit was consumed and all 512 states returned to \(L\).

The cold packet covers 124 pages. Each single-page extension adds 4,608 B including padding. I retained the original writer and charged the extra descriptor reads, directory traffic, four full base reads, new first strings and rails, seven radius-line reads and padded writes.

| Window | Saved per query B | Added writer B | Extra resident B | Net saving vs unpacked B |
| --- | ---: | ---: | ---: | ---: |
| PG-19 | 55,296 | 1,282,944 | 563,456 | 19,950,720 |
| RULER | 56,064 | 1,282,176 | 562,688 | 20,246,400 |
| Nested | 55,808 | 1,282,432 | 562,944 | 20,147,840 |

The [576-row fixture](wire.py) saves 23,296 B on one query against 80,000 B extra publication. An outage after 64 source bits forces dense completion at 339,840 B including the sunk packets and source, plus the common norm. An incompressible packet uses raw strings.

## Paired controls

[check.py](check.py) joined 1,152 original pairs and 2,304 extra pairs. Tape and output digests, issuance, guards and check counts agreed. The original set had six dense exits and the additional seeds gave twelve. At PG-19 draw 1, unpacked p95 **lost 2,560 B**. The packed layout saved 52,736 B on that comparison and beat split at p95 in all nine windows. Each p95 is the 365th of 384 whole calls, charging the candidate for 128 B source lines, granting split its tape and omitting the same 128 B norm. Including norms and both writers, fused savings on the primary histories were 391,342,848 B across six separate histories and 187,596,928 B on the nested trajectory.

[spot.py](spot.py) reran six pairs, including three dense exits. I trapped actual backing gathers, counted source bits, reconstructed split from BF16 boxes and rank sizes, and used the MPFR observer’s intervals to recompute 63 sets of masks, first entries and guard decisions. Coordinatewise summation reproduced 8,064 candidate words. The paired calls matched all 3,072 final words. At [RULER offset 328](ruler-16384-1-328-329.jsonl) the first redraw exhausted the grid and lost 1,908,352 B against split. The original call issued. I did not rerun every native call or measure latency.

## Reproduce

Run from the repository root with [the pinned inputs and environment variables](../../reproduce.md). I used CPython 3.12.10, NumPy 2.5.5 and zlib 1.2.12. Its packet hashes matched the archived zlib 1.3.1 output. The first three checks need no captures.

```sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
R="$P/review/layout"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$Y" -B "$R/check.py"
"$Y" -B "$R/snapshot.py"
"$Y" -B "$R/wire.py"
"$Y" -B "$R/wire.py" --raw "$RAW" --nested "$NEST" --evidence "$P/evidence"
"$Y" -B "$R/spot.py" --raw "$RAW" --nested "$NEST" --mpfr "$MPFR" --evidence "$P/evidence"
"$Y" -B "$P/redraw.py" "$RAW" "$MPFR" "$OUT" --packed --case ruler-16384 --draw 1 --start 328 --end 329
```

# Exact marks on a paid growing hull cache

The reader in [the native hybrid](hull_hybrid.py) and the [exact-growth replay](exact_growth.py) reads the same append-maintained regional hulls and the same exact BF16 backing. The native endpoint run retains the original adaptive grid and the captured marks. The growing regime uses a public length-scaled grid and an ideal-bit source. Its low-mark generation and comparisons preserve the shared uniform row law.

## A checked growing regime

Take a fixed four-head group at native width 128. Ordinary sealed and suffix keys have their first eight coordinates in \([-1,1]\) at steps of \(1/8\) and the rest zero. Row zero is an immutable sink with 24 in the first eight coordinates. Head \(h\) has the fixed query \(e_h+e_{h+4}/8\), for \(0\le h<4\). The published templates equal these four fixed vectors, and the residual maps are identity. This example permits arbitrary original BF16 values in a published ball centered at a representable vector \(c\) with outward radius \(r\), provided \(r/(\|c\|-r)\le 1/20\). The runnable fixture varies keys and values in both signs and has \(c=e_{16}\) and \(r\le\sqrt{5}/128\) up to directed rounding. It uses an exact 64-row suffix. The original writer also requires each stored half center to lie on the native \(2^{-23}\) lattice at every enabled width. A family with ordinary active coordinates at eighths in \([1/4,3/4]\) meets this condition, as do the finite examples below. The periodic finite fixture can exceed the center lattice at larger widths. The [combined reader](../packed-backing/README.md) rounds its stored centers onto the native lattice and has a regression for this failure.

A sealed pool of size \(m\) uses full frontier width \(W=2^{\lfloor\log_2(2\lfloor\sqrt m\rfloor)\rfloor}\), with the reader's 128-row floor. The last incomplete block is decomposed into disjoint smaller dyadic regions. The published hull family has a fixed 384-byte record per aligned region per phase. Setup therefore buys at most \(O(\sqrt m+\log m)\) records. The packed reader gives each phase and width its own append arena. The length and addresses of the arenas are derived from alignment, the committed pool length and a paid header. This work uses a frontier of nodes and no ownership entry per sealed row.

The borrowed raw sink already witnesses an original logit of \(24(1+1/8)/\sqrt{128}\) in every head. In every region disjoint from that sink, all logits are at most \((1+1/8)/\sqrt{128}\). The directed paired-hull bound in the fixture uses unit template coefficient, zero residual, a dyadically stored center and an upward projection cell of width \(2^{-8}\) before scaling. These caps therefore remain below the sink's lower score on ordinary regions. The best-first paid pivot can refine only the branch that contains the sink. Once it reaches 128 rows, it is allowed to read the whole fine page and revisit its small children. This contributes \(O(\log m)\) additional records and at most a constant number of raw and fine rows. An equal-score region is a boundary. The same inclusive pivot traversal can require every row if nothing separates the incumbent.

## Exact sample law with sparse marks

Let \(k=\lfloor(\log_2 m)/2\rfloor\), let \(\tau_j=2^{k-j/4}\) for \(0\le j\le8\), and set \(t=2^{3-k}\) for \(k\ge4\). The nine-level grid is public. At every level \(\tau_j t\ge2\). The funded exact pivot implies \(w_{hi}\le1\) on the entire cache. Consequently any ideal shared mark \(U_i>t\) is outside every sample at the scheduled horizon. This proof supplies the global high-set exclusion before buying a row prefix.

The algorithm draws a Bernoulli-\(t\) address list by consecutive geometric gaps. Each draw uses an independent uniform bit stream and inverts survival \((1-t)^g\) by binary search. For each selected address it draws an independent conditional mark \(U_i=tZ_i\), with \(Z_i\) uniform on \((0,1)\). The same \(Z_i\) supplies every head's decisions. Unselected addresses admit independent marks uniform on \((t,1)\), which never need inspection. Combining these two bands gives mutually independent uniform \(U_i\) on \((0,1)\).

The implementation encloses dyadic survival by multiplication with directed integer rounding at a common \(2^{-b}\) scale. For a tested power with exponent \(g\), at most \(g-1\) multiplications contribute at most two ulps each to the enclosure width in the expanded multiplication tree. The probability of an initial precision ambiguity is \(O(m^2 2^{-b})\), by the width of the enclosures and a union bound over all \(m+1\) candidate cutpoints. The code starts at \(b\ge4\log_2(m+1)\) and refines with the same uniform prefix. Each comparison uses \(O(\log m)\) directed multiplications, and the search uses \(O(\log m)\) comparisons. This gives polylogarithmic expected work and \(O(\log m)\) expected bits per gap.

A proposed row buys its exact BF16 dot numerators. The query encloses the two sides of

\[
 \log Z_i \le (q_h^T k_i-p_h)/\sqrt{128}-3\log 2
\]

for \(j=0\), using the exact dyadic dot, directed binary-prefix bounds, and adjacent Decimal enclosures of square root and logarithm. The logs of the true conditional cutoff probabilities are bounded uniformly in this fixture. Each comparison with a continuous uniform mark terminates almost surely with finite expected refinement. At a threshold ambiguity the code refines the same stream and spends additional bits. The pointwise early bound on the word is sufficient at level zero, so the later scheduled levels are unused on this family. The finite program uses a seeded bit generator for reproducibility. Its ideal-law proof assumes independent uniform input bits, while the two native output receipts retain the original discrete field.

## Actual words and dense cost

For any emitted FP32 vector \(x\), the exact original attention answer satisfies \(\|y-c\|\le r\) and the original weighted value RMS satisfies \(M\ge\|c\|-r\). The directed test is

\[
 \frac{\|x-c\|+r}{\|c\|-r}\le\frac1{20}.
\]

It charges the serialized 384-byte value-ball record and checks the actual sampled words. If checked arithmetic changes the estimator words enough to miss this test, the same record's certified center word supplies a valid issued result. Sample and heavy decisions still use the original exact weights and shared marks. Construction updates the radius from new values and can use the V words present at append. No nonzero-output relative division is attempted when the value energy is zero and a dense zero output is proved.

Let \(X\sim \operatorname{Binomial}(m,t)\). Counting metadata, the paid pivot, raw low keys, exact suffix, and the union of sampled values, the sparse path buys at most \(C_0+C_1\sqrt m+C_2X\) bytes. One deterministic budget the program uses is a fixed reserve plus \(1024\lfloor m^{3/4}\rfloor\) bytes. In the stated family only a large address list can exhaust it at large \(m\). Its probability is at most \(\exp(-c'm^{3/4})\) for a fixed positive constant beyond a fixed length, by the binomial Chernoff bound. The fallback buys all raw K and V and retains every charged prior acquisition in the bill, including rereads. Thus its contribution is \(o(1)\) to expected bytes, and the total expected paid query cost is \(O(\sqrt m)\). This asymptotic claim uses mathematical addresses and directed blocked dense accumulation beyond the reference reduction limit of \(2^{25}\) terms. The three tested sizes lie within the reference range. Expected mark and interval work is \(O(\sqrt m\,\mathrm{polylog}(m))\). At growing address widths, row IDs and scalar counts use \(O(\log m)\) bits, with the corresponding polylogarithmic factor if charged separately.

Each new row contributes to at most one record at each enabled dyadic width. The writer retains \(O(m)\) records and may reread old raw keys to finish a region or enable a width. Its total charged construction through \(m\) rows is \(O(m\log m)\) at fixed widths of the native head and hull fields. The append fixture exercises the two promotions on the same writer and preserves the cold-built query decisions and word hashes.

## Measurements and limits

| Sealed rows | Paid K bytes | Paid V bytes | Low-mark proposals | Fine codes bought |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 331,264 | 18,944 | 514 | 128 |
| 16,384 | 472,576 | 19,968 | 1,015 | 128 |
| 65,536 | 759,808 | 21,760 | 2,038 | 128 |

The native PG-19 RULER-calibrated ladder uses the original fixed grid. Its 16K and 32K endpoints open every fine row, and its 64K endpoints still open most fine rows. The structured growth evidence applies to the published sink geometry, scaled grid and value ball. Real decoder growth on the original grid is open. With finite nonzero minimum normalized BF16 weights, a fixed grid also eventually gives \(\Omega(m)\) expected exact per-row sample IDs. This is a scope limit for that original schedule.

Reproduce using the [regional reader protocol](../hull/protocol.md) and set PY, REPO, RAW, CFG, and OUT as described there. Set PACKET to this directory.

~~~sh
rtk proxy "$PY" -B "$PACKET/hull_hybrid.py" "$REPO" "$RAW" "$CFG" "$PACKET/../hull" "$OUT/hull-hybrid.json"
rtk proxy "$PY" -B "$PACKET/exact_growth.py" "$REPO" "$CFG" "$PACKET/../hull" "$OUT/exact-growth.json"
rtk proxy "$PY" -B "$PACKET/append_growth.py" "$REPO" "$CFG" "$PACKET/../hull" "$OUT/exact-growth.json" "$OUT/append-growth.json"
~~~

# Reproduction from the repository root

[Build the companion manuscript](paper-note.md)

The deposit builds on [43ba6a4](https://github.com/robbiemu/sufficient-work/commit/43ba6a4221b72b403f44703509f686729da84f02) and the [adjacent dyadic package](../dyadic/README.md). It contains proofs, source, compact receipts, independently written checks and a [manifest](SHA256SUMS). The operand and model archives stay outside this tree. Run all commands with assertions enabled from the repository root.

## Without operand archives

The report-only check uses Python 3.9 or newer with the standard library. It hashes both packages, reconciles the frozen 3,456 calls, the 1,152 paired short replays, both extra sets of 2,304 seeded runs, the independent price reconstruction and the generated exhibits. This checks the deposit. It cannot independently recover native output words from their hashes.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/verify.py" --report-only
~~~

Use assertion-enabled CPython 3.12.10 with NumPy 2.5.5 for numerical checks. Set `Y` to the interpreter in that environment. Each process handles one call at a time. The inherited statistical gate uses a module-global risk schedule.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
"$Y" -B "$P/verify.py"
~~~

This also exercises the packed range tree, the direct-scan fixtures, the signed-sum and rounding boundaries, the publication snapshot, the codec, and the independent small examples. All fixtures run on CPU. A user of the deterministic tree can call it directly with native, little-endian unsigned 16-bit arrays holding BF16 words.

The review-response checks add three separate controls. `check_dictionary.py` compares physically serialized distinct-key aggregates with the tree, both with repeated keys and on a duplicate-free fixture. `check_precision.py` exercises the full output reduction on integer Q/K coordinates outside the BF16 alphabet, including a counterexample to reusing the old fixed search bracket. `check_split_packed.py` checks an independently packed split first pass, its decoded decisions, and its publication and dense-recovery accounting. These CPU fixtures do not replace the authenticated native replay described below. [Dictionary results](dictionary.md) · [Precision statement](precision.md) · [Split packing and native command](split-packing.md)

~~~python
from range_tree import Writer

writer = Writer()
writer.extend(keys, values)       # n by 128 and n by 128
reader = writer.reader()          # snapshot for just this call
answers = reader.query(queries)   # h by 128, fixed h
print(reader.cost(), writer.bill, writer.size())
~~~

Place `$P` on `PYTHONPATH` when importing `range_tree` this way. Each result is the actual FP32 vector and a diagnostic record. Use [the exact replay contract](index.md) to verify a vector. For an executable example use `"$Y" -B "$P/check_tree.py"`. The very large high-dimensional enumeration is not a practical construction. Review the fixed cutoffs in [range_tree.py](range_tree.py) before choosing a new fixture.

## Calling the shared-mark reader

For the practical path, use the same import convention with `$P` on `PYTHONPATH`. The following is the serialized publication contract used by the short replays. The writer receives little-endian BF16 word matrices. The single call uses a decoded BF16 query matrix with four rows. The writer capacity and scheduled phases are fixed before the first query.

~~~python
from packed import Alias, packed_query
from calibrate import BANK
from dyadic_index import Writer
from inputs import decode
from replay_paid import phase_for

writer = Writer(capacity, BANK.read_bytes(), tuple(target_positions))
companion = Alias()
for new_keys, new_values, four_queries in steps:
    previous = writer.m
    writer.append(new_keys, new_values)
    if writer.m != previous and writer.n < 16384:
        companion.publish(writer)
    reader = packed_query(writer, companion, decode(four_queries),
                          phase_for(writer.n-1, writer.targets))
    print(reader.output, reader.log["joint_plus_source_B"])
~~~

Here `steps` provides a cold batch followed by chronological batches through each intervening seal. Use one companion for that writer only. Finish the read before the next append. The default entropy source supplies fresh bits. Deterministic testing can use the explicit replay seeds below. Include `reader.log["traffic"]["norm_B"]` separately and add `sum(companion.bill.values())` to the original writer ledger once over the history. The stand-alone test `"$Y" -B "$P/check_packed.py"` includes a public entry-point example with generated inputs.

## Native replay

Use [the original input instructions](../dyadic/reproduce.md#native-operands-and-exact-score-checks) for the verified SmolLM3 layer-17 archives, [MPFR checker source](../review/grants/weights.c), and the [separate nested trajectory](../dyadic/evidence/nested.json). Set `RAW` to `verified/raw/smollm3`, `NEST` to the directory with `nested.npz` and `nested.json`, and `MPFR` to the built shared library. The original separate histories use published Metal words. The nested history and calibration used CUDA on Spark. Substitution of another backend's capture is not implied by matching the model name. The loaders check native hashes, shapes, positions and the frozen [calibration bank](../dyadic/calibration.json).

The original comparison used Linux aarch64 CPU on Spark, GNU MPFR 4.2.1 and zlib 1.3.1. Exact archived wire bytes depend on the compressor version. The checks report both zlib version labels and compare all other fields, including the actual packet hashes. A different compliant compressor can preserve the decisions while changing the layout hash and bill. In that case the check fails. Use a fresh output folder. The example builds the observer before running the checks.

~~~sh
mkdir -p "$OUT"
MPFR="$OUT/weights.so"
cc -O2 -fPIC -shared "$P/../review/grants/weights.c" -o "$MPFR" -lmpfr -lgmp
"$Y" -B "$P/verify.py" --raw "$RAW" --mpfr "$MPFR" --nested "$NEST"
~~~

That command checks the entire report and fixtures, reruns the two original 64K interiors through the deterministic raw-leaf implementation, independently checks all 1,024 emitted words by integer arithmetic, and reproduces selected 16K checks on both layouts. Omitting `--nested` skips the nested archive and the independent three-window spot checks. At 64K the index pays 33,583,232 B and 33,649,152 B. A loss to raw dense is the expected control. The deterministic proof is in [proof.md](proof.md).

### Can exact affine compression lower the dimension?

[The rank check](block_rank.py) examines aligned, nonoverlapping blocks from row zero of the original PG-19 keys. A final incomplete block is excluded. The two sealed prefixes overlap. They are separate checkpoints of the same history.

~~~sh
"$Y" -B "$P/block_rank.py" "$RAW"
~~~

| Rows per block | Blocks at 127 | Blocks at 255 | Affine dimension of every block |
| ---: | ---: | ---: | ---: |
| 8 | 8,144 | 8,160 | 7 |
| 128 | 509 | 510 | 127 |
| 256 | 254 | 255 | 128 |

Subtract the first row in each block after converting the original keys to integers in units of \(2^{-133}\). Gaussian elimination modulo the prime 65,537 finds a nonsingular minor of the largest possible order in every case. A nonzero residue implies a nonzero integer determinant, so the dimension over the reals is also maximal. The check compares every finite BF16 encoding against [the integer converter](bucket.py). This is an offline diagnostic. It gives no free information to either reader.

None of these blocks has an exact affine representation in fewer dimensions than the last column allows. Eight keys still need only seven dimensions, but there are thousands of such small blocks. The check leaves open other groupings or an approximate projection with a paid residual bound.

### Checking the public length switch

Run [the public entry-point check](check_dispatch.py) with the same inputs. It calls `packed_query` at offsets 0, 127, 255 and 383 on 64K PG-19 and at all three lengths of the nested history. Within each history it carries a single writer, checks the forward byte source and its price, and compares the results with the complete tape. Omitting `--nested` limits the check to PG-19.

~~~sh
"$Y" -B "$P/check_dispatch.py" "$RAW" --nested "$NEST"
~~~

The columns give history, nominal length, offset, visible length, implementation, joint bytes including the source and untouched sealed regions. The nested 16K calls use the packed layout, then the 32K and 64K calls use the regional reader. The two interior 64K PG-19 calls must leave 1,882 and 561 sealed regions untouched.

### Rebuilding the 16K panels

[The earlier replay](../dyadic/reproduce.md) gives the full 32K and 64K controls and independent grid checks. The short panel fixes the original tapes with seed `2026121117 + visible - 65216`. The two other schedules issue directly using `4000000000 + history*1000000 + draw*100000 + visible`, where history is 0 for PG-19, 1 for RULER and 2 for nested. Draw is 1 or 2. This keeps every extra seeded call disjoint without changing the writer or fitting anything.

The commands below reproduce all compact rows. They take longer than the default verification path. Each invocation reads fresh inputs and carries the writer through the positions it needs. The packed primary replay uses `--all`. Without it the driver checks four positions and the complete publication stream. The uncompressed and packed redraws belong in separate output folders.

~~~sh
for history in pg19-16384 ruler-16384 nested
do
  input="$RAW"
  if [ "$history" = nested ]
  then
    input="$NEST"
  fi
  "$Y" -B "$P/oracle16.py" "$input" "$MPFR" "$OUT/oracle" --case "$history"
  "$Y" -B "$P/short_walk.py" "$input" "$OUT/short" --case "$history"
  "$Y" -B "$P/pack_walk.py" "$input" "$OUT/packed" --case "$history" --all
  for draw in 1 2
  do
    "$Y" -B "$P/redraw.py" "$input" "$MPFR" "$OUT/redraw" --case "$history" --draw "$draw"
    "$Y" -B "$P/redraw.py" "$input" "$MPFR" "$OUT/redraw-packed" --case "$history" --draw "$draw" --packed
  done
done
"$Y" -B "$P/compare.py" "$OUT"
~~~

The [report](report.py) and [packed report](packed_report.py) read compressed evidence. [The exhibits](exhibits.py) regenerate the marked table bodies in [short.md](short.md) and [the SVG](savings.svg). Use `python3 -B "$P/exhibits.py" --check` for a read-only comparison. The [geometric](review/geometry/README.md), [numerical](review/numerics/README.md), [criterion](review/criterion/README.md), [tree](review/tree/README.md), [short-path](review/short/README.md) and [layout](review/layout/README.md) reviews state their individual checks and omissions.

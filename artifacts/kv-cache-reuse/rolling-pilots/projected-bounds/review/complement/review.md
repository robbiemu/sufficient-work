# Independent review of the addressed complement

The sorted high-list grant suffices for the addressed audit. The 2⁻¹⁸ policy issues all four heads at each of the two frozen endpoints. The 2⁻¹⁶ policy exhausts the grid on one head per endpoint and uses the four-head dense replacement. The producer receipt reproduced byte for byte. A separate replay checked the addresses, exact BF16 pivots, high and audit classifications, directed residual caps, output hashes, and raw operand gathers. [Producer replay](producer-replay.json) · [Independent receipt](independent.json)

## Rank selection and pivot

Let the sealed row universe be 0 through m−1 and let hᵢ be the sorted distinct high IDs, with i starting at zero. Exactly hᵢ−i complement IDs are strictly below hᵢ. This sequence is nondecreasing. For the zero-based complement rank r, the condition hᵢ−i≤r holds exactly when hᵢ is before the rth complement ID. A right binary search counts those high IDs. Adding that count to r gives the addressed row. For example, in 0 through 6 with high IDs 1, 2, and 5, the sequence hᵢ−i is 1, 1, 3. Rank 1 skips two high IDs and selects row 3. The search inspects O(log(|H|+1)) IDs per draw.

I compared the implementation with explicit complement enumeration on all 32,767 sets for universe sizes 0 through 14, covering 212,993 valid ranks, and checked repeated, out-of-order ranks at the uint16 endpoint. The map handles an empty high set and gives no output for an empty rank list. The current serving wrapper requires both a nonempty high set and a nonempty complement. Byte accounting uses a contiguous aligned uint16 list and one 128-B header. [Replay and checks](check_addressed.py)

Exact native integer dots confirmed that row 0 and the complete suffix include every head's maximum value. The winning rows are [0, 0, 0, 0] and [0, 0, 65457, 0] by endpoint. Directed 160-bit MPFR intervals independently marked the same rows above each cap. In general, an exhaustive list of sealed rows at or above c times a valid lower pivot witness ensures that all actual maximizers are paid for c<1 when the suffix is fully read. Every uncovered row lies below the witness, so changing the scale to the paid maximum preserves the cap. The supplied list has to establish exhaustiveness. The binary searches and sampled cap assertions do not establish it.

## Paid reads

| Offset | Cap | High K rows | Distinct audited K rows | Tail rows | Raw K before fallback (B) | List and header (B) | V before fallback or at issue (B) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2⁻¹⁶ | 3,508 | 2,021 | 65 | 1,432,064 | 7,168 | 1,430,784 |
| 0 | 2⁻¹⁸ | 8,027 | 2,007 | 65 | 2,585,344 | 16,256 | 188,160 |
| 383 | 2⁻¹⁶ | 2,447 | 2,016 | 64 | 1,158,912 | 5,120 | 1,125,376 |
| 383 | 2⁻¹⁸ | 5,234 | 2,012 | 64 | 1,871,360 | 10,624 | 111,616 |

The separate value norm costs one 128-B record under the shared comparator. For 2⁻¹⁸ the total K bills are 2,601,600 and 1,881,984 B. The matched split K+V margins left for upstream supply are 968,448 and 1,522,176 B. The four issued levels are 42/41/32/40 and 32/37/33/47. The original independent word-enclosure review gives worst observed errors of 0.575064% and 0.592683% of original weighted RMS. [Original omission audit](../omission/audit.md)

The pre-fallback serving path accesses exactly two batches of K content, high IDs plus suffix and then distinct audited IDs. The V store takes prefix and tail views and decodes only the suffix and addressed sampled rows. Sorting and directed weights use retained arrays. The mark tree lazily materializes states on paths to retained leaves and can generate a sibling state for a visited node. No serving array is indexed or populated over the entire complement. The exact BF16 library has a fixed 65,536-entry codebook indexed by word value. The experiment driver itself materializes full NPZ K/V members, dense pivot and high-classification arrays, and the dense sealed V norm. The writer scans 16,646,144 and 16,744,448 B of sealed K plus the tail view. The ledger grants this writer and published norm.

Each fallback re-decodes the entire K and V inputs in the Python implementation. The recorded unique-address totals including the high-list record are 16,669,952 K and 16,662,784 V B at offset 0, and 16,765,952 K and 16,760,832 V B at offset 383, plus the separate norm. Those totals assume in-call operand reuse. Counting the pre-fallback operands again in the dense input yields decode volumes of 18,102,016 K and 18,093,568 V B at offset 0 and 17,924,864 K and 17,886,208 V B at offset 383, including the respective list records in K. The experiment records address-based transfer estimates and counts comparisons, with no deployed memory traffic or timing measurements.

## Confidence and boundary

Fix the inputs, exhaustive high set and valid cap before draws and before the original Li marks. Independent uniform ranks map to independent uniform complement rows with replacement. Each trial uses its own uniform clock, including duplicate row addresses. With exact weights the success probability is the total pre-audit complement mass divided by its size times the cap. The replay rounds the ideal clock down to a 32-bit grid and uses an upper weight endpoint, which can only add successes. A one-sided binomial upper endpoint is monotone in the count. The same dyadic endpoint and its immediate predecessor were independently checked in exact integer CDF arithmetic for all 16 head-by-policy-and-offset cases. The directed subtraction of the distinct newly retained rows' lower weights leaves a valid residual cap on the audit's good event.

Per fixed head, input and policy, union-bounding the ideal audit risk .0025, full-grid missed HT and count risk .0075, and retained-word risk .04 gives .05. Shared rows and clocks across heads require separate joint accounting. The claim covers adaptive original Li stops through the full-grid allocation. It gives unconditional probability over the ideal tapes, with a single deterministic Philox/BLAKE2b replay on the two native inputs. Favorable-outcome conditioning, selecting a cap after inspecting results, statistical high-list production, and simultaneous calls all require their own accounting. With an unsupported cap the trial success probability measures clipped mass. A hidden high row can spoil the certificate without appearing in the audit. [Original omission audit and hidden-row example](../omission/audit.md)

This settles addressability after the exhaustive grant for the two fixed tapes. The remaining question is whether native evidence can supply and certify the complete high list within the two measured margins while paying for failures.

## Frozen overflow witness

The original signed-cell witness independently reproduced. An identity bank and a +64 sealed key give a page rail of 2¹². The query coefficient for +2³³ at the code's scale is 2⁵², so the correct integer page product is 2⁶⁴ and NumPy int64 arithmetic wraps to zero. Width-2 block endpoints and midpoint products reach 2⁶⁶ and 2⁶⁷ and likewise wrap. The reported page and row caps become 5e−324, causing the pivot to choose suffix row 128 despite sealed rows 0 through 127 all having true score 2³⁹/√128. This applies to the frozen row-cell reader and does not enter the addressed high-grant audit. [Overflow replay](overflow-replay.json)

## Reproduction

Use worktree HEAD `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` with the pinned untracked helpers, assertion-enabled Python 3.12.10, NumPy 2.5.5, the already built MPFR helper in the original independent packet, and a fresh output directory. See [input hashes](inputs.sha256) and [result hashes](SHA256SUMS).

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Set PY, RAW (the authenticated archive), PACKET and OUT before running.
P="$PACKET/screen"
PPS="$PACKET/probabilistic"
WITNESS="$PACKET/review/row-cells"
REVIEW="$PACKET/review/complement"
ORACLE="$OUT/oracle"
rtk proxy mkdir -p "$ORACLE"
rtk proxy cp "$PACKET/review/omission/"*.py "$PACKET/review/omission/signed_weight.c" "$ORACLE/"
rtk proxy cc -O2 -I/opt/homebrew/include -L/opt/homebrew/lib -dynamiclib "$ORACLE/signed_weight.c" -lmpfr -lgmp -o "$ORACLE/weights.dylib"
rtk proxy "$PY" -B "$P/addressed_audit.py" "$PWD" "$RAW" "$PPS" "$OUT/producer-replay.json"
rtk proxy cmp "$OUT/producer-replay.json" "$P/addressed-audit.json"
rtk proxy "$PY" -B "$REVIEW/check_addressed.py" "$PWD" "$RAW" "$P" "$PPS" "$ORACLE" "$OUT/independent.json"
rtk proxy cmp "$OUT/independent.json" "$REVIEW/independent.json"
export K_BOUND_EXACT="$PWD/artifacts/kv-cache-reuse/rolling-pilots/bound-slack/exact"
rtk proxy "$PY" -B "$WITNESS/overflow_witness.py" "$PACKET/exact" > "$OUT/overflow-replay.json"
rtk proxy cmp "$OUT/overflow-replay.json" "$REVIEW/overflow-replay.json"
```

# ReKV microqueue decision benchmark

The fixed and live arms run the same one-warp CUDA kernel. They receive the same
already-computed guarded pressures, queue contents and eligibility. The fixed arm
copies a supplied slot. The live arm selects an eligible page. The output is one
32-bit word containing a page ID, a stop signal after a successful guard, or a
fallback request. A page proposal asks the reader for a joint exact K/V read.
The reader still runs its directed guard after processing a proposal.

| Addressed payload | Bytes per arm and decision |
|---|---:|
| 16 packed records, including padding | 128 |
| Six binary64 guarded pressures | 48 |
| Eligibility bitmap, fixed slot, rule and guard status | 4 |
| Total input | 180 |
| Output action | 4 |

Each record holds a little-endian uint16 page ID and six gain bytes. Code zero
means zero gain. Codes 1 through 255 decode as
`2**((code - 284)/16)`. Unused records have a sentinel ID and clear eligibility
bits. Both paths load the full packet into registers. The byte table counts
addressed payload and excludes CUDA launch arguments and memory transaction
granularity. Kernel timing uses a warm, repeated graph on one resident input.
Pressure calculation, queue construction, exact K/V loads, and directed
issuance occur outside the interval.

Highest-head ranking compares gain codes for the head with greatest pressure.
Aggregate ranking scores each eligible record by the sum of clipped gain over
positive deficit, with the reader's 0.001 saturation tie term. The denominator
floor is 1e-10. The kernel scores in binary32 and reevaluates contenders within
4e-6 of the lead in binary64. Equal scores take the earliest eligible slot.
Invalid pressure, malformed eligibility, an inconsistent guard, or an
exhausted queue requests fallback. A fixed slot outside eligibility likewise
requests fallback.

## Run

Generate synthetic controls with Python 3. For the receipt-derived controls,
set the three paths below to the four pinned public captures, the frozen
covariance reader, and the source checkout. The adapter uses NumPy and SciPy.
It verifies the capture and reader SHA-256 values before replay.

```bash
rtk proxy python3 -B make_controls.py synthetic.bin
rtk proxy python3 -B make_controls.py controls.bin --captures CAPTURES --reader ./frozen --repository PROJECT
rtk proxy /usr/local/cuda-13.0/bin/nvcc -std=c++17 -O3 --fmad=false -arch=sm_121 microqueue.cu -o microqueue
rtk proxy ./microqueue controls.bin 40 128 > decision-event.jsonl
```

The independent scalar oracle decodes the packet and ranks in binary64. Each
GPU arm must reproduce the corresponding action before and after timing.
The controls cover the two rankings, all 16 slots and six heads, partial
eligibility, exhausted and invalid inputs, clipping, stable ties, the deficit
floor, and a near-saturation ordering resolved by binary64 refinement.

The public adapter runs the original frozen layer-specific selector on the
four approved BF16 inputs using their recorded sealed split. It captures the
pressure, queue and eligibility after the shared live prefix, before opening
the selected next page. The timed fixed slot is the first eligible entry of the
frozen queue order. The CPU replay also ranks the same eligible records with
the frozen fixed micro reader's initial-only pressure forecast, updated for the
already-open pages. That forecast uses the same six-head normalization and
recenter rule. Each proposed next page is independently replayed from the same
snapshot against the directed CPU guard.

The two layer-0 captures needed no late microqueue decision. PG19 layer 27
provided four decisions and RULER layer 27 provided three. All seven
serialized live choices matched the frozen reader. Fixed and live selected
different pages in six cases. Each proposal charged 16,384 exact K/V bytes
in the untimed replay. The initial-only forecast gave the same page as live
in two cases. The table shows the final captured prefix for each input.

| Capture | Initial-only next page and max checked pressure | Live next page and max checked pressure |
|---|---:|---:|
| PG19 layer 27 | 449 at 0.05024808, fail | 595 at 0.04993218, pass |
| RULER layer 27 | 548 at 0.04966169, pass | 989 at 0.04952565, pass |

The table evaluates one next page at each shared prefix. The full set of
per-prefix guard results is in the JSON fixture manifest.

The archived event run verified all 25 fixtures, including all seven decoder decisions, both before and after timing. On six late states the live warp added 0.42–0.53 µs at paired p95 over copying the fixed choice. The final PG-19 state took 1.98 µs more. The event interval excludes the exact operand fetch and guard. [Event samples](decision-event.jsonl) · [Directed next-page checks](controls.json)

# Exact subpages with shared parent summaries

Each parent has 32 rows. Its key and value codebooks are shared by exact 8-, 16-, or 32-row reads. The child receives separate directed residual caps. Re-encoding takes the stored binary16 step and binary32 offset and the named original rows. This avoids a second exact read of its siblings to recover the proxy. The cold-transfer ledger rounds each raw span and header to 128-byte lines and charges the shared header again on a later cold action. Joined fixed orders can stop after any of their planned child reads.

On the 16 reused layer-27 groups, the best 32-row reader used 69.40% of losslessly packed dense bytes, including append and amortized prefill. The matching 16- and eight-row variants used 70.68% and 73.25%. Smaller reads saved some raw operands, but their header traffic and weaker child bounds cost more overall. [Development ledger](joined-L27.jsonl.gz)

## Conditioning on a paid sibling

For each operand, write its original-minus-proxy residual as R. The residual sum of the unopened half equals the parent residual sum minus the measured residual sum of the opened half. The parent cap and directed evaluation of the measured sum give a signed enclosure. Split the remaining proxy weights into a nonnegative represented constant and a centered residual. Multiply the measured subtraction by that constant and include it in the signed mass and numerator updates. The centered remainder still uses the child's row and operator caps. The reader chooses between the original and conditioned uncertainty by the upper bound `A + U B` using the global value-norm cap U. It can condition on the keys, values, or both. [Directed updates](conditional.py)

Packing the known value-vector sum as BF16 with an outward cast radius makes the retained record 384 bytes including signed mass data. The 16-row 7-bit key and 3-bit value reader saved seven child reads and 24,704 bytes after charging 41,472 bytes of these updates. A coarser layout saved eight child reads and 45,632 bytes after charging 54,912 bytes. The 32-row layout still had the smallest total bill. Four independent dense-reference checks agreed with the directed guard. [Packed replay](conditional-compact-L27.jsonl.gz) · [Reference checks](conditional-audit.jsonl)

## Reproduce

Use the pinned expanded captures described in the [main reproduction guide](../../README.md).

```sh
src=artifacts/rekv-solve/directional/subpages
indices=8,12,24,28,40,44,56,60,72,76,88,92,104,108,120,124
rtk proxy python3 -B "$src/replay.py" "$expanded" --join --indices "$indices"
rtk proxy python3 -B "$src/replay.py" "$expanded" --join --rows 16 --sibling \
  --packed-state --indices "$indices"
rtk proxy python3 -B "$src/replay.py" "$expanded" --join --rows 16 --formats 83 \
  --audit --sibling --packed-state --indices 24,56,72,104
```

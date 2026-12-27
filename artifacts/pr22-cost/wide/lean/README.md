# Exact wide-digit dot products

For an activation row at inner width `8192 < k ≤ 18944`, the proposed guard tries a wider split after the ordinary split fails. Lean checks its integer arithmetic for a single weight row paired with a single activation row. [Control specification](../width-test.md) and [reducer](../../products.cpp)

Both rows use signed truncation toward zero, with `z = high × 2^shift + low`. Each row has its own shift, shared across all coordinates. The weight shift is at most 19 and its two digits have magnitudes below `2^19`. The activation search takes the first shift from 0 through 26 at which every high and low digit has magnitude below `2^26` and each digit vector satisfies `Σ |digit| × (2^19 − 1) < 2^53`. The sum runs over the entire row.

For a fixed digit pairing, the sum of the absolute products is at most the activation digit sum times the largest permitted weight digit. Any selection of coordinate occurrences has a signed sum whose magnitude is bounded by that same quantity. This covers individual products, every subtree sum and the final dot, even when the four pairings use different reduction orders.

| Checked claim | Declarations in `WideDigits` |
| --- | --- |
| A returned shift passes both guards. A failed search exhausted all 27 candidates. Every ordinary 19-bit cut passes at the specified widths. | [`firstShift_sound`, `firstShift_none`, `standardShift_accepted`](WideDigits/Split.lean) |
| Every partial signed digit dot has magnitude below `2^53`. Each complete tree using the row’s paired coordinates once returns the exact digit dot. | [`digitPartial_lt`, `digitTree_exact`](WideDigits/Split.lean) |
| With `a = 2^weightShift` and `b = 2^activationShift`, the reducer computes `(HH × a + LH) × b + HL × a + LL`. This equals the original integer dot for four conforming trees. | [`reconstruct`, `checkedDot_exact`](WideDigits.lean) |
| Every intermediate in that reconstruction has magnitude below `2^127`. At `k < 2^15`, source magnitudes below `2^38` and `2^52` bound the true dot strictly below `2^105`. The digit and shift checks imply both source widths. | [`checkedMixSteps_lt`, `originalDot_lt`, `checkedOriginalDot_lt`](WideDigits.lean) |

The numerical premise requires multiplication and addition to return the exact integer whenever the operands and result have magnitude below `2^53`. This covers correctly rounded binary64 arithmetic on the integer digits and sufficiently wide integer arithmetic. A correctly rounded fused multiply-add has the same value here because its exact product and completed sum are both representable. The proof assumes the kernel uses the intended coordinate pairs and ordinary dot operations. Applying it to a binary also requires checking the source lift, native admission decisions, kernel conformance and subsequent alignment. [Local operation hypotheses](WideDigits/Reduction.lean) and [arithmetic scope](../../products.md)

## Shared replay

Each JSON fixture gives a width, a weight shift, the expected first activation shift and runs of `{count, weight, activation}` in integer units. Expand the runs in order and pad both rows with zeros to the stated width. All five fixtures use 18,944 coordinates and representable BF16 sources with unit exponent zero. Python independently uses signed magnitudes and integer division, keeps the rows compressed and compares every passing shift, both digit sums, all four digit dots, the six reconstruction steps and the direct integer result. Rejected rows report diagnostics at shift 26. [Inputs](fixtures.json), [Lean replay](Replay.lean) and [Python comparison](verify.py)

The signed outlier has a 40-bit activation and two large products that cancel. Its first passing shift is 14, all four digit dots are nonzero, and the exact dot is `−1147545288576`. The ordinary 19-bit split represents at most 38 source bits. In the high-digit boundary pair the source magnitude `2^51` forces shift 26. The last passing high-digit sum is `17179901952`. One more high-digit unit rejects the row. The fourth case exceeds the low-digit budget alone.

The first fixture has zero decoded dot under both quantizers. A squared loss alone would hide an accidental sign flip. The fifth changes one activation from 17,792 to 100,352. The true dot is `−1191845003136` and both integer code dots are `−14`. The [native test](../test_shared.py) checks the distinction with the same signed rows on both reduction routes.

## Verify this edition

With the pinned Lean 4.36.0 toolchain and Python 3 on `PATH`, run from this directory

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The verifier builds a fresh temporary copy using only Lean’s bundled library, treats warnings as errors, prints the audited axioms and compares the shared fixtures. The audited declarations use a subset of `propext`, `Classical.choice` and `Quot.sound`. [The first edition](https://github.com/robbiemu/sufficient-work/tree/c6a5fd6e83bef7440e06d8b3694dd1856211c635/artifacts/pr22-cost/wide/lean) used four fixtures. The sign-sensitive addition leaves the Lean statements and proofs unchanged. The file digests identify the checked edition. [Audit](Audit.lean), [verification transcript](verified.txt) and [manifest](SHA256SUMS)

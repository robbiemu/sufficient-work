# Separate root checks for the final integration

These two checks were written by the coordinating agent after the independent
integration reviewer identified the witnesses. They use separate arithmetic
and read the original inputs. They supplement the fresh review, not replace it.

## Original native output under the two accuracy requests

At layer 27, head 1 and zero-based position 16,580, the whole-prefix full-K
reader's ordinary request retains 70 of 16,581 rows. Directly enclosing the
original BF16 softmax and comparing the emitted FP32 words gives ordinary
omitted fraction between 0.02422757445644998647 and
0.02422757445644998648. The actual error divided by original weighted value
RMS lies between 0.06393275398856474307 and 0.06393275398856474308.
The separate RMS request retains 655 rows and has corresponding error between
0.01922263026095550491 and 0.01922263026095550492. All original dots are distinct.
These results distinguish the contracts; neither is a failed certificate.

The script decodes BF16 significands and exponents into Python integers. Every
dot and squared value norm is exact. It bounds square roots and exponentials
with adjacent representable 90-digit Decimal values, then uses directed
rounding for all sums, products and ratios. Actual FP32 outputs are decoded
exactly from the receipt. Signed interval endpoints and denominator bounds
are maintained throughout. No arithmetic from either the author or independent
review implementation is imported. NumPy only loads the original word arrays.

## Opposite queries on one growing key history

The separate integer calculation in `orientation.py` verifies the stated
candidate-output obstruction for opposite queries on the same rational keys.
At 65,536 rows the positive query's complete-grid expected union is below
1.000062, while the negative query's first-level 1/40 expected missed-HT
allowance forces more than 96.02% of the identifiers to be returned in
expectation. Its proof uses rational bounds and downward dyadic summation.

## Reproduce

Run from the repository root with Python assertions enabled. The orientation
check uses only the standard library; the native check also needs NumPy.

```sh
set -o pipefail
root_checks=artifacts/kv-cache-reuse/li-k-search/review/root-integration
python3 -B "$root_checks/orientation.py" | diff -u "$root_checks/orientation.json" -
python3 -B "$root_checks/native_contracts.py" | diff -u "$root_checks/native_contracts.json" -
```

The native receipt pins the three source files. The final integration review
and deposit manifest pin these scripts and their receipts.

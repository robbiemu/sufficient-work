# Separate checks of material native-review findings

The root independently reconstructed the full-key/selective-value comparator after the fresh reviewer reported that it reversed several apparent native wins. `all_keys_check.py` imports neither the author nor the independent review implementation. It decodes the source BF16 words on exact integer grids, encloses every exponential floor with 110-digit directed Decimal endpoints, finds upward norm codes by binary search over their exact squared alphabet, and executes the value-aware gate from its equations. All integer-dot overflow limits are checked.

At 16,385 rows, layer 0 selects 4,141 distinct value rows and costs 5,287,552 bytes; layer 27 selects 254 and costs 4,292,480 bytes. This includes all 4,194,560 original key bytes, the whole 32,896-byte norm wire, and the retained original values. These exactly match the independent review's corresponding static controls. The frozen causal control uses a separately specified pool-only norm convention, so its total differs by 384 bytes at these lengths. [Standalone reconstruction](all_keys_check.py) · [Receipt](all-keys.json)

Root also reproduced the review's historical static overflow with all-zero pooled keys and a nonzero tail lattice, at all three code widths. The subject's two value-gate boundary fixtures both require and successfully use the corrected full-row fallback: all values zero, and a positive-value row whose true weight is below the smallest 53-bit atom. These executions import the exact frozen subject and check the reported failure and repair; they are separate reproductions, not a second independent implementation. [Boundary replay](boundaries.py) · [Receipt](boundaries.json)

Run from the repository root with NumPy and assertions enabled:

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/review/root-controls
OPENBLAS_NUM_THREADS=1 python3 -B "$P/all_keys_check.py" --output /tmp/root-all-keys.json
diff -u "$P/all-keys.json" /tmp/root-all-keys.json
OPENBLAS_NUM_THREADS=1 python3 -B "$P/boundaries.py" | diff -u "$P/boundaries.json" -
~~~

The complete independent native review, detached packet/line implementations and their exact scope are in the [review packet](../local-envelope/review.md). These two checks verify material objections separately; they do not establish a native speed or p95 result.

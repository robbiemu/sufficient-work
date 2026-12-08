# Independent audit of the seal-127 gate

The audit enumerates the finite hash and weighted representative on a two-coordinate rational fixture, including an empty bucket. It obtains a mean of 2803/27720 and an exact second moment of 8609636586457/367104736845000. On prepared native operands, it reconstructs the 64 published boxes, uses an independent high-precision kernel calculation to check the paid moments and ranges, and decodes all 1,920 addressed bucket records. The original split inputs fix the pre-value remainder at 1,353,088 B, enough for at most 3,132 head-zero tables on the declared layout. [Independent executable](review.py) · [Receipt](replay.json)

The head-zero paid product certificate needs 152,739 tables even with zero observations. Its minimum record reads alone cost 61,195,776 B including lookup and summary traffic. The paid second-moment certificate needs 1,018,580,225 tables in that same zero-observation case. The audit verifies the failure for the purchased bounds and fixed full-record format. The dense diagnostics remain an invitation to find a tighter paid bound. A future issuing reader must commit to its bound before the certification draws or allocate error across tests. [Scope and ledger](../NOTE.md)

First run the [production recipe](../NOTE.md#reproduction) into OUT to build the authenticated operands, wire files and receipt. Set REVIEW to this directory. Use the same runtime and environment.

~~~sh
rtk proxy "$PY" -B "$REVIEW/review.py" "$OUT" "$REPO" > "$OUT/review.json"
rtk proxy cmp "$REVIEW/replay.json" "$OUT/review.json"
~~~

The subject uses evidence revision f9fbacdc0b0b5efdc3e5e2bb9d78c97e06682327. The candidate source and receipt SHA-256 pins are 2b8f55261caf027cbe20593d68cbca3038fab4b8b73d5dfe8eb6679a6cef109b for prepare.py, 0040f4f08dab1c6cae707af9349590c8cc9258388240054a044de978ac31d72b for gate.py and 4d1b0ec94aafc6f2b2895c72e8b44b446e7297fe7fa4ba77eb6f3bb6a7da1a21 for receipt.json. Capture authentication comes from the existing positive packet.

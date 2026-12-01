# Signed mass bounds from K

This note preserves the part of *Exact grouped-query replay of four page certificates* used by T2. The source K record is `95597033-830e-4af1-9dc5-eb72637974e4` with SHA-256 `fe6f52d396e79b8ce19b9197e65f3889a36ea547dc6fa4a8c5a3721ba2e59e52`.

With a positive softmax denominator, testing whether a weighted average exceeds a fixed threshold is equivalent to testing the sign of its threshold-shifted numerator. For an unopened block with mass in an interval and shifted coefficients in an interval, the endpoints of the product give its contribution bounds. Summing the signed contributions before comparing to zero retains cancellation between blocks. The bounds are sharp for intervals that each block can attain independently.

The K replay uses 64 pages, 32 positions per page, and six score vectors with logits that are integer multiples of log 2. It checks bounds against exact rational attention and charges metadata by page. [Exact K replay](../scripts/replay_kv_page_bounds.py)

The T2 score includes a known feature inner product and a label-dependent coefficient. Both enter the shifted coefficient before summing block contributions. The vocabulary experiment charges block metadata, inspected rows, and fallback against a shared dense softmax.

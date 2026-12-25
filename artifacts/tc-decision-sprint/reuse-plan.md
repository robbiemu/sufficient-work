# Two successive requests for the same candidates

Frozen 2026-12-23 19:10 UTC. This follows the ranked zero-threshold experiments. Candidate sets, first requests and earlier threshold studies have been seen. Both second requests are distinct from the shifted-by-one sign controls. Treat the test as a reuse demonstration on fixed panels, not a new held-out corpus.

Use both public Qwen panels. Take the two stored Q4 panels in order of offsets 0 and 48 from the parent-strided shared-pivot experiment. The actual indices are (0,12,24,36) and (4,16,28,40). Use zero and the archived .90 binary32 word per query. Share products across both thresholds.

Compare four complete calculations with the same 16-lane FP32 candidate kernel, FP64 validation products and wide repairs. The first three process each query panel separately in sequence. The last can see both at once.

1. Recompute candidates for each request.
2. On the first request retain 512 off-label candidate entries with IDs, shifted maximum and partition, off-label mass, guard, and a single maximum and sum for the tail. On the next request probe the union of labels and the 512 largest off-label validation entries per query. Use the signed overlap interval. Recompute whole ambiguous rows in guarded FP32, then use the same FP64 and exact repairs.
3. Keep all off-label candidate probabilities, their sum and the guard from the first request. Reuse them directly on the next.
4. If both requests are known, concatenate and answer them in one guarded dense call. This is an offline control.

One warm-up, three complete measured returns in rotating order per treatment, one numerical worker on Spark. Include the maximum weight norm once per treatment, every validation scan, both returns and all repair. Record time with and without bookkeeping. Exclude input pinning and validation from the arithmetic timer but report validation separately. Require every final flag to match guarded FP64 on the same inputs and both thresholds. Freeze k=512 and the same single tail block used for the ablation. Do not substitute an unguarded answer on failure.

The candidate cache is constructed using only the first request's ordinary candidate pass. No offline candidate scans are free. Count all touched head rows and actual retained array payload. The peak control was chosen because much of the prior improvement survived with this simpler upper bound. Check the single-request overhead as well as the two-request totals. No assumption of a speedup.

Source replay_tc_t2_reuse.py at SHA-256 0edcb0803cb5a6367827d8ec6a660d50b8de6a04a2c35a30653cd4b318a6aa75, guarded reference b96acacd65373181b2a962a0840da715d950bf98f8c1ecf87d561f7c396b33c3, ranked arithmetic e74324276c6ba8cdce44c103f84c7f3d5fb1e95877c337382ec0eb2d0d06eb70.

Before any wide two-request run, 19:12 UTC. The staged metadata records the trace filename in the setup row. The reader now checks that field and verifies both sets of thresholds against the precision archive, tests both domains in the small self-test, and records the initial accept and reject counts per query and cutoff. Replay SHA-256 554935467dd9a729dddd1c683f362b10647c779ac5ad79325b497d907e0acfed. The four treatments, requests, caps and cost rule are unchanged.

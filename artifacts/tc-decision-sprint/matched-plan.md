# Matched comparison on two new layers

Frozen 2026-12-23 19:01 UTC, after the ten earlier banks. The earlier results suggest that verifying all sample-space keys may take less time than either retaining a prefix or verifying an entire triangular table. The C++ unchecked sample-space update may itself account for much of that difference. Test both hypotheses on inputs previously unused in this sprint. Preserve a failed run and its layer.

- Use zero-based attention output layers 1 and 22 on both original splits. As before, recapture layer 12 to check activation and weight transport. Use the original Qwen checkpoint, documents, position selection, first 16 weight rows, scale, order, damping and tie policy. Capture with the original script changing only the layer list to [12, 1, 22].
- Certify the full bank independently by the integer audit. Failure to certify is a result. Do not replace a layer. For time measurements, require the unblocked full-Gram bank to hash to this exact bank. Check all returns and prefixes. Snapshot and check the packed prefixes even if overwritten. Stop a checked continuation if it would need more than 1,000,000 estimated exact work units. Never count an incomplete output as a success.
- Interleave nine methods. Include unblocked feature, blocked feature, blocked sample, FD16, adjacent, direct two-form at 115, unchecked sample moments, checked sample moments after the direct first code, and checked sample moments after the 230-column integer packet. Use the same block size 128, verifier block 32 and 27 fraction bits. Use one numerical worker on Spark. After one warm-up, rotate through all nine starting positions, giving nine timings per method per input. Compare the medians of per-bank total times and preserve all samples. Include preparation and fallback, exclude resident conversion, file access, logging and comparison checks. Keep the integer audit cost separate.
- The two checked moment paths have a written arithmetic contract. All other paths are controls, with exact agreement on these inputs to be tested. Compare the two prefix caps with FD16 at the same retained-state ceiling. State the additional suffix key storage, activation reads and full versus partial recomputation. Report when a shorter prefix wins in total time or controls are faster.

| Source | SHA-256 |
| --- | --- |
| capture script with changed layer list | 4323b380daf62729d2ac2343dd25124fd2d89d75442e0a755f68f18acd36b334 |
| audit_tc_c2_directional.py | f12f027a01a51b3dc16e7b8d454aeded1e679ef0baa9c7affdc5ee4f17f3515a |
| replay_tc_c2_matched.py | dfb7df4d03fb3573d740a36f9fd127c91f797c7d5eb94f287428cfa9cfb47294 |
| replay_tc_c2_directional.py | f3c9e37e1ff205e26532e609e5e6b2a0f857bcb71d4761ad1af0e7a87cdf75bf |
| replay_tc_c2_moments.py | 9acdc8bfad6a3f74444d1758108a11fdb3e97d0fe276ac23cd072fdaa75a9f36 |
| tc_moments.cpp | 9799a8d80eac1cd0eb6eb4ad6b7ba9b777eaaac14e13d20e83d83b9a340ce781 |
| tc_prefix.cpp | 81f65ac262b8a69208038430ca48db361a7cc29b6d1d0fb5e7bc7f44cc011e48 |

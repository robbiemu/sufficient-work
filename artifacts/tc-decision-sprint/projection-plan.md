# Projecting verified keys during the first weight batch

2026-12-23 19:37 UTC. The [earlier matched results](../../drafts/tc-moment-suffix.md) showed a continuation saving of about 4 ms after a 12.5 ms construction cost. Can we cut that cost by deriving the packet during a necessary first solve and use it for later weights? This follow-up reuses the previously captured activations at layers 1 and 22 on both original inputs. It changes the weight rows. The first 16 were examined earlier. Rows 16 through 79 were not used for those measurements. This is a reuse study on fixed inputs, not a new layer holdout.

Use five successive batches of 16 distinct indexed weight rows, in their original order starting at row zero. Charge the total through every return. Use the original grid, order and damping, one worker, CPU, blocked sample proposals at 128, reverse verification at 32 and 27 fractional bits. Each panel receives one warm-up then six cyclically rotated complete timings per method. Report setup, timings by batch, sums before medians, retained state, reads, prefix lengths, unresolved cases, suffix work and total. Also compare the offline case when the entire bank is known. Pin input hashes to the prior capture. Audit all 80 rows by the independent integer residual check and compare the unblocked dense bank and all measured returns to that digest. Check all packet prefixes, even overwritten slots, against the exact bank. Keep any failures. Use the same 1,000,000-unit cap on exact work with no unverified answer if it exceeds the cap.

All methods may keep the head dimensions and the scalar damping from a common charged energy pass. On the first online request solve all keys after the first code, check them, and return all codes using the checked forward sweep. When keeping derived data, charge all writing and any conversion before the next call. Assume unchanged activations, damping and order. Do not include any other weight row's data or codes in the reusable state.

| Method | Retained after first return |
| --- | --- |
| Fresh | No keys. Recompute and recheck for each call. |
| First FP64 keys | As many leading checked keys, errors and norm bounds as fit the FD16 envelope. |
| First FP32 keys | The same budget with binary32 keys and explicit extra conversion error. |
| Projection | Through column 230 including the direct first code. Form one packed packet from the already checked sample keys. Recompute the remaining suffix from the first inconclusive code. |
| Full | All checked sample keys and their bounds, with no FD16 limit. |
| Joint | One full 80-row call with no inter-request cache. |

Allow the 107,536-byte budget to cover payload, a 16-byte descriptor for nonempty caches, the damping and any propagated error bound. For a packet this includes its existing header. Allow 53 FP64 keys or 106 FP32 keys, with two binary64 bounds per key. The prefix and keys are alternative representations. Partial key use still needs activation access throughout, unlike packet readout. For an inconclusive compressed key, allow a fresh checked suffix retry before exact fallback, charging all work. Charge all methods from resident arrays through their final code returns. Separately price reference generation and comparisons.

Before timing, 19:43 UTC. The [self-test](c-projection-test.json) passed the same small controls on Spark and the coordination host. The ordered manifest of 15 staged file hashes matched SHA-256 fe5ad3aa8c738a4e6ec1188a661c0cf5b4bc97419a70fcd124e9d90daa8f0f34 on both hosts. The self-test records every source and binary hash. Capture, prior integer audit and all four NPZ digests matched the frozen [matched comparison](matched-plan.md). Source changes for the split verifier and the empty-prefix regression are reversible in [source deltas](source-deltas.json).

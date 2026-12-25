# Evaluation plan

The base is `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. This is an exploratory comparison. The existing layer 12 results and the archived BF16 witnesses were known before choosing these checks.

## T

Use one frozen linear head at a time. The score is the inner product of the two single-position cross-entropy gradients of the trainable head. Use the exact feature inner product and the same represented cutoff on every path. Test the cold sign screen at zero. Test head-product precision separately at zero and nonzero cutoffs with exact ties and neighbors. The signs and false decisions from the earlier device audit motivate the controls. They do not pin the arithmetic of a different capture or backend.

Count exact candidate scores and full head rows separately. Charge validation setup, candidate tests, any rereads and repair. Compare to the direct factorized contraction. For a shared query panel, one unresolved pair suffices to charge a full candidate row. The main T criterion asks about exact evaluations saved. Time is a separate measured outcome.

## C

Use natural order, the first 16 output weight rows, scale each row by its maximum absolute weight divided by 3 (unit scale for zero), seven codes −3 through 3, nearest with even ties, and damping equal to the sum of squared activations divided by 50 times the number of columns (denominator 50d). Reuse the direct first code and strict interior tests thereafter. For any incomplete rows, restart from the shortest prefix. Compare every prefix and every final code to the full feature-space reference.

Start with the small exact witnesses, including matching retained statistics. For replay, compare single FD width 16, the adjacent table, and directional summaries with K=16 and fixed budgets. Start with 16 and 64 iterations of independent conjugate gradients on the tail, also compare a direct solve to isolate the cost of precision. Measure the complete route including summary construction, readout and shared fallback. Keep the blocked feature and sample solvers in the comparison. Report retained state separately from construction workspace. Charge damping and weight scaling identically. Include both equal retained-space envelopes and actual used bytes.

Use the pinned layer 12 original prose and code calibration traces for development. If a method extends the shortest prefix, freeze the settings before running other layers. The public WikiText and CPython panels at layer 12 are different inputs, not held-out layers. Reserve zero-based attention output layers 4 and 20 of the same checkpoint for layer holdout, reusing the original document and position rules. Treat any later tuning separately. Use CPU on Spark, one numerical worker, a warm-up and at least three timed returns per matched case. Do not extrapolate to GPU latency.

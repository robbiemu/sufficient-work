# Completing a packed C2 prefix with checked suffix decisions

The [complete replay](../scripts/replay_tc_c2_complete.py) verifies fresh coefficients for the unfinished suffix and calls a rational solver for any remaining abstentions. Under the [binary64 verifier assumptions](tc-fast-prefix.md), each returned bank agrees with exact fixed-order rounding. This is a conditional implementation argument. The [Lean proof](../lean/DecisionCertificates/Prefix/Proof.lean) covers the decision logic given an enclosure. Neither the C++ operations nor the rational solver have been verified in Lean.

The [earlier replay](../scripts/replay_tc_c2_fast.py) used the same initial packet but completed its rows with FP64 solves. A separate integer audit established agreement on particular inputs. The distinction matters even for one activation row.

## An exact tie after one frozen code

Take $X=(3,1,0)$ and raw weights $(1,19/16,24)$ or $(1,-13/16,12)$. Use the [fixed C2 rule](../artifacts/tc-decision-sprint/plan.md), with rowwise scale equal to the peak absolute weight divided by three, unit scale on a zero row, and $\lambda=\|X\|_F^2/(50d)=1/15$. In grid units the first two weights are $(1/8,19/128)$ and $(1/4,-13/64)$. The direct first code is zero for both. At the second step the multiplier of the frozen residual is $-3/(1+\lambda)=-45/16$. The two scalars are

$$
19/128+45/128=1/2,\qquad -13/64+45/64=1/2 .
$$

Both rows round to $(0,0,3)$ by nearest-even ties and clipping to $[-3,3]$. With cap $K=2$, strict clearance fails on the second coordinate both before and after repair. The exact solver resolves it. On the local self-test the old FP64 restart gave $(0,1,3)$ for both rows. The replay records this observation without requiring the same error on another platform. The [two-column control](../scripts/check_tc_c2_boundaries.py) with $X=(3,1)$ and raw weights $(169,180)$ similarly gives a second scalar of $5/2$ and codes $(3,2)$.

## Why a second packet is sufficient when its tests pass

Use zero-based indices. Keep the original damping, row scales and natural order throughout. For a fixed step $j$, write $F=X_{:,{<j}}$, $T=X_{:,{\ge j}}$, and $f_i=q_i-w_i$ for earlier grid residuals. The [normal equations](tc-rounding-audit.md) give the scalar $w_j+g_j^\top f$ with

$$
g_j=-F^\top(\lambda I+TT^\top)^{-1}x_j .
$$

The [verifier](../scripts/tc_prefix.cpp) uses a full $X$ and a block of proposed keys. In a block starting at $s$, trial column $j-s$ corresponds to global column $j$. For this trial $y$, the first product computes all of $z=\mathrm{fl}(X^\top y)$. Packing consumes the first $j$ entries and sets those entries to zero before the second product. Thus each retained record uses the same predecessor set, tail, damping and error bound as a single full-width verification. Column zero has no record. The record for $j\ge1$ starts at byte $16+2j(j-1)+8(j-1)$. Only complete representable records survive.

The [coefficient bound and integer reader](tc-fast-prefix.md) give $\|t-2^{27}g_j\|_2\le e$ and hence a radius $e\|f\|_2/2^{27}$ around $w_j+t^\top f/2^{27}$. The integer test requires the radius to be strictly smaller than the distance to every finite cell boundary. On success the reference scalar rounds to the center code. To express a passing test as a rational [Lean band](../lean/DecisionCertificates/Prefix/Challenge.lean), use radius $(\mu^2+\rho^2)/(2\mu)$ for distance $\mu>\rho$ and squared radius $\rho^2$. This rational lies in $[\rho,\mu)$ by $(\mu-\rho)^2\ge0$. A cap or failed test can be represented by the abstaining band $(1/2,0)$. Induction from exact direct rounding therefore certifies every accepted prefix.

Let $p$ be the shortest first-pass length. If $p<d$, the [blocked sample solver](../scripts/replay_tc_c2_sample_space.py) proposes keys on columns $p$ through $d-1$ with the original damping and block width 128. Copy the records through $p-1$ and check the new trials against the full matrix. Read the combined packet from the beginning for **all** rows, including any previously complete rows. This repeats the same successful first $p$ decisions. A row can lose later successes if a new bound is wider. The induction applies afresh to the combined packet, regardless of how $p$ was chosen.

For any rows still incomplete, take the new shortest length $c\ge p$. The [rational restart](../scripts/check_tc_c2_boundaries.py) decodes the original binary32 inputs, reconstructs the original grid and damping exactly, and retains completed rows. Each [remaining step](../scripts/exact_tc_c2_directional.py) solves $(\lambda I+TT^\top)u=Ff$ in rational arithmetic and rounds $w_j-x_j^\top u$. Positive damping makes the system nonsingular. The same conditional scalar identity now extends the common prefix to the full exact bank, including arbitrary ties.

This requires trusted in-process packets, identical original and widened inputs, little-endian layout, the dimension and range checks, and the strict arithmetic model in the verifier note. The untrusted trials may depend on a numerical library. An out-of-range trial, failed factorization, unsupported input or exhausted repair budget stops the run without a bank. A coefficient or radius that cannot be stored shortens the packet. Overflow of the bounded reader's admissible range causes a complete retry with Python integers. No audited answer is used to choose a code.

## What is charged

The $K=1$ control stores just the header and directly rounds the first code. Both methods pay the same common preparation and use the same checked repair. Time runs from resident widened inputs before preparation through the full int8 bank. It includes proposals, verification, packet copies, both readouts, native retries and any exact recovery. Compilation, input validation and widening, the separate integer audit, receipt generation, hashing and warm-up comparisons lie outside the timer. Each trace gets one warm-up and three measured returns per method in alternating order. Every return must match the pinned integer audit digest, both prefixes must agree with the final bank and all receipts must remain stable. During warm-up the unbounded reader also replays each packet.

The first packet alone counts as retained state. The second packet, full-sized mutable packing buffer, verifier workspaces, trial factors, both sets of prefix results and resident inputs cost extra. Workspace fields are examples of individual allocations. For $h=d-p>0$, repair adds $2ndh$ dot terms, two verifier matrices totaling $8h(n+d)$ bytes, and up to $3d+h$ activation columns for verification plus $h$ for the trial. The first pass, when $K>1$, uses $2ndK$ dot terms and up to $2d+3d+K-1$ columns beyond the common energy pass. Operand counts use the [logical convention](tc-directional-prefix.md) and do not estimate DRAM traffic.

The following counts assume $n=248,d=896,m=16$, $p=K$, full second-pass coverage, native readout and no truncation. They follow from the packet layout and loops, independently of timing.

| Quantity | Direct first | $K=230$ |
| --- | ---: | ---: |
| Retained bytes | 16 | 107,188 |
| Temporary combined packet bytes | 1,611,016 | 1,611,016 |
| Initial readout bytes including repeated records | 16 | 1,714,768 |
| Second readout bytes including repeated records | 25,776,016 | 25,776,016 |
| Packet reads including join and serialization | 27,387,064 | 29,316,176 |
| Activation operand upper bound in bytes | 10,662,016 | 19,096,000 |
| Verifier dot terms | 397,752,320 | 398,196,736 |

The join reads the first header and copies the surviving records. Serialization counts a read when freezing each mutable packet into bytes. The combined packet exceeds the FD16 cap of 107,536 bytes and is charged only during repair. Even if the initial screen reaches its cap, the two passes together verify at least as many dot terms as checking all columns once for $K>1$. This limits the case for savings on a single bank.

If $b$ rows need rational completion over $a=d-c$ steps, charge another full binary32 input conversion, $ba$ sample-space solves and $bn^2a(a+1)/2$ terms in rebuilding the systems. Exact work grows as $O(ba n^2(n+a))$ arithmetic operations beyond conversion and prefix reconstruction, with potentially large rational operands. The optional limit checks $ba n^2(n+a)$ before these solves. The proxy gives no bit-cost or time bound.

## Replay

Use a new scratch directory and a single numerical worker. The guarded trace command permits no large rational solve. A failed run must be reported as unresolved.

~~~sh
g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  scripts/tc_prefix.cpp -o "$SCRATCH/tc_prefix.so"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B scripts/replay_tc_c2_complete.py --lib "$SCRATCH/tc_prefix.so" --self-test
python3 -B scripts/replay_tc_c2_complete.py --lib "$SCRATCH/tc_prefix.so" \
  --k 230 --repeats 3 --max-exact-work 1000000 \
  --audit artifacts/tc-decision-sprint/c-dev-audit.jsonl \
  --trace "$DEV/calibration_in_p0.npz" "$DEV/calibration_shift_p0.npz"
~~~

The synthetic checks compare 990 codes with [rational feature-space solves](../scripts/exact_tc_c2_schur.py), exercise 30 rational sample-space steps, and match 114 split packets byte-for-byte against verification with identical unsplit trials. They include clipping, a zero row, mixed failure positions, native integer retry, invalid trials and truncation at an unrepresentable coefficient. The random cases use seed 739.

For [C2a](../investigation/e43f7303-397c-41ae-b761-b8ff66e7d86e.md), the already inspected panels at layers 4, 8, 16 and 20 are reuse evidence for this extension. Match their input hashes to the respective [4/20](../artifacts/tc-decision-sprint/c-holdout-audit.jsonl) and [8/16](../artifacts/tc-decision-sprint/c-fresh-audit.jsonl) audits. The next cost question is whether a streaming verifier can consume the certified residuals once and dispense with the second full packet and repeated prefix scans.

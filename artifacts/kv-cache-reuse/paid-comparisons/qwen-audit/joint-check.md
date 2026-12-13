# Independent check of the Qwen stopping tests

**Reproduced.** I checked result `d0b51386-3efa-4b87-8217-0880c3ebc674` against K4f, revision `fad9d0fd-f110-4a9d-80b4-366b05eeb7b3`. The result has SHA-256 `0cbbf955eead03f89e96bc3581a1cbcfc7185b0b7d657488d06d1dc2bda74aa0`. All nine files matched manifest SHA-256 `64729b34f66a0262914f534e9a0385cae60235f89697893b8770d19cfff34ebc`. The reproduction command for `joint_tests.py` reproduced `joint.json` byte for byte.

Run [joint-check.py](joint-check.py) from the repository root with `python3 -B` and NumPy. My independent check used CPython 3.12.10 and NumPy 2.5.5. It verified the archived input hashes, recovered each ticket floor from exact BF16 dot products and outward Decimal intervals, and checked all 245,760 emitted FP32 words against exact rounding midpoints. It bounded the Euclidean residual using the largest original value norm and the uncertainty in the ticket sum. All 960 two-head decisions met their requested threshold.

I reproduced each layer subtotal and the following counts over 96 calls per request. A call fails a test if either head fails it.

| Reader | Mass request failing RMS | RMS request failing mass | RMS stops clearing both mass gates |
| --- | ---: | ---: | ---: |
| Eight-bit cap | 5 | 3 | 76 |
| Four-bit quadratic | 0 | 0 | 80 |
| Each full-key layout | 8 | 21 | 75 |
| Earlier layer choices | 0 | 14 | 76 |

## Which weight bound is available?

I traced the selective readers through `screen.cold` and `final_prefix`, and the full-key controls through `issue_full`. Each has a retained-weight floor $A$ and an omitted-weight upper bound $U$ before dense observation. I checked each head at its own stop. For the selective methods I added the upper weights of purchased but unretained keys to the recorded bound on still-unknown keys. I checked that bound against the original words. For full K I summed all omitted upper weights directly.

At layer 0, position 16,448, quadratic RMS head 1 retained 304 of the 3,472 keys already read. Using the still-unknown keys alone gives 2.452799% for the bound. Applying that figure to all omitted rows would issue an unjustified certificate. Adding the 3,168 visited keys left out raises $U/(A+U)$ to 2.518066%, so $39U\le A$ fails. The original words put actual omitted mass below 0.104%. Across the panel, this gate leaves 19 heads in 16 quadratic calls undecided even though all quadratic outputs met both numerical targets.

This supports K4f’s distinction between requests on one dense continuation. I checked the cap’s lower lifetime totals against the existing ledger. I did not regenerate the model, rebuild the index or reprice the writers. No joint reader or fallback was run or priced. The evidence leaves K4f open and measures omission outside the retained set, a different quantity from K3’s unopened-region mass.

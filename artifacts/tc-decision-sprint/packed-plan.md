# Separate held-out check for the integer prefix

Frozen 2026-12-23 18:05 UTC after the layer 12 packed runs. Layers 4 and 20 have already been inspected for the floating comparison. Reserve untouched zero-based attention output layers **8 and 16** for the packed method. Generate inputs by changing only the two layer numbers in the original capture. Keep layer 12 as a transport control. Use both original splits with unchanged grid, positions and weights. Run all 11 original comparison methods, the independent integer audit and the 230-column packed method. No cap tuning. Use one warm-up, three measured returns and a single CPU thread. The packed timings include construction, integer screening and the shared FP64 suffix restart. Require every prefix and full output to match the independently certified full-input codes. Report the cost of that extra audit separately. Compare retained state, logical reads and fallback against FD16, dense and blocked paths. Record failures without substituting different layers.

| Source | SHA-256 |
| --- | --- |
| replay_tc_c2_packed.py | f04f8ab8132f309fb7937388a9edd70295dcbf63913dfabfea08c8434811af38 |
| audit_tc_c2_directional.py | f12f027a01a51b3dc16e7b8d454aeded1e679ef0baa9c7affdc5ee4f17f3515a |
| replay_tc_c2_directional.py | f3c9e37e1ff205e26532e609e5e6b2a0f857bcb71d4761ad1af0e7a87cdf75bf |

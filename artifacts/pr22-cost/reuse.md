# Could the first service also supply the next budget?

[Primary comparison](RESULTS.md) · [Acquisition](previous.py) · [Exact service](service.py) · [Regenerate](reuse.py)

The first job computes the minimum second loss on the prior inputs. The registered refresh uses that minimum to set its ordinary ceilings. The two-population comparison also serves 64 calls on the prior inputs. It charges for one independent acquisition of the minimum and one capture of each population. This is a useful comparison for a supplied tolerance. It need not be the cheapest way to serve both populations.

Eager direct already constructs a complete checked curve from the prior inputs before its first query. Its first cost is the minimum. One could get that number from the curve and use it for both jobs. Any service with the same prior curve could do the same. The small Qwen checkpoint also has archived signed packets that can answer old queries. Neither optimization was timed as an integrated service.

## What would have to be saved?

All entries are seconds. Each column includes the one to its left. The products column counts the exact second-loss calls inside the separate job, including their preparation. The maps column includes reading weights or historical packets. The layer total adds loading the captured banks and layer overhead. The wrapper total counts the full previous-minimum job for the comparison layers, including restarts. A historical packet needs no new product. Each layer is counted once, even after restart.

| Model | Products | Maps | Layers | Wrapper |
| --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 0.0000 | 0.0105 | 1.6621 | 1.9353 |
| Pythia-160M | 0.5811 | 1.0923 | 1.9748 | 2.2335 |
| Qwen2.5-7B | 74.1462 | 102.6600 | 104.9448 | 111.3954 |

**Paired difference = eager direct minus screen.** Positive means the screen costs less. The first two columns of differences use the original full charge on both jobs at the indicated prefix. The last three take the range across all 64 prefixes and four orders. The screen pays the [conservative preparation charge](RESULTS.md#preparation-shared-between-projections). Eager direct pays its raw time. Give only eager direct a credit of zero, just the separate product calls, or the entire previous-minimum job. All other charges stay fixed. This one-sided sensitivity uses the recorded component clocks. The separate job is the only term removed. No prior forward pass is waived.

| Model | Screen | At 1 | At 64 | All, no credit | All, product credit | All, job credit |
| --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | bounded_cost | [-0.1123, -0.0838] | [-1.2360, -1.1974] | [-1.2361, -0.0838] | [-1.2361, -0.0838] | [-3.1714, -2.0191] |
| Qwen2.5-0.5B | bounded_price | [-0.6619, -0.6378] | [-2.5167, -2.4961] | [-2.5167, -0.6378] | [-2.5167, -0.6378] | [-4.4520, -2.5731] |
| Qwen2.5-0.5B | global_price | [-0.7043, -0.6698] | [-2.5527, -2.5305] | [-2.5527, -0.6698] | [-2.5527, -0.6698] | [-4.4880, -2.6051] |
| Qwen2.5-0.5B | decision | [+1.9946, +2.0217] | [-0.1390, -0.1172] | [-0.1391, +2.0217] | [-0.1391, +2.0217] | [-2.0744, +0.0864] |
| Qwen2.5-0.5B | global | [+1.9763, +2.0152] | [-0.1597, -0.1206] | [-0.1597, +2.0152] | [-0.1597, +2.0152] | [-2.0950, +0.0799] |
| Pythia-160M | bounded_cost | [-0.0966, -0.0778] | [-0.2725, -0.2493] | [-0.2726, -0.0778] | [-0.8537, -0.6589] | [-2.5061, -2.3113] |
| Pythia-160M | bounded_price | [-0.1945, -0.1859] | [-0.5086, -0.4921] | [-0.5086, -0.1859] | [-1.0897, -0.7670] | [-2.7422, -2.4195] |
| Pythia-160M | global_price | [-0.2073, -0.1765] | [-0.5209, -0.4848] | [-0.5209, -0.1765] | [-1.1020, -0.7576] | [-2.7544, -2.4100] |
| Pythia-160M | decision | [+0.2452, +0.2627] | [-0.1327, -0.1015] | [-0.1327, +0.2627] | [-0.7139, -0.3184] | [-2.3663, -1.9708] |
| Pythia-160M | global | [+0.2521, +0.2768] | [-0.1177, -0.0969] | [-0.1178, +0.2768] | [-0.6990, -0.3043] | [-2.3514, -1.9567] |
| Qwen2.5-7B | bounded_cost | [+30.1169, +30.4938] | [-11.0288, -10.2167] | [-11.0288, +30.4938] | [-85.1750, -43.6524] | [-122.4242, -80.9016] |
| Qwen2.5-7B | bounded_price | [+12.0237, +14.5199] | [-45.6429, -41.5378] | [-45.6429, +14.5199] | [-119.7892, -59.6263] | [-157.0383, -96.8755] |
| Qwen2.5-7B | global_price | [+20.0231, +21.0671] | [-47.2560, -46.1321] | [-47.2560, +21.0671] | [-121.4022, -53.0791] | [-158.6513, -90.3282] |
| Qwen2.5-7B | decision | [+72.3518, +73.9003] | [+17.5701, +19.2520] | [+17.5701, +73.9003] | [-56.5761, -0.2459] | [-93.8252, -37.4950] |
| Qwen2.5-7B | global | [+92.6631, +93.8562] | [+24.6720, +26.4758] | [+24.6717, +93.8562] | [-49.4745, +19.7100] | [-86.7237, -17.5392] |

At the 64th request on 7B, even the product credit alone exceeds the advantage of each mask screen over eager direct. At the first request the global mask screen still has an advantage with that credit. Waiving the entire job erases every advantage for a screen on 7B, even at the first request. A stopped attempt completed nine of the 26 previous-minimum layers. Omitting it would also omit real work.

If both deployments instead use the same prior service and differ only on the refreshed inputs, the prior bill cancels. The [refresh comparison](RESULTS.md#held-out-refresh-across-all-models) then applies to the measured service components. A new implementation could also retain or transfer more information between runs. That policy would need its own memory and timing checks.

## What makes a second request expensive?

The second request sets the ceiling to the prior minimum itself. The first two counts give prior maps that had reached exact fallback by requests one and two. On the refresh, the extra count measures maps first requiring exact fallback during the separate boundary test. Compare all 64 fresh calls plus the boundary probes against the best of the five direct methods, using raw clocks through replies. The difference is direct minus screen. These deliberately chosen probes are a stress test, with no deployment frequency attached.

| Model | Screen | Prior by 1 | Prior by 2 | Extra on refresh | Refresh with probes |
| --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | bounded_cost | 0 | 154 | 154 | [-1.1769, -1.1279] |
| Qwen2.5-0.5B | bounded_price | 0 | 154 | 154 | [-2.1379, -2.1161] |
| Qwen2.5-0.5B | global_price | 0 | 154 | 154 | [-2.1604, -2.1425] |
| Qwen2.5-0.5B | decision | 0 | 154 | 154 | [-1.1013, -1.0756] |
| Qwen2.5-0.5B | global | 0 | 154 | 154 | [-1.1083, -1.0917] |
| Pythia-160M | bounded_cost | 0 | 40 | 40 | [-0.2350, -0.2127] |
| Pythia-160M | bounded_price | 0 | 40 | 40 | [-0.4103, -0.3988] |
| Pythia-160M | global_price | 0 | 40 | 40 | [-0.4089, -0.4027] |
| Pythia-160M | decision | 0 | 40 | 40 | [-0.2450, -0.2253] |
| Pythia-160M | global | 0 | 40 | 40 | [-0.2363, -0.2334] |
| Qwen2.5-7B | bounded_cost | 0 | 182 | 181 | [-28.2916, -26.0222] |
| Qwen2.5-7B | bounded_price | 40 | 182 | 145 | [-51.6175, -47.8126] |
| Qwen2.5-7B | global_price | 8 | 182 | 177 | [-54.5558, -54.1826] |
| Qwen2.5-7B | decision | 40 | 182 | 145 | [-20.0949, -19.4816] |
| Qwen2.5-7B | global | 8 | 182 | 177 | [-20.1624, -19.9988] |

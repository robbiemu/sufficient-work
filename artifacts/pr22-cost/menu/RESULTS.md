# Choosing a set of masks across the whole tradeoff range

[Interpretation](README.md) · [Fixed comparison](plan.md) · [Numerical replay](replay_menu.py) · [Table generation](report_menu.py) · [Proof](lean/README.md)

This separate retrospective test uses the new population on the original comparison layers. Each projection must deliver **65 masks**, one for every relative allowance from 0/64 to 64/64. The reference answers use the exact losses. Each method must discover its own endpoints. Previously measured activations, model files and receipt checks are shared. No previous loss minima are needed.

## Did the new request involve tradeoffs?

**Varying** counts projections with different endpoint masks. **Switches** counts winners at all absolute budgets, including initial feasibility. **Visited** counts different winners reached on the grid, summed over maps. **Inside** counts positions whose integer ceiling is strictly between endpoint costs. **Other mask** counts answers different from both endpoint masks. These are distinct tests. Count the grid once, including repetitions.

| Input | Maps | Varying | Switches | Visited | Positions | Inside | Other mask |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 154 | 83 | 493 | 478 | 10,010 | 5,229 | 2,666 |
| Pythia-160M | 40 | 23 | 145 | 141 | 2,600 | 1,449 | 937 |
| Qwen2.5-7B | 182 | 135 | 4,867 | 2,550 | 11,830 | 8,505 | 6,749 |
| Total | 376 | 241 | 5,505 | 3,169 | 24,440 | 15,183 | 10,352 |

## Which screens saved time on every refresh?

A yes requires the same candidate to beat the best eligible rival in **each of the four orders on each model**, including disposal. Each candidate pays its complete measured bill. Direct means any of the four exact production controls. All eligible also includes competing certified screens. The ordinary discount removes rival polling and answer encoding. The deeper discount gives direct methods every operation outside their product kernels for free, apart from common costs. We exclude the uncertified floating reference from these tests.

| Candidate | Direct raw | Direct discounted | Direct products only | All eligible raw | All eligible discounted |
| --- | --- | --- | --- | --- | --- |
| tile | no | no | no | no | no |
| global | no | no | no | no | no |
| dispatch | no | no | no | no | no |
| optimistic | no | no | no | no | no |
| intervals | yes | yes | yes | no | no |
| exact_first | no | no | no | no | no |

## Qwen2.5-0.5B

**Cold seconds per complete menu job.** Each entry includes full refresh capture, setup, verified reads, calibration, all masks, any fallback and disposal. Captured starts with local captured operands and includes the same preparation and reads within the calibration job. Show the mean over four orders there. Ranges below and comparisons use the same paired jobs. Refine counts projections requiring extra exact work after the initial screen. The last column compares the entire menu with the exact reference, counting the number of wrong positions in one order.

| Method | Order 1 | Order 2 | Order 3 | Order 4 | Cold mean | Captured | Refine | Wrong |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 31.2198 | 31.1896 | 31.1977 | 31.2020 | 31.2023 | 4.7871 | – | 0 |
| compact | 32.0907 | 32.0839 | 32.0880 | 32.0956 | 32.0896 | 5.6744 | – | 0 |
| separate | 31.6118 | 31.6305 | 31.6036 | 31.6354 | 31.6203 | 5.2052 | – | 0 |
| signed | 31.2247 | 31.2236 | 31.2088 | 31.2389 | 31.2240 | 4.8089 | – | 0 |
| tile | 30.2255 | 30.2177 | 30.2137 | 30.2292 | 30.2215 | 3.8064 | 0 | 0 |
| global | 30.2329 | 30.2281 | 30.2169 | 30.2372 | 30.2288 | 3.8136 | 0 | 0 |
| dispatch | 30.2258 | 30.2346 | 30.2197 | 30.2523 | 30.2331 | 3.8180 | 0 | 0 |
| optimistic | 31.3120 | 31.2931 | 31.2903 | 31.3027 | 31.2995 | 4.8844 | 0 | 0 |
| intervals | 30.2522 | 30.2319 | 30.2424 | 30.2427 | 30.2423 | 3.8271 | 0 | 0 |
| exact_first | 31.3145 | 31.2940 | 31.3079 | 31.3025 | 31.3047 | 4.8896 | 0 | 0 |
| float | 30.1881 | 30.1839 | 30.1893 | 30.1910 | 30.1880 | 3.7729 | – | 0 |

**Control minus candidate, seconds.** Positive favors the candidate. Each range spans the four method orders. Layer counts require beating the discounted direct controls in all four orders on that one layer. Times exclude only identical shared work in the differences.

| Screen | Direct raw | Direct discounted | Direct products | All raw | All discounted | Layers vs direct |
| --- | --- | --- | --- | --- | --- | --- |
| tile | 0.9719–0.9944 | 0.9695–0.9919 | 0.9091–0.9233 | 0.0003–0.0104 | -0.0025–0.0077 | 22/22 |
| global | 0.9615–0.9870 | 0.9591–0.9845 | 0.9011–0.9182 | -0.0104–-0.0032 | -0.0125–-0.0053 | 22/22 |
| dispatch | 0.9496–0.9941 | 0.9473–0.9916 | 0.8859–0.9230 | -0.0231–-0.0003 | -0.0252–-0.0025 | 22/22 |
| optimistic | -0.1035–-0.0921 | -0.1059–-0.0946 | -0.1644–-0.1527 | -1.0865–-1.0735 | -1.0890–-1.0756 | 4/22 |
| intervals | 0.9553–0.9677 | 0.9529–0.9653 | 0.8927–0.9085 | -0.0286–-0.0135 | -0.0307–-0.0156 | 22/22 |
| exact_first | -0.1102–-0.0946 | -0.1126–-0.0971 | -0.1728–-0.1536 | -1.0942–-1.0733 | -1.0963–-1.0753 | 2/22 |

**Where did the time go?** Mean seconds across orders. Calls include preparation and reduction inside every product call. Wide is the portion spent on arbitrary-width recovery inside calls. Other includes construction outside those calls, search, checks and delivery. Release measures the end of each service and the activation caches. Points count search expansions per pass and exclude the separate comparisons of intervals. All counts use one pass.

| Method | Calls | Wide | Other | Release | Points | Wide chunks |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 3.5939 | 0.2322 | 0.0459 | 0.0048 | 1,304 | 1 |
| compact | 4.4824 | 0.2317 | 0.0430 | 0.0064 | 1,304 | 1 |
| separate | 4.0070 | 0.3614 | 0.0491 | 0.0064 | 1,304 | 2 |
| signed | 3.5903 | 0.2318 | 0.0712 | 0.0047 | 1,304 | 1 |
| tile | 2.6102 | 0.0000 | 0.0348 | 0.0187 | 2,718 | 0 |
| global | 2.6086 | 0.0000 | 0.0446 | 0.0178 | 45,262 | 0 |
| dispatch | 2.6121 | 0.0000 | 0.0443 | 0.0190 | 45,262 | 0 |
| optimistic | 3.6498 | 0.1808 | 0.0475 | 0.0444 | 1,304 | 1 |
| intervals | 2.6139 | 0.0000 | 0.0531 | 0.0176 | 27,374 | 0 |
| exact_first | 3.6448 | 0.1809 | 0.0568 | 0.0454 | 27,374 | 1 |
| float | 2.5888 | 0.0000 | 0.0370 | 0.0045 | 1,304 | 0 |

| Interval method | Extended | Prefix visits | All pairs | Difference terms | Of which relative | Second only | Full fallback |
| --- | --- | --- | --- | --- | --- | --- | --- |
| intervals | 27,374 | 13,348 | 14,704 | 32,991 | 1,646 | 0 | 0 |
| exact_first | 27,374 | 13,348 | 14,704 | 32,991 | 1,646 | 0 | 0 |

Refined projections for intervals with both tasks bounded — none.

**Family breakdown.** Control minus intervals, seconds in each order. These use complete per-map charges against the best discounted direct service for the family. Activation preparation shared between families stays on the map that performed it. Shared activation-cache release is in layer and model totals only. The family comparison need not represent a stand-alone family deployment.

| Family | Order 1 | Order 2 | Order 3 | Order 4 |
| --- | --- | --- | --- | --- |
| q_proj | 0.0334 | 0.0308 | 0.0302 | 0.0303 |
| k_proj | 0.0047 | 0.0038 | 0.0038 | 0.0040 |
| v_proj | 0.0038 | 0.0037 | 0.0039 | 0.0037 |
| o_proj | 0.0292 | 0.0295 | 0.0293 | 0.0292 |
| gate_proj | 0.1575 | 0.1543 | 0.1480 | 0.1526 |
| up_proj | 0.1551 | 0.1566 | 0.1550 | 0.1556 |
| down_proj | 0.5706 | 0.5765 | 0.5740 | 0.5807 |

## Pythia-160M

**Cold seconds per complete menu job.** Each entry includes full refresh capture, setup, verified reads, calibration, all masks, any fallback and disposal. Captured starts with local captured operands and includes the same preparation and reads within the calibration job. Show the mean over four orders there. Ranges below and comparisons use the same paired jobs. Refine counts projections requiring extra exact work after the initial screen. The last column compares the entire menu with the exact reference, counting the number of wrong positions in one order.

| Method | Order 1 | Order 2 | Order 3 | Order 4 | Cold mean | Captured | Refine | Wrong |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 11.5187 | 11.5129 | 11.5130 | 11.5207 | 11.5164 | 1.2349 | – | 0 |
| compact | 11.6830 | 11.6816 | 11.6794 | 11.6809 | 11.6812 | 1.3998 | – | 0 |
| separate | 11.5659 | 11.5621 | 11.5634 | 11.5682 | 11.5649 | 1.2835 | – | 0 |
| signed | 11.5217 | 11.5199 | 11.5183 | 11.5232 | 11.5208 | 1.2393 | – | 0 |
| tile | 11.3961 | 11.3906 | 11.3941 | 11.3962 | 11.3942 | 1.1128 | 0 | 0 |
| global | 11.3967 | 11.3933 | 11.3937 | 11.4003 | 11.3960 | 1.1145 | 0 | 0 |
| dispatch | 11.3949 | 11.3971 | 11.3936 | 11.4007 | 11.3966 | 1.1151 | 0 | 0 |
| optimistic | 11.5648 | 11.5507 | 11.5511 | 11.5498 | 11.5541 | 1.2727 | 0 | 0 |
| intervals | 11.4008 | 11.3980 | 11.3981 | 11.4038 | 11.4002 | 1.1188 | 0 | 0 |
| exact_first | 11.5580 | 11.5552 | 11.5569 | 11.5678 | 11.5595 | 1.2780 | 0 | 0 |
| float | 11.3883 | 11.3872 | 11.3848 | 11.3897 | 11.3875 | 1.1060 | – | 0 |

**Control minus candidate, seconds.** Positive favors the candidate. Each range spans the four method orders. Layer counts require beating the discounted direct controls in all four orders on that one layer. Times exclude only identical shared work in the differences.

| Screen | Direct raw | Direct discounted | Direct products | All raw | All discounted | Layers vs direct |
| --- | --- | --- | --- | --- | --- | --- |
| tile | 0.1189–0.1246 | 0.1182–0.1239 | 0.1080–0.1146 | -0.0012–0.0041 | -0.0020–0.0034 | 10/10 |
| global | 0.1194–0.1221 | 0.1187–0.1214 | 0.1039–0.1118 | -0.0041–-0.0000 | -0.0047–-0.0007 | 10/10 |
| dispatch | 0.1158–0.1239 | 0.1151–0.1232 | 0.1035–0.1116 | -0.0066–0.0012 | -0.0072–0.0006 | 10/10 |
| optimistic | -0.0461–-0.0291 | -0.0468–-0.0298 | -0.0583–-0.0456 | -0.1699–-0.1537 | -0.1707–-0.1543 | 0/10 |
| intervals | 0.1149–0.1179 | 0.1142–0.1172 | 0.1004–0.1072 | -0.0077–-0.0045 | -0.0083–-0.0052 | 10/10 |
| exact_first | -0.0471–-0.0393 | -0.0478–-0.0400 | -0.0637–-0.0500 | -0.1717–-0.1631 | -0.1723–-0.1639 | 0/10 |

**Where did the time go?** Mean seconds across orders. Calls include preparation and reduction inside every product call. Wide is the portion spent on arbitrary-width recovery inside calls. Other includes construction outside those calls, search, checks and delivery. Release measures the end of each service and the activation caches. Points count search expansions per pass and exclude the separate comparisons of intervals. All counts use one pass.

| Method | Calls | Wide | Other | Release | Points | Wide chunks |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 0.6819 | 0.0000 | 0.0066 | 0.0020 | 274 | 0 |
| compact | 0.8479 | 0.0000 | 0.0072 | 0.0003 | 274 | 0 |
| separate | 0.7292 | 0.0000 | 0.0080 | 0.0018 | 274 | 0 |
| signed | 0.6799 | 0.0000 | 0.0134 | 0.0016 | 274 | 0 |
| tile | 0.5585 | 0.0000 | 0.0083 | 0.0017 | 298 | 0 |
| global | 0.5572 | 0.0000 | 0.0107 | 0.0023 | 8,376 | 0 |
| dispatch | 0.5584 | 0.0000 | 0.0108 | 0.0015 | 8,376 | 0 |
| optimistic | 0.7132 | 0.0000 | 0.0130 | 0.0020 | 274 | 0 |
| intervals | 0.5593 | 0.0000 | 0.0131 | 0.0019 | 6,430 | 0 |
| exact_first | 0.7163 | 0.0000 | 0.0145 | 0.0029 | 6,430 | 0 |
| float | 0.5541 | 0.0000 | 0.0061 | 0.0014 | 274 | 0 |

| Interval method | Extended | Prefix visits | All pairs | Difference terms | Of which relative | Second only | Full fallback |
| --- | --- | --- | --- | --- | --- | --- | --- |
| intervals | 6,430 | 3,110 | 3,530 | 7,357 | 402 | 0 | 0 |
| exact_first | 6,430 | 3,110 | 3,530 | 7,357 | 402 | 0 | 0 |

Refined projections for intervals with both tasks bounded — none.

**Family breakdown.** Control minus intervals, seconds in each order. These use complete per-map charges against the best discounted direct service for the family. Activation preparation shared between families stays on the map that performed it. Shared activation-cache release is in layer and model totals only. The family comparison need not represent a stand-alone family deployment.

| Family | Order 1 | Order 2 | Order 3 | Order 4 |
| --- | --- | --- | --- | --- |
| query_key_value | 0.0332 | 0.0302 | 0.0320 | 0.0315 |
| dense | 0.0092 | 0.0090 | 0.0092 | 0.0088 |
| dense_h_to_4h | 0.0380 | 0.0397 | 0.0383 | 0.0399 |
| dense_4h_to_h | 0.0361 | 0.0353 | 0.0339 | 0.0344 |

## Qwen2.5-7B

**Cold seconds per complete menu job.** Each entry includes full refresh capture, setup, verified reads, calibration, all masks, any fallback and disposal. Captured starts with local captured operands and includes the same preparation and reads within the calibration job. Show the mean over four orders there. Ranges below and comparisons use the same paired jobs. Refine counts projections requiring extra exact work after the initial screen. The last column compares the entire menu with the exact reference, counting the number of wrong positions in one order.

| Method | Order 1 | Order 2 | Order 3 | Order 4 | Cold mean | Captured | Refine | Wrong |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| direct | 506.8484 | 506.6696 | 507.4387 | 508.5246 | 507.3703 | 103.1834 | – | 0 |
| compact | 527.6983 | 527.6532 | 527.9184 | 528.8194 | 528.0223 | 123.8354 | – | 0 |
| separate | 516.6312 | 515.4375 | 515.3050 | 515.4375 | 515.7028 | 111.5159 | – | 0 |
| signed | 507.4648 | 506.6746 | 506.7300 | 506.8351 | 506.9261 | 102.7392 | – | 0 |
| tile | 514.4530 | 514.1638 | 514.0696 | 514.0569 | 514.1858 | 109.9989 | 69 | 0 |
| global | 509.1688 | 509.1302 | 509.0158 | 509.2168 | 509.1329 | 104.9460 | 53 | 0 |
| dispatch | 509.1373 | 509.2847 | 509.3009 | 509.4357 | 509.2896 | 105.1027 | 53 | 0 |
| optimistic | 517.9570 | 517.6176 | 517.5375 | 518.1763 | 517.8221 | 113.6352 | 48 | 0 |
| intervals | 482.8074 | 482.5526 | 482.5741 | 482.8143 | 482.6871 | 78.5002 | 2 | 0 |
| exact_first | 505.5607 | 504.9594 | 505.0504 | 506.3421 | 505.4781 | 101.2912 | 2 | 0 |
| float | 480.2283 | 480.1555 | 480.4910 | 480.6257 | 480.3751 | 76.1882 | – | 0 |

**Control minus candidate, seconds.** Positive favors the candidate. Each range spans the four method orders. Layer counts require beating the discounted direct controls in all four orders on that one layer. Times exclude only identical shared work in the differences.

| Screen | Direct raw | Direct discounted | Direct products | All raw | All discounted | Layers vs direct |
| --- | --- | --- | --- | --- | --- | --- |
| tile | -7.6046–-7.2217 | -7.6109–-7.3450 | -8.1968–-8.0233 | -31.6456–-31.2425 | -31.6991–-31.2509 | 5/26 |
| global | -2.4606–-2.2858 | -2.5471–-2.3267 | -3.2080–-2.8496 | -26.5776–-26.3614 | -26.6656–-26.4091 | 11/26 |
| dispatch | -2.6151–-2.2889 | -2.7238–-2.2952 | -3.4269–-2.8181 | -26.7321–-26.3298 | -26.8200–-26.3775 | 9/26 |
| optimistic | -11.3411–-10.8076 | -11.4644–-10.8946 | -12.1675–-11.4912 | -35.3619–-34.9635 | -35.3703–-35.0536 | 1/26 |
| intervals | 24.0208–24.1559 | 23.8975–24.0688 | 23.1944–23.5118 | 22.4068–23.5277 | 22.2235–23.4791 | 26/26 |
| exact_first | 0.4931–1.7102 | 0.3698–1.6237 | -0.3333–1.0075 | -23.5277–-22.4068 | -23.5361–-22.4948 | 7/26 |

**Where did the time go?** Mean seconds across orders. Calls include preparation and reduction inside every product call. Wide is the portion spent on arbitrary-width recovery inside calls. Other includes construction outside those calls, search, checks and delivery. Release measures the end of each service and the activation caches. Points count search expansions per pass and exclude the separate comparisons of intervals. All counts use one pass.

| Method | Calls | Wide | Other | Release | Points | Wide chunks |
| --- | --- | --- | --- | --- | --- | --- |
| direct | 73.7568 | 3.1676 | 0.5424 | 0.0179 | 86,962 | 8 |
| compact | 94.4278 | 3.1680 | 0.5202 | 0.0211 | 86,962 | 8 |
| separate | 82.0837 | 2.4964 | 0.5365 | 0.0295 | 86,962 | 8 |
| signed | 73.2400 | 3.1702 | 0.6027 | 0.0302 | 86,962 | 8 |
| tile | 80.3150 | 0.0000 | 0.7668 | 0.0508 | 154,608 | 0 |
| global | 75.0021 | 0.0000 | 1.0055 | 0.0721 | 1,823,038 | 0 |
| dispatch | 75.1478 | 0.0000 | 1.0072 | 0.0815 | 1,805,628 | 0 |
| optimistic | 83.7741 | 0.0000 | 0.7702 | 0.2246 | 110,744 | 0 |
| intervals | 48.1421 | 0.0000 | 1.3351 | 0.1568 | 1,028,820 | 0 |
| exact_first | 70.6139 | 0.0000 | 1.3385 | 0.4726 | 1,028,820 | 0 |
| float | 46.9460 | 0.0000 | 0.3527 | 0.0232 | 86,962 | 0 |

| Interval method | Extended | Prefix visits | All pairs | Difference terms | Of which relative | Second only | Full fallback |
| --- | --- | --- | --- | --- | --- | --- | --- |
| intervals | 1,028,820 | 509,772 | 528,498 | 2,616,180 | 100,267 | 2 | 0 |
| exact_first | 1,028,820 | 509,772 | 528,498 | 2,616,180 | 100,267 | 2 | 0 |

Refined projections for intervals with both tasks bounded — layer 12 down_proj (second_only), layer 21 down_proj (second_only).

**Family breakdown.** Control minus intervals, seconds in each order. These use complete per-map charges against the best discounted direct service for the family. Activation preparation shared between families stays on the map that performed it. Shared activation-cache release is in layer and model totals only. The family comparison need not represent a stand-alone family deployment.

| Family | Order 1 | Order 2 | Order 3 | Order 4 |
| --- | --- | --- | --- | --- |
| q_proj | 0.8568 | 0.8735 | 0.8720 | 0.8756 |
| k_proj | 0.1261 | 0.1250 | 0.1241 | 0.1264 |
| v_proj | 0.1166 | 0.1222 | 0.1230 | 0.1232 |
| o_proj | 0.5319 | 0.5331 | 0.5322 | 0.5409 |
| gate_proj | 3.1733 | 3.2110 | 3.1258 | 3.1973 |
| up_proj | 2.9511 | 3.1197 | 3.1413 | 2.9458 |
| down_proj | 16.0632 | 15.9943 | 16.0488 | 15.9991 |

## Verification and accounting

These totals count every delivered position in every order. The cell count includes repeated checks of intermediate tables against independent exact losses. The payload is for a single 65-position mask service over all comparison maps, with its one-byte answer tag per position. Peak W and X are separate maxima of prepared-array payloads, excluding borrowed source arrays. The resident peak is the high-water reading reported from each layer worker, including the experiment's multiple private caches. These quantities have different meanings.

| Input | Certified | Uncertified | Cells | Output B | Peak W B | Peak X B | Peak KiB |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 400,400 | 40,040 | 766,656 | 50,050 | 113,486,848 | 12,090,368 | 710,784 |
| Pythia-160M | 104,000 | 10,400 | 190,080 | 12,350 | 61,452,288 | 8,608,768 | 351,100 |
| Qwen2.5-7B | 473,200 | 47,320 | 4,159,232 | 175,760 | 1,765,959,680 | 47,520,768 | 3,848,116 |

The cold common charge includes one [full refresh capture](../RESULTS.md#local-cold-accounting). It includes the starts of the distinct processes completing layers, the input and weight reads and checks, outer polling, and dropping the common sources. These are attributed components of the recorded comparison. They include a start when a restarted process completes another layer. A stopped process can leave complete service visits but no complete layer. Its unused setup is in the remaining wrapper bill.

| Input | Capture | Start | X read | W read | Outer polls | Raw release | Cold common |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 26.4151 | 0.1712 | 0.0242 | 0.9397 | 0.0066 | 0.0008 | 27.5577 |
| Pythia-160M | 10.2814 | 0.1707 | 0.0091 | 0.3625 | 0.0020 | 0.0001 | 10.8259 |
| Qwen2.5-7B | 404.1869 | 0.1704 | 0.0794 | 28.4901 | 0.0915 | 0.0348 | 433.0532 |

All columns in the next table except restored visits are seconds. Wrapper time includes all 11 methods in four orders, recovery and stops. Subtract captured-input common costs, the sum of service clocks including disposal, and independent per-visit audits to get the remainder. That remainder includes reference reads, journal work, packaging, uncompleted work and extra costs of interruption. The stopped column is part of the wrapper. A stopped attempt can already contain completed visits. Common provisioning and preparation are in the [whole study ledger](../RESULTS.md#worker-ledger).

| Input | Wrapper | Stopped | Captured common | Services | Audit | Remainder | Journal read | Journal write | Restored visits |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Qwen2.5-0.5B | 153.4821 | 0.0000 | 1.1426 | 146.8755 | 1.4202 | 4.0439 | 0.0000 | 1.5405 | 0 |
| Pythia-160M | 31.5465 | 0.0000 | 0.5444 | 29.1475 | 0.3659 | 1.4887 | 0.0000 | 0.4201 | 0 |
| Qwen2.5-7B | 3297.2517 | 0.0000 | 28.8663 | 3253.6290 | 5.6310 | 9.1254 | 0.0000 | 4.7576 | 0 |

The product-only sensitivity retains only each inner product piece's time inside the competing control. That includes splitting or widening, encoding, both products and the cell reduction. It drops even the Python wrapper around those pieces, as well as search, reply, polling and disposal. No discount changes the shared costs. Every comparison uses integer nanoseconds before rounding. A small margin across four orders does not predict timing variation across machines or other inputs.

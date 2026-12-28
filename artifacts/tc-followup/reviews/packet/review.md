# Independent review of five-packet Qwen calibration

The five packets for each of 168 projections recover the complete deterministic two-loss staircase on the fixed Qwen2.5-0.5B calibration inputs. The joint staircases contain 577 efficient loss pairs. Allowing local activation clipping strictly improves first-task loss at some previously feasible budget on 163 projections. Two more projections become feasible at lower second-task budgets. All 96 source-bank storage comparisons pass. The guarded construction took 111.256 seconds against 111.091 seconds for dense across the two comparison rotations. [Frozen plan](../../plans/clipping.md) · [Evidence manifest](../../calibration/clipping.sha256) · [Report](../../calibration/report.json)

## Losses and reconstruction

The two tasks each supply 32 activation columns. Each contiguous group of 64 output rows uses one shared W4 divisor, 7 or 8. Within each projection and task, each group of eight columns independently selects A8 divisor 127 or 128. Both activation choices use the same signed code range and positive binary16 scale limits. These choices cost the same number of deployment bits. A stored scale already specifies the reconstruction. Activation banks shared by several projections provide common source values. The clipping choices can vary by projection. [Quantizer and input contract](../../../tc-overnight/plans/shared.md) · [Extension](../../plans/clipping.md)

For one task, let $w_i$ be a weight bit and $x_j$ one of its four activation bits. The loss on tile $i$ and block $j$ has four entries. Summing their binary expansions gives

$$
D(w,x)=c+\sum_i b_iw_i+\sum_j d_jx_j+\sum_{i,j} h_{ij}w_i x_j .
$$

Every output entry belongs to one tile and one block. The base frame gives $c$ and the $b_i$. Frame $j+1$ switches block $j$ for each task, and its two separate loss channels give $d_j$ and $h_{ij}$ by subtraction. The decoder can therefore apply different four-bit masks to the tasks. All 38,016 mixed coefficients are nonzero. Applying each activation correction measured at weight mask zero to every weight mask fails 15,120 of the 21,504 designated grid checks. [Frame format](../../../tc-overnight/shared/loss_sketch.py) · [Packet reader](../../calibration/packet.py) · [Independent integer check](check.py)

The worker uses exact squared-error units of $2^{-532}$. BF16 dot products lie on the $2^{-266}$ grid and the decoded products on the $2^{-48}$ grid. The recorded 20- and 21-bit digit choices satisfy $k(2^d-1)^2<2^{53}$ for each source width. The complete dense integer-code products fit signed 32-bit accumulators. The worker checked all four code products against binary64 integer contractions and sampled original-product entries against Python integer dots. Switching the activation divisor keeps the magnitude and grid assumptions used by the signed frame-width bound. The independent reader decoded both bit streams and checked every loss offset and signed group change against the four-entry cells at all 16 masks per task. Each base frame matched its previously pinned sketch. For map 009, all eight baseline task, group and weight costs also matched a separate archived row-level acquisition. Raw checkpoint products and worker timings were checked here through the retained receipts, source and baseline evidence. [Arithmetic](../../calibration/centers.py) · [Dyadic target](../../../tc-overnight/shared/dyadic.py) · [Width bound](../../../tc-overnight/shared/theory/loss-information.md) · [Archived map 009](../../../tc-overnight/shared/tables/projection-009.json.gz)

## Exact decisions and limits

An independent solver used the packet coefficients to enumerate all 256 joint activation settings on each projection and combine the two weight choices in original tile order. At each tile, a dominated partial sum can be removed because every remaining tile supplies the same options to both partial sums. Across the 43,008 branches, the union of efficient pairs for each map reproduced its published staircase. Every reported witness attained its costs on the saved blocks. A separate weight-first enumeration tried all 98,496 weight masks across the 48 two-group maps and the six 14-group development maps. It returned the same loss pairs on all 54 maps. [Replay](check.py) · [Check output](check.txt)

The signed-elimination certificates also passed individually. The replay checked 10,297 steps, every stored surviving branch width and the recorded admissions to the search meter. The combined fixed and joint search charged 33,288 logical candidates across the cohort, rising to 131,784 with the designated weight enumeration. The maximum per map was 19,625 candidates and 32,770 frontier slots under the common allowances of 50 million and one million. These counters price search states. The byte lengths of arbitrary-precision integers, table storage and other process memory have separate costs. [Search and persistent reservations](../../calibration/search.py) · [Meter implementation](../../calibration/block_search.py)

There are 540 fixed-activation knots and 577 joint knots. Their union on the previously feasible rays makes 731 comparison intervals, with strict improvement on 712. The gain persists on every such interval for 158 maps. The lower feasibility endpoint improves on 162 maps and the terminal first loss improves on 159. Maps 003 and 036 account for the two feasibility-only gains. Maps 000, 001 and 046 have the same objective staircase under the two menus. [Independent counts](check.txt)

Map 009, the layer-12 value projection, has two efficient joint choices. The costs below are rounded for display. The public budget reader passed exact comparisons at each knot and half a $2^{-532}$ tick to either side. [Packet](../../calibration/packets/009.q5) · [Exact choices](../../calibration/curves/solve-009.json.gz)

| Weight mask | Activation mask | Second loss | First loss |
| --- | --- | ---: | ---: |
| 0 | 0x3d | 54.15776997 | 53.54727316 |
| 1 | 0xcc | 54.38275100 | 51.16685189 |

The joint sign screen settled all bits on 83 projections. Map 014 leaves one weight bit and four activation settings after the screen, yet has a single efficient pair. There are 84 one-knot maps in total. Even a single efficient pair allows ties when the second-task ceiling has slack. On map 001, weight mask 2 with activation mask 0 or 16 attains the same optimal first loss. Their second losses are approximately 7.251666956 and 7.256966134. The staircase returns an attaining witness for each feasible budget. [Boundary checks](check.txt) · [Map 014 search](../../calibration/curves/solve-014.json.gz)

## Storage and clocks

The fixed five-frame charge includes five headers, five checksums and padding for each bit stream. Summed over every consumer of each distinct bank, the files occupy 575,654 bytes and the dimension-only bound is 3,467,160 bytes. The 96 uncompressed BF16 sources occupy 23,199,744 bytes. The tightest dimension comparison is 105,300 bytes against 114,688 for each gate/up bank. The selected W4 and A8 payloads cost $m(4k+16)+64(8k+16)$ bits per projection, totaling 1,562,173,440 bits. The five frames suffice for loss queries on the frozen inputs. Emitting the chosen quantized tensors requires access to the underlying operands or their encodings. [Accounting check](accounting.py) · [Results](accounting.txt)

On the 14 development maps, the dense kernel had a lower median in all nine-trial comparisons with each sparse implementation. The rule frozen for the 154 comparison maps tests the fraction of changed activation codes, then the weight fraction, against $1/400$. Their respective comparison minima were 2,568 of 311,296 and 12,534 of 114,688. All 308 guarded visits tested both operands and selected dense. Both policies used a private activation cache, with one miss for each of the 88 comparison banks per rotation. The separate decision phases cost 0.154727 seconds for the guard and 0.000476 seconds for dense across both rotations. [Frozen decision rule](../../plans/clip-choice.md) · [Clock plan](../../plans/clipping-clock.md) · [Receipts replay](accounting.txt)

| Comparison charge in seconds | Dense | Guard |
| --- | ---: | ---: |
| Checked construction, first rotation | 55.316917 | 55.413526 |
| Checked construction, reversed rotation | 55.260433 | 55.328622 |
| Common saved-table search per rotation | 0.256792 | 0.256792 |
| Both rotations with search | **111.090933** | **111.255732** |

The guard took 0.164798 seconds longer in the paired total. Through in-memory packing, the two rotations summed to 101.361418 seconds for dense and 101.525099 for the guard. Direct arithmetic checks contributed a further 9.215931 and 9.217049 seconds. Both methods start with resident float32 arrays holding the verified BF16 values. The common search includes the fixed and joint table search and witness checks. The worker measured that search once per map and the comparison charges it equally for each method and rotation. [Acquisition clocks](../../calibration/calibrate.py) · [Phase boundaries](../../calibration/centers.py) · [Totals](accounting.txt)

The common capture reports 27.348657 seconds including model loading and forward passes. Kernel build and self-check report 0.408164 seconds. Each phase also records one startup charge, 1.857708 seconds for development and 1.815925 seconds for comparison. Reading and converting the 22 comparison layers took 0.115088 seconds in all. The comparison's diagnostic censuses, cross-method equality checks and 0.001950-second blind audit were charged separately. The resident totals exclude file materialization, independent packet decoding and fresh budget-query latency. [Capture](../../calibration/qwen-capture.json) · [Build](../../calibration/kernel-build.json) · [Report implementation](../../calibration/report.py)

After decoding, a supplied mask requires at most five scans of its selected weight groups and eight activation corrections for the two losses. A call to the public budget reader rebuilds the frontier, constructs the list of second losses and uses binary search in that list. The official replay recovered every pair from the concatenated files, with 31,480 logical search admissions across its packet-only solves. A cold end-to-end timing and a repeated-query comparison against retaining a previously computed frontier remain unmeasured. [Reader and query entry point](../../calibration/packet.py)

## C criterion

For the fixed isolated squared-error objectives and quantizer, the change in either mask loss, feasibility threshold or optimal first loss caused by replacing the inputs with the five packets is exactly zero. The gains above measure the enlarged activation menu. The evidence prices construction, logical packet use and storage on this bank, and the tested guarded builder had a higher measured cost in both rotations. A lower total cost for one fresh calibration relative to an equally cached direct decision procedure, behavior on new inputs, and downstream model quality remain open. [Written criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)

## Reproduction

This internal computational review used Python 3.11.15 and the standard library. The source manifest at SHA-256 `223d50f48fe3aa418edca25cde67f3472bdaa93d18506398b2c252640bf50ebf` verified all 555 entries. The original report replay matched SHA-256 `63739c4ee12214331039b3f69a4bacbb9fac8c9179c6fde0b2340ff532a1137b`. Run from the repository root. [Additional pinned inputs](inputs.sha256) · [Review files](SHA256SUMS)

```sh
set -e
x=artifacts/tc-followup
r="$x/reviews/packet"
shasum -a 256 -c --status "$r/inputs.sha256"
shasum -a 256 -c --status "$x/calibration/clipping.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$x/calibration/report.py" "$x/calibration/report.json" --save "$x/calibration/packets"
python3.11 -B "$r/check.py"
python3.11 -B "$r/accounting.py"
```

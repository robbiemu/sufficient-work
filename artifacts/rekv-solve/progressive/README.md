# Progressive joint bit planes

The [replay](replay.py) starts from the midpoint of high key and value digits. Per page it can fetch more digits or the original BF16 pair. Both tiers use the signed all-head guard. Each proxy-to-finer transition removes its old numerator, mass and error radii and adds the new ones. Accounting reserves all signed appearances of each weight and keeps exact exponent uncertainty for opened pages. The replay checks returned BF16 outputs on both paths.

The K8 progressive-value layout can reuse the same key weights across value upgrades. Its compact tape stores one upward uint16 coefficient per weight and a binary64 scale per head and page. The decoder verifies that each reconstructed weight dominates the original upper endpoint. The sum of enclosures includes the extra difference. This allows value updates to reread only the V planes and their scale and the selected weight tape. The replay charges the tape's full write and later reads. The joint K6/V3 layout instead charges rereading its coarser payload as part of going to K8/V4.

Policy choices were frozen by mean normalized reads on 24 development groups. The comparisons keep the same action set available to the adaptive and fixed planners and include a direct K8/V4 reader. At p95 on the independent layer-0 panel, K6/V3 with rereads used 129.91% of fully losslessly packed dense bytes, while K8/V2 with the compact weight tape used 114.20%. Direct K8/V4 used 99.03%. Across each 32-group comparison, three and one individual cases respectively beat both the fixed policy envelope and packed dense. The prespecified adaptive policies lost in aggregate to the matched fixed policies. Maximum analytic error over the evaluated policies was 0.049985. The resident-only no-reread arithmetic is recorded as a sensitivity.

```sh
evidence=artifacts/rekv-solve/progressive
python3 -B "$evidence/replay.py" "$second" --holdout --bits 6+3
python3 -B "$evidence/replay.py" "$second" --holdout --bits 8+2 --compact-weight-tape
```

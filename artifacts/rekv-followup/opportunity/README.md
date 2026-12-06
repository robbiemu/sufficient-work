# Decoder opportunity after the common exact prefix

The fifth-panel replay reproduced the archived active profile byte for byte. Its uncompressed receipt has SHA-256 `72c0f90924fde2ba68e30ab84619a8fb4ecadc16162b113b89335820d457a2bd`. The paired replay separately matched the named orders, directed guard endpoints and charged bytes of the archived controls. The original 256-group report also reproduced from its receipts. [Fifth-panel baseline](../../rekv-solve/directional/resident/fifth/README.md)

The follow-up froze the controls on the fifth panel, then used four new PG-19 books and four new RULER seeds. Both panels use the same Qwen2.5-1.5B-Instruct checkpoint, BF16 capture recipe, 64-token query window, eight offsets, two layers and two six-head KV groups. Each panel contributes eight distinct prompts and 256 related query-group observations. Prompt frequencies below count each book or generated prompt once. [Policy freeze](freeze.json) · [Follow-up source and capture pins](pins/source-receipt.json) · [Capture manifest](pins/manifest.json)

## Matched policies

| Policy | Initial plan and exact stage |
| --- | --- |
| Initial-only portfolio | Selects one of the strongest tested initial forecasts per workload and profile. Those selections are descriptive on the fifth panel and frozen for the disjoint panel. |
| Same-prefix fixed | Uses the original virtual `F_batch8` continuation. The prefix, shortlist and forecast are available before any exact reads. |
| Cheap feedback switch | Uses the active gate and ranks the common shortlist by each head's initial gain. After the common prefix and each subsequent failed check, the largest failing pressure selects the head. The corresponding list supplies its first unread page. Ties preserve incoming shortlist order and take the first head. |
| Bounded live | Uses the same gate, prefix and shortlist. It computes the FP32 shortlist proposal once with observed pressure. Its two-head packet reweights with observed mass and distance, and its six-head packet keeps initial quantized gains. The corrected cover tests one drop and ranks up to two post-cover positions before appending the remaining slots. |
| Offline search | Reads exact candidate terms and tests directed page sequences in a width-12 beam. It searches up to depth 12 and strictly below the best executed same-prefix page count. |

The live and switched arms use the same fixed continuation when the live gate is inactive. The executable shortlist arms offer a directed stop after each page, use the same ascending-ID complement when needed and can fall back to a separately checked dense completion. Each named exact opening reads a 16,384 B BF16 page and 256 B of aligned coefficient lines. The equal-staging ledger includes the initial coefficient tape, prefix commands, candidate staging, signed state, output, append and amortized prefill. The fixed portfolio retains the original convention of free initial optimizer computation. The comparison prices bytes and the construction footprint. Device timings are a separate measurement. [Replay](replay.py) · [Reference accounting](../../rekv-solve/directional/resident/certificate.txt)

The cheap switch constructs six stable sorts over at most 16 already available gain entries per head. Its 128 B packet holds the count, 16 little-endian page slots, and six packed 4-bit rank lists. The six cursors and 16-bit used mask fit in the remaining space. Its construction writes 128 B, its first use reads 128 B, and the ledger charges 256 B for staging the continuation. The resident case keeps later per-page dispatch inside the exact stage. The results also price a separate 768 B gain fetch, 128 B per dispatch, and a 16 KiB signed-state spill per decision. The 768 B case assumes a dense contiguous table of 96 binary64 gains. [Byte accounting](report.py)

## Fifth-panel opportunity

Positive values count pages and charged bytes saved by the policy on the right. Profile 0/0 observes four books or seeds in each workload at eight offsets each.

| 0/0 comparison | PG-19 pages / bytes | RULER pages / bytes | Total pages / bytes |
| --- | ---: | ---: | ---: |
| Same-prefix fixed → switch | +5 / +76,544 | +4 / +61,440 | +9 / +137,984 |
| Same-prefix fixed → live | +12 / +193,024 | +6 / +94,720 | +18 / +287,744 |
| Switch → live | +7 / +116,480 | +2 / +33,280 | +9 / +149,760 |
| Initial-only portfolio → switch | −5 / −89,856 | +1 / +11,520 | −4 / −78,336 |
| Initial-only portfolio → live | +2 / +26,624 | +3 / +44,800 | +5 / +71,424 |

Live beat the switch in nine groups by one page each and tied in 55. Five of eight prompts had a net page saving. Against the portfolio, live saved a page somewhere in five prompts and regressed somewhere in two. The eight prompt totals were four wins, two ties and two regressions. Across the 64 groups it won seven, tied 53 and regressed in four. Its worst group regression was one page. Cheap switching recovered nine of the 18 pages available against the same-prefix fixed arm and opened four more pages than the portfolio in aggregate.

The active comparison accounts for 46 live decisions, or 0.109 skipped pages per decision against the portfolio. The original whole-reader portfolio uses 79,616 fewer bytes when it may choose its own schedules in the three passive profiles. [Archived paired comparison](../../rekv-solve/directional/resident/fifth/shared-fallback.json)

The candidate beam checked 43,821 directed ordered states and found six additional one-page witnesses, all in PG-19, beyond the best tested arm with that prefix. It retrieves hidden terms and reports a witnessed opportunity within the frozen pool. It leaves out other paths after pruning and other pages beyond the pool. A failed search leaves the attainable minimum open. Update order changed the normalized pressure from 0.04993014909278877 to 0.04993014909278878 at RULER seed 28, position 31996, with the same set of named pages. The search therefore keeps the represented state and ordered path and checks the actual guard on the replayed witness. [Fifth-panel summary](fifth-summary.json.gz) · [Per-group receipts](fifth-rows.jsonl.gz)

## Disjoint-panel opportunity

The captured books are 26239, 26493, 27454 and 28444. The generator seeds are 32 through 35. The public source selection, token hashes and aggregate BF16 digest are recorded in the pins. The policy fingerprint was embedded in the prepared manifest before capturing Q, K and V. [Prepared manifest](pins/prepared.json) · [Capture manifest](pins/manifest.json)

| 0/0 comparison | PG-19 pages / bytes | RULER pages / bytes | Total pages / bytes |
| --- | ---: | ---: | ---: |
| Same-prefix fixed → switch | +6 / +93,184 | +8 / +128,000 | +14 / +221,184 |
| Same-prefix fixed → live | +13 / +209,664 | +13 / +211,200 | +26 / +420,864 |
| Switch → live | +7 / +116,480 | +5 / +83,200 | +12 / +199,680 |
| Frozen initial-only portfolio → switch | −2 / −39,936 | +5 / +78,080 | +3 / +38,144 |
| Frozen initial-only portfolio → live | +5 / +76,544 | +10 / +161,280 | +15 / +237,824 |
| Best tested fixed forecast after replay → live | −1 / −23,296 | +4 / +61,440 | +3 / +38,144 |

Against the frozen portfolio, live won 15 groups, tied 46 and regressed in three. Each group regression added one page. Prompt totals were seven wins and one regression, and every prompt had at least one query with a saved page. Against cheap switching, live won 13 groups, tied 50 and regressed in one. Six prompt totals favored live and two tied. The switch's 38,144 B advantage over the frozen portfolio drops to 2,816 B with a separate fetch of its initial gain table and reverses to −3,456 B with an external command per choice.

The post-replay fixed comparison prices all 184 initial-only forecasts at 16-, 32- and 64-page apertures. It selects a single forecast for each workload after seeing the panel. Both workloads choose the 16-page aperture. On this comparison the 46 live decisions leave three aggregate exact-page savings. Live has five prompt-level page wins, one tie and two regressions. Waiving fixed commands shrinks its margin to 6,400 B. The same wide spill sensitivity makes live cost 715,520 B over that comparison. One additional 16 KiB spill at each live decision, along with a common spill per additional 32 opens, makes live cost 515,840 B over the frozen control in the active profile. The 5% guard passed for all executable outputs. The matched active arms completed within their first two waves on both panels. [Disjoint-panel summary](followup-summary.json.gz) · [Per-group receipts](followup-rows.jsonl.gz)

The offline search checked 46,264 directed ordered states and found five one-page witnesses after the best matched arm. There were three PG-19 and two RULER witnesses, in five different prompts.

| Profile | Fifth live bytes saved vs portfolio | Disjoint live bytes saved vs frozen portfolio |
| --- | ---: | ---: |
| 0/0 | +71,424 | +237,824 |
| 0/1 | −16,640 | 0 |
| 27/0 | −33,536 | +33,280 |
| 27/1 | −100,864 | +33,024 |
| All | −79,616 | +304,128 |

The three passive profiles use shared fixed routes for the fixed-prefix, switched and live arms. Their byte differences reflect the schedules in the separate portfolio. The adaptive scheduling comparisons use 0/0. Full prompt and workload breakdowns are in the two summary files.

## Which part of the live proposal changes the page count

The post-replay ablation retains the same observed deficits, initial shortlist and bounded cover in both arms. The ablation evaluates the packet gains using the original virtual forecast mass and distance. The ordinary live arm uses the observed mass and distance. Only the two-head packet can produce different gains. The six-head packet decodes static quantized gains, and both controls use the same route when the gate is inactive.

| Panel | Two-head decisions | Six-head decisions | Changed issued orders | Pages / bytes saved by refreshing gains |
| --- | ---: | ---: | ---: | ---: |
| Fifth | 35 | 11 | 6 | +1 / +16,640 |
| Disjoint | 32 | 14 | 6 | 0 / 0 |

The only page saving was at one position of PG-19 book 22424 on the fifth panel, with zero page regressions across the 128 groups. All six-head and inactive pairs matched the named path and guard exactly. Thus the observed-deficit bounded cover with frozen gains keeps eight of the nine fifth-panel page savings over list switching and all 12 disjoint-panel savings. The equal-resident byte ledger gives the two cover arms the same command and shortlist costs. Carrying the four needed FP32 forecast scalars in a separate staged line would add 8,960 B on the fifth panel and 8,192 B on the disjoint panel. The gain ablation varies the represented gains within this proposal and leaves comparisons with a globally refreshed score open.

On Spark, the mixed 32-group benchmark measured a 9.478 µs p95 proposal increment for the corrected live selector over the fixed copy. An additive screen of 2.5 saved group-pages per 32 fifth groups and 1.5 per 32 disjoint groups against the strongest tested fixed controls implies 3.8 and 6.3 µs per saved group-page. The actual one-step raw-plus-tape increment at 32 groups was 1.086 µs hot or 2.922 µs with rotating backing at p50, with all 32 groups doing the step. Sparse saved openings may leave the critical opening wave intact. The existing measurements support keeping adaptive integration on hold. [Resident device screen](../device/README.md)

## Frozen Young bound

Hold the old local-versus-stacked choices, thresholds, caps, initial plans and page orders fixed. For each head and family, let $J$ be the old selected stacked pages among the pages still closed, with $a_j=\min(x_j,\gamma)$. The centered retained piece has bound $\sqrt{\Lambda\sum_{j\in J}a_j^2}$. The excess adds $\sum_{j\in J}(x_j-a_j)$. In exact arithmetic the old Young expression bounds the retained term by $(\Lambda\gamma+\sum_{j\in J}a_j^2/\gamma)/2$. Coarse pages and other local choices keep their previous local bound. The remaining terms of the signed guard keep their previous definitions.

The prototype tracks three arrays of six binary64 upper endpoints. One represents the local and excess terms, and the other two represent the remaining squares for the key and value families. Its nonnegative per-page represented endpoints round the represented terms upward. An outward sum initializes each aggregate. On removal it recomputes the same represented endpoint $e_j$ from the original coefficient inputs and applies $\max(0,\operatorname{up}(S-e_j))$. This encloses the sum of the remaining represented terms even though $e_j$ itself encloses the real contribution from above. It takes the smaller of the existing Young total and the direct bound, using an outward square root and addition for each family. Each successful result still uses the ordinary directed 5% output guard. [Direct bound and updates](young.py) · [Original certificate](../../rekv-solve/directional/resident/certificate.txt)

The three arrays and two retained cap scalars add 160 B of persistent state. The original compact record grows from 4,088 B to 4,248 B, or 512 B of additional traffic for two aligned transfers. The wide resident state grows from 7,184 B to 7,344 B. The prototype computes 12 square-root endpoints per guard evaluation and three six-head updates per opened page. A fused implementation can rederive the per-page terms from the already paid coefficient lines. A separate initial scan over only the used coefficient fields costs at least 120 B per unresolved page in the contiguous model. The current 192 B tape layout can cost more. [Charge sensitivities](report.py)

On the fifth panel, all same-order layer-0 arms had zero savings. The two layer-27 fixed portfolio profiles saved seven pages each, for 14 pages and 232,960 named bytes total in 13 groups. The frozen shared fixed continuations saved 19 pages and 316,160 named bytes in those profiles. Charging the expanded compact record leaves 168,960 B for the portfolio and 252,160 B for the shared fixed reader across those 128 groups. Each arm used 125 compact handoffs. These totals account for the byte traffic before arithmetic. A separate coefficient scan or a forced wide state record uses more than that margin.

On the disjoint panel, the frozen layer-27 portfolio saved five and four pages in groups 0 and 1, respectively. After 127 expanded compact handoffs, it saved 84,736 B across 128 groups. The eager prototype evaluated 6,229 layer-27 guard prefixes for those nine savings. Across the live active orders, the fifth and disjoint same-order experiments saved zero pages. Supplying the tighter pressure to the active policies changed four live orders on the fifth panel with zero net page savings. On the disjoint panel it changed ten live orders and saved two pages, for 1,536 B after the larger compact transfers. Cheap switching gained zero pages with the tighter feedback on both panels. The shared-prefix fixed arm saved one page on the disjoint panel. Its added compact traffic cost more than that gain.

The independent dense enclosure verified each of the 51 earlier arm issuances across 33 groups. The largest enclosed normalized output error was 0.002964. Every earlier prefix also failed the same output guard when its legacy Young total was replaced by a lower enclosure computed from the frozen represented inputs. The smallest excess in normalized guard pressure was about $3.06\times10^{-7}$. This comparison isolates the Young expression from the final $A_u$ rounding and subtraction allowances. [Lower-enclosure check](young.py)

The direct evaluation and legacy guard use different final per-page rounding and residual accumulation. The reported byte difference includes those arithmetic effects. The strongest fixed scheduling comparison leaves a small active-profile traffic margin. The direct guard gives fixed deeper-layer schedules more consistent page savings. Its execution case depends on keeping the extra aggregates resident and reusing the coefficient reads.

## Reproduce

Use the pinned Qwen checkpoint and original public RULER assets from the [capture recipe](../../rekv-solve/directional/resident/fourth/README.md). Prompt preparation used Python 3.9.6 and the fifth-panel [pinned dependencies](../../rekv-solve/directional/resident/fifth/requirements-prepare.txt). Capture used Python 3.12.10, MLX 0.32.5, NumPy 2.5.5 and local Metal. Replay used Python 3.12.10, NumPy 2.2.6 and SciPy 1.15.3. The source receipt records the generations and hashes needed to retrieve the public inputs.

```sh
src=artifacts/rekv-solve/directional/resident
work=artifacts/rekv-followup/opportunity
rtk proxy "$prepare_python" -B "$work/fresh.py" scan --repo "$PWD" \
  --sources "$out/sources" --tokenizer "$checkpoint"
rtk proxy "$prepare_python" -B "$work/fresh.py" prepare --repo "$PWD" \
  --checkpoint "$checkpoint" --sources "$out/sources" --assets "$assets" \
  --output "$out/tokens"
prepared_sha=$(rtk proxy shasum -a 256 "$out/tokens/prepared.json" | rtk proxy cut -d " " -f 1)
rtk proxy "$capture_python" -B "$work/fresh.py" capture --repo "$PWD" \
  --checkpoint "$checkpoint" --tokens "$out/tokens" --prepared-sha "$prepared_sha" \
  --output "$out/followup"
rtk proxy "$prepare_python" -B "$work/fresh.py" verify --output "$out/followup"
sha=$(rtk proxy shasum -a 256 "$out/followup/manifest.json" | rtk proxy cut -d " " -f 1)
rtk proxy "$replay_python" -B "$src/prices.py" "$out/followup" --manifest "$sha" \
  > "$out/prices.jsonl"
rtk proxy cc -O3 -dynamiclib -ffp-contract=off "$src/risk.c" -o "$out/risk.dylib"
export REKV_RISK_LIB="$out/risk.dylib"
rtk proxy "$replay_python" -B "$work/replay.py" "$out/followup" --manifest "$sha" \
  --prices "$out/prices.jsonl" --profile 0/0 --diagnostic --young-feedback --audit \
  > "$out/replay-0-0.jsonl"
for profile in 0/1 27/0 27/1; do
  rtk proxy "$replay_python" -B "$work/replay.py" "$out/followup" --manifest "$sha" \
    --prices "$out/prices.jsonl" --profile "$profile" --young > "$out/replay-${profile%/*}-${profile#*/}.jsonl"
done
rtk proxy "$replay_python" -B "$work/report.py" --manifest "$sha" \
  --rows "$out"/replay-*.jsonl --details "$out/followup-rows.jsonl.gz" \
  > "$out/followup-summary.json"
```

The archived fifth capture can replace the follow-up directory and manifest. Use `--verify-fifth "$src/fifth"` to check named orders, pressures and byte charges. The `--young` option checks the direct guard on the original orders. The `--young-feedback` option additionally supplies the tighter pressure to the switched and live policies while keeping the initial plans frozen. Use `--audit` for the independent BF16 dense enclosure at offsets 0 and 36. Use `--audit-young-saves path/to/profile-replay.jsonl` to audit the earlier issuances. Use `--gain-ablation` on 0/0 to hold the cover and feedback constant while changing the gains. Merge those targeted receipts with `report.py --overlay`. The post-replay fixed envelope uses the original `swap_replay.py` with `--batch-orders --exact-files --reuse-moments --freeze swap-freeze.json --alt 83,16,0`, then apertures 32 and 64, and passes the three receipts to `report.py --portfolio-envelope`.

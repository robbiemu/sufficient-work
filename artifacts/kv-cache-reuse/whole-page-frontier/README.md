# Whole-page headroom in the layer-zero dictionary

This development screen asks how accurate a whole-key page summary needs to be to beat the staged layer-zero reader. It compares both groups on the same native operands and changes the group-1 key route. Group 0 and the exact local tail keep their existing bills. The baseline is the verified staged reader at pressure 0.005 with the centered value certificate. [Baseline](../centered-regions/README.md)

## Page score bounds

Divide exact value classes into pages of four or sixteen, keeping all positions of each class together. Page order follows class IDs or a balanced recursive partition of the exact pre-RoPE key vectors or value vectors. Exact pages have a round-tripped packed key payload and an aligned directory. Spatial grouping also charges the class permutation. The paid synopsis stores one BF16 pre-RoPE coordinate box per page. Native monotonic rounded products and sums move the box to each absolute position before the directed score bound. The oracle that grants exact score extrema pays the same exact key records on refinement. It sets synopsis and exact-score computation cost to zero.

On 18 native calls from six greedy development histories, ideal per-class mass intervals within a factor exp(0.05) on either side of the exact mass beat the staged control on every call with four- or sixteen-class pages. The median benefit for four classes in ID order was 316,224 B before charging an implementation of that mass synopsis. Free exact extrema won twice for four classes in ID or value order. The 16-class extrema variants had zero wins. All paid boxes lost on all 18 calls for every tested page size and grouping. [Development calls](development-pages.json.gz)

## Value centers and previous queries

Replace an unopened page by one paid BF16 value center c, a norm radius r and a lower norm floor for its original values. A mass interval [L,U] lets the centered certificate treat c as a virtual exact value while retaining the original energy floor. The omitted numerator contributes an additional residual no larger than U r. The exact-mass oracle with 16 classes in ID order closed a median of 126.5 whole pages at its largest tested proposal budget. It certified all calls and saved a median 141,120 B after charging value centers, radii, floors, exact opened pages and any additional selected V. With even free live score extrema, the same route won zero calls. The realized boxes lost on every certified call, and four call-and-setting combinations failed the directed gate after buying all available values. The center comparison grants the exact-control initial V mask and underlying RMS scale for its proposal ranking. Its final gate uses the scale enclosed by the chosen paid or granted fields. The observed deficits already include that favorable assumption. [Exact-mass grant](center-grant.json.gz) · [Score extrema](center-extrema.json.gz) · [Paid bounds](center-box.json.gz)

For the temporal check, reuse the previous query's exact mass as a favorable anchor, storing two outward Float32 endpoints per class and head. Enclose each next mass using the preserved query shift and either exact directed extrema of the score changes within each class or a paid Cauchy norm cap. The precise drift oracle won five of twelve calls with four-class pages and free state. Every one of those wins disappears when the previous state is read and refreshed. The paid norm cap closed zero four- or sixteen-class pages on these calls. [Temporal receipts](temporal-pages.json.gz)

The recurrence check scans all available earlier queries, including earlier occurrences of the current token. Across 1,386 current-query comparisons in each group from the development, fourth and fifth captures, the Cauchy radius for the best previous query was above 1,063 logits on every comparison. These numbers are certificate radii. The exact-change oracle above directly uses score differences. The result makes another sample of the same norm-only guard a low-priority extension. A different representation that preserves near-exact query-dependent mass, at a cost below the measured oracle headroom, could reopen the route. [Query recurrence, development](recurrence-development.json.gz) · [Fourth panel](recurrence-fourth.json.gz) · [Fifth panel](recurrence-fifth.json.gz)

The later pressure-0.02 staged reader lowers the baseline on all of these matched development queries. Against it the 16-class ID exact-mass center still wins 18/18 with a median saving of 125,632 B. Four-class free score extrema and free temporal extrema win just 2/18 and 3/12. No priced temporal or coordinate-box variant wins. [Stronger staged control](../growing-staged-layer0/stage-centered-0.02.json.gz)

## Reproduction

Use the pinned inputs of the [staged reader](../centered-regions/README.md) and the same Python 3.12.10 and NumPy 2.5.5 environment. Set the checkout, captured greedy tensors, verified greedy dictionary and output directory as shown in that replay. Both the certificate and the comparison ledger preserve every call, including unaccepted candidate bounds.

~~~sh
kv="$REPO/artifacts/kv-cache-reuse"
packet="$kv/whole-page-frontier"
pin="$kv/greedy-manifest.json"
base="$kv/centered-regions/planes-centered-development.json.gz"
run_page() {
  local runner=$1 name=$2
  shift 2
  rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    "$PYTHON" -B "$packet/$runner.py" "$REPO" "$pin" "$DEV_CAPTURES" "$DEV_STORES" "$base" "$OUT/$name.json.gz" "$@"
}
run_page page_screen development-pages --offset 0 31 63 --width 4 16 --layout id keys values --mode .05 .15 extrema box
run_page page_screen temporal-pages --offset 31 63 --width 4 16 --layout keys --mode temporal-extrema temporal-norm
run_page page_centers center-grant --offset 0 31 63 --width 4 16 --layout id values --mode grant --limit .01 .02 .035
run_page page_centers center-extrema --offset 0 31 63 --width 4 16 --layout id values --mode extrema --limit .02 .035
run_page page_centers center-box --offset 0 31 63 --width 4 16 --layout id values --mode box --limit .02 .035
~~~

For recurrence use `query_recurrence.py REPO MANIFEST CAPTURES STORES OUTPUT` with the corresponding [development, fourth and fifth pins](../centered-regions/README.md). Replay prices serialized 128-byte lines for a fixed sealed prefix, with resident evaluator scratch. The oracle mass fields have no implementable construction bill in this screen. [Pinned files](SHA256SUMS)

[Independent replay, repricing, and exact witnesses](review/README.md)

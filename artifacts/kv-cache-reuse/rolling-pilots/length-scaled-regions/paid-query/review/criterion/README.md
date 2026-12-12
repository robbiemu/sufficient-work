# Independent review of the paid halfspace reader

**Verdict — supports.** The [halfspace argument](../../proof.md) meets the [K criterion](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md#what-would-settle-it) as a constructive upper bound. For any nonempty append-only cache of finite 128-coordinate BF16 keys and values, and a fixed number of such query heads, the [corrected proof](../../proof.md) bounds the actual FP32 vectors against real dense attention on the same inputs. The Euclidean error on each head is at most 3.6% of that head’s original attention-weighted value RMS, simultaneously and deterministically. This includes zero RMS and queries chosen from previous outputs.

## What I checked

The odd threshold coordinate removes all integer ties. Only vertices in the query's closed sample cell can enter the witness. A mixed child then charges every row to a pair with opposite strict signs and no sampled separator. The pair tests limit their union to half the node. With the stated fanout, the recursion multiplier is below \(2^{-0.073998}\). The writer rejection bound conditions on at most \(2D\) sample positions. The exhaustive branch costs \(m^{s+1}\) times polylogarithmic work at most, offset by its probability bound \(m^{-(s+1)}\).

The bound includes the directory, full node records, simplex search, growing addresses, leaves, 530 maximum probes and up to \(96p\) further range calls per head. Charging repeated accesses separately still gives \(o(n)\) bit work and aligned 128 B lines versus \(512n\) dense bytes. Index storage is \(O(n\log(n+1))\) bits. Append work is polylogarithmic in expectation amortized over a prefix. One carry may rebuild everything.

I traced [the head](../../bucket.py) through [the coefficient and rounding routines](../../../dyadic/terminal.py). Count and signed-sum differences implement half-open bins exactly. The deficit bound includes skipped tails. Splitting relative and additive deficits, centering, and applying nearest-word optimality gives a factor below 0.03521. The reader needs no RMS oracle or random dense exit. A checker can replay the query on the trusted, checked publication at the same asymptotic cost. The returned diagnostic dictionary omits the signed sums.

## A correction and its regression

[The independent fixture](check.py) publishes eight rows with first key coordinate \(-1/8,0,+1/8\) of multiplicities \(3,1,4\). A common second coordinate is maximal BF16. Sampling the endpoints gives nine vertices. Adding the middle gives eleven. Both pass. At first query coordinate 1, the first bin threshold after common-coordinate removal is 1 in integer units. The first witness straddles the zero row's plane. The second resolves that row directly. Replacing one positive row by a second zero makes the endpoint sample fail.

Across nine queries each publication matched 7,474 direct range replies and all independently rounded words. I counted **ten versus zero** logical descents on mixed rows. This fixture uses a legal theorem cutoff below eight. The [packed implementation](../../range_tree.py) would scan an eight-row leaf. One query exhausted all 3,218 calls and omitted four rows. I also checked both signs of the halfway mean \(2^{-150}\) and zero RMS. The script uses 110-digit decimal dense comparisons as diagnostics. The proof supplies the bound.

I also reran [the packed suite](../../check_tree.py) against its [five saved cases](../../evidence/tree.json). Both 4,096-row single-varying-coordinate builds charged 354,944 B against 2,097,152 dense bytes. With all 128 coordinates varying, the 128-row case charged 65,920 B against 65,536. These are synthetic backing bills.

The original statement overstated invariance of actual costs. I verified that reversing only the corrected wording about writer randomness recovers the original SHA-256.

| File | SHA-256 |
| --- | --- |
| Original proof | `39517db063308e6bad58977c816927baf8311d1eb38080e87b0c5b3365f70004` |
| Reviewed proof | `ee6e6fbf8010fa8510e5ae33eb4bf0cf2eddf46edada0f32b6122ebc322ff188` |
| Reviewed head | `b267c07e55e30530041ac9946f8481302f81ce23b51837bd8dcc72309903a1d5` |

From the repository root with assertion-enabled CPython 3.12.10 and NumPy 2.5.5, run

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/review/criterion/check.py" "$P"
~~~

## Scope

The literal full-dimensional node includes at least \(2^{129}\) cube corners. I tested a small oracle, without implementing that scale or measuring latency. Even a distinct-key dictionary has a finite ceiling at fixed BF16 precision. The geometric bound has independent content because its range step also accommodates growing polylogarithmic integer precision. The FP32 proof uses the BF16 lattice.

Purchased sums may account for every value while every raw row stays unread. This gives neither a [K3 ordinary-mass result](../../../../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) nor [Li’s missed-hit certificate](https://arxiv.org/html/2610.24991v1#A1.SS9). Can an exact range implementation on low-dimensional native blocks repay its metadata and repeated probes at measured lengths?

# Independent review of ordered postings and the length-scaled grid

I used checkout `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` and the SmolLM3 L17 capture `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. I reviewed the original `ordered.md` at SHA-256 `5e20cacbdd5ddae402512db00f3090ed8bc386f1e1a029bd516aee7ef44e203f` and `scaled.md` at `e46883d66900035e9bb4928a42469541a509592c3a06cada6f2a005c33e92422`. The installed notes clarify the finite threshold schedule, sign alphabets and growing word charges from this review.

**Trace checks.** All five JSON receipts reproduced byte for byte. Using a separate BF16 decoder, a checked integer dot lattice (2^{-41}), independent rank and weak-dual computations and outward-rounded log thresholds, I obtained the following key-byte lower bounds, including the exact suffix.

| Lower bound or comparator | Offset 0 | Offset 383 |
|---|---:|---:|
| Maximal-run pivot, direct key rows | 4,059,392 | 4,297,472 |
| Maximal-run pivot, plus four-byte sequential postings | 5,247,944 | 5,524,664 |
| Maximal-run final cut, uniform 1, with postings | 7,195,676 | 7,324,716 |
| Dyadic final cut, actual tape, 128 B per terminal | 3,623,936 | 3,500,672 |
| Dyadic final cut, actual tape, 512 B per terminal | 4,387,584 | 4,485,632 |
| Paid split 2+1+1 | 3,609,984 | 3,418,240 |
| Paid signed | 4,611,840 | 4,534,272 |

Each final cut uses the first-entry Bennett stopping levels from the published Li grid. The dense reference and split receipts agree on both level vectors and their 514 and 317 union rows. After (r) arbitrary paid deletions, the remaining maximum in each signed coordinate is at least its original rank (r+1), and the smallest remaining shared mark is at most its original increasing rank (r+1). A passing parent box with its minimum mark gives a passing box on each nonempty child intersection. This proves the additive child raw floor and min-plus recurrence for a shared dyadic terminal partition. I checked it against exhaustive deletion subsets and exact partition costs on 96 eight-row examples. The four-byte dual also assumes physical sequential prefix entries in a separate array. The 128-byte dyadic floor exceeds split by 13,952 and 82,432 B. Both literal 512-byte dyadic floors lie below signed. Per-row packed layouts, free inherited records and joint-coordinate support require their own accounting.

**Association witnesses.** Replay validated 4,053 and 3,604 disjoint pairs. For the five supplied concrete pairs at each endpoint I independently exchanged the actual BF16 fields, recomputed every affected head dot, preserved all four pivots, and checked strict old-miss and new-hit predicates at 90 decimal digits. Each witness forces at least one added hit on a completion with the same pair/ancestor coordinate multisets. A changed adaptive stop would itself change the transcript. These alternatives need only be valid finite operands. They do not establish a decoder-reachable alternative or a whole wire line per pair.

**Conditional positive cases.** The signed coordinate cap has pointwise score error at most the stated residual width. Best-first pivot candidates have true weight at least (e^{-\Delta}). The rank-tip sum grows by at most two by counting superlevel ranks, and the common forward/reverse refinement preserves shared marks under a rank permutation fixed before the call's randomness. Charge changing-level arithmetic and terminal failed gap trials, or fix the grid size. The 4,096-row fixture agrees with all 644 binary64 and real-exponent masks on its addressed tape, with a minimum hot-row log margin greater than 0.00076. Its 3,840 query K bytes and 2,097,152 posting bytes refer respectively to the query and the posting store. The separate raw pool takes 1,048,576 B.

The finite-BF16 score-span lower bound establishes linear expected explicit IDs for the original unit initial threshold in ideal arithmetic. The changed schedule (n2^{-j/4}) gives a different exact shared sampling law. With both keys and values restricted to the signs, the two paid opposite window keys certify the pivot. At (j=76) the union is exactly iid Bernoulli `524288/n`. The Bernstein exponent (2048/145), simultaneous two-head budget, ratio perturbation, BF16 rounding and final bound (4331/96256<0.05) check. The fixed-level statistical guarantee issues on every tape for supported inputs with (n>524288), including empty unions. The 64K case takes the specified fallback. Gap cutpoint refinement gives logarithmic expected fresh bits per gap and polynomial-in-logarithm bit work. A growing count or handle requires (O(\log n)) metadata bits. The separate exact-pivot lower bound holds when free marginals cover complete pairs and aligned ancestors, and each paid record can distinguish only boundedly many pairs. I tested all 31 alternatives across lengths 2 through 32, including their stable posting identities.

**Reproduction.** From the checkout root, set `PYTHON` to the pinned assertion-enabled interpreter and run the [posting packet commands](../ordered.md). Set `POSTING` to this review's parent and `ARCHIVE` to the authenticated NPZ. The independent address check's installed version accepts paths as arguments. The two endpoints and the structured examples support the scoped bounds. Held-out p95, a native numerical issuer for arbitrary keys, and the general K3 ordinary-mass criterion remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy "$PYTHON" -B "$POSTING/review/check.py" "$POSTING" "$ARCHIVE"
rtk proxy "$PYTHON" -B "$POSTING/review/check_fixtures.py"
~~~

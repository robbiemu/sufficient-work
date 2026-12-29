# A shared mask fitted to 87 circulant parity constraints

On the [designed width-128 scalar layer](layer.md), one fitted mask gave the same squared relative error $1.61432\cdot10^{-5}$ on all 5,500 held-out outputs. The median fit took 0.285 ms. Both random searches bracketed that cost between two and four additional masks. All gates in the [local plan](bench-plan.md) passed. The comparison addresses [H2](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) on this synthetic bank. The circulant is invertible and nonorthogonal. The comparison within its mask family and the comparison across transforms answer different questions.

## One row and one failure

On the fourth held-out triple $(1,10,125)$ the input on indices $(0,1,10,125)$ is $(-9,700,700,-840)/2240$. The fitted signs there are $(+,+,-,+)$, so their product agrees with the negative label. For width and group size 128, let $M$ be the peak after transforming the integer input with the unnormalized sign matrix. Let $L$ be the dot product of the clipped activation codes with the signs of the compensated weight. The W1A4 output is $9ML/D$, where $D=70\cdot128\cdot2240$. Here $M=2249$. The fit gives $L=-4$, plain circulant gives $+4$, and Walsh gives zero. Against the reference numerator $-80640$, the three errors in units of $1/D$ are $-324$, $161604$ and $80640$ respectively.

Consistency matters. Change the labels of the four supports specified in the plan to have negative product. Each index occurs evenly, so every mask gives positive product over the four equations. Enumerating all 32 assignments after fixing the global sign gives either one or three severe errors on those four inputs. This regression uses a separate bank.

## Frozen fit and evaluation

The [implementation](bench.py) builds calibration from the first 87 lexicographically independent supports. It fits the mask by binary elimination on the numerical inputs. The untransformed weight is $e_0$. All selectors share the same dense scorer, a one-bit weight grid $\{\pm1/\sqrt{128}\}$ and activations rounded to nearest even at step $9/70$ of the group peak, clipped to $[-7,7]$. Every search includes plain and takes the earliest minimum of the calibration output SSE. Search seeds 601 through 615 share one bank and use matching random prefixes across budgets and transforms.

The [receipt](bench.json) freezes all winners before held-out operands are created. The fitted mask is `9840200ab0208029092a0e00a222c4a8` with bit zero first and a one denoting a negative sign. Its held-out SSE was $1.43331\cdot10^{-6}$ on reference energy $0.08878747$. The table gives normalized SSE (SSE divided by reference energy), nearest-rank p99 and maximum of individual squared relative errors, and counts strictly above 1%. Ranges span all 15 seeds. Repeating a winning mask reuses its held-out score. In total there were 49 distinct transform and mask pairs.

| Transform and rule | Median ms | Normalized SSE | p99 | Maximum | Severe rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Circulant fit | 0.284875 | 0.00001614 | 0.00001614 | 0.00001614 | 0 |
| Circulant plain | 0.192625 | 1.98834 | 4.01609 | 4.01609 | 2,723 |
| Circulant + 1 | 0.243708 | 1.92554–2.04310 | 4.01609 | 4.01609 | 2,637–2,798 |
| Circulant + 2 | 0.283042 | 1.92554–2.04821 | 4.01609 | 4.01609 | 2,637–2,805 |
| Circulant + 4 | 0.372667 | 1.92554–2.03434 | 4.01609 | 4.01609 | 2,637–2,786 |
| Circulant + 8 | 0.558500 | 1.95840–2.05186 | 4.01609 | 4.01609 | 2,682–2,810 |
| Circulant + 16 | 0.910791 | 1.95840–2.05186 | 4.01609 | 4.01609 | 2,682–2,810 |
| Circulant + 32 | 1.615792 | 1.95986–2.04164 | 4.01609 | 4.01609 | 2,684–2,796 |
| Walsh plain | 0.119792 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 1 | 0.171334 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 2 | 0.216625 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 4 | 0.297792 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 8 | 0.484125 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 16 | 0.836375 | 1.74813 | 48.55103 | 81.57960 | 5,500 |
| Walsh + 32 | 1.546791 | 1.74813 | 48.55103 | 81.57960 | 5,500 |

All 90 Walsh searches chose plain. Only calibration triple $(3,4,7)$ has XOR zero, and plain already has its preferred parity. In 79 searches the minimum was tied. In contrast, 13 of 90 circulant searches had a tied minimum. The circulant search winners have lower p99 than Walsh but higher aggregate error. The fit beats both on both metrics. The triple supports are disjoint between calibration and evaluation, while the latent rule, coordinates and weight are shared. The supports explicitly favor this circulant. The test gives no evidence for an unplanted bank or a learned model.

## Accounting and replay

On an arm64 Darwin CPU with Python 3.12.16 and NumPy 2.5.4, the run used single-thread numerical library settings, one warmup per arm and 225 measured trials in rotating order. Each trial starts with numerical operands and constructs the transform. It computes the reference and the dual from scratch, including a dense solve for each circulant arm. It charges candidate generation or fitting, all scores and selection, then a fresh winning score. The four fit phase medians were 108.250, 90.584, 44.084 and 42.000 microseconds respectively. The gate compares medians of total times to the two eight-draw medians. Timing differences of a few microseconds may reverse on replay. Data and word design, support enumeration and splitting, process startup, receipt writing, theorem checks and held-out scoring are outside these times. This comparison measures these dense implementations on one machine.

The dense binary64 products use integer-valued operands after canceling the two normalizations. The rounded activation codes are checked against exact fractions at every possible magnitude and peak, plus signed ties. Dual signs are checked by a separate rational solve. Calibration scores are sums of integer squared residual numerators, with a worst-case sum bounded by $5500(9\cdot2249\cdot7\cdot128+80640)^2<2^{63}$. Replay checks hashes over every candidate and its row residuals, recomputes decisions, compares direct predictions with the parity formulas, and checks positive phase times summing to the recorded totals. It cannot authenticate elapsed times.

Run `python3 -B artifacts/h-circulant/bench.py --check` from the repository root with NumPy. Add `--json` for all scores. For a fresh run use `--fit PATH` with a new file, then `--check PATH`. The plan and program hashes are pinned in the receipt.

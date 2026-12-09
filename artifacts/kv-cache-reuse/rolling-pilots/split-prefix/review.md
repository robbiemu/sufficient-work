# Independent review of the split key prefix

The 2+1+1 layout reproduces the first-entry, heavy, sample-union and adaptive-stop transcript of the original paid reader on both SmolLM3 PG-19 64K L17 G0 endpoints. Independent paid replays of both the split reader and the signed comparator also match the modeled key charges and earn the same transcript at every offset in the frozen 22-call development schedule.

| Offset | Split key bytes | 3+1 key bytes | Signed key bytes | Split saving against signed |
| --- | ---: | ---: | ---: | ---: |
| 0 | 3,609,984 | 3,993,088 | 4,611,840 | 1,001,856 |
| 383 | 3,418,240 | 3,837,440 | 4,534,272 | 1,116,032 |

## Checkpoints, bounds and pivot

The 4608 B base seal has a 512 B pair of extrema and 128 two-bit rows of 32 B each. The third- and fourth-plane lines each cover eight rows. The third bit reassembles the original three-bit code. Its directed box reproduces the original rank box exactly. The two-bit box uses the enclosing cuts at twice the prefix index. The fourth level uses the existing midpoint. Intersecting each later score cap with the earlier cap preserves a directed upper bound and makes the cap sequence monotone.

Each rank record takes at most 256 B because each of its 128 finite BF16 ranks needs at most 16 bits. The relative checkpoint in a 128-row seal fits in uint16 because even the full padded seal occupies at most 32,768 B. Checkpoint j stores the start of row 8j relative to that seal's rank-page base. A line holds 64 checkpoints, covering 512 rows. Opening a record buys its third-plane and checkpoint lines. The reader sums only the recovered widths in its band and pays every rank line intersecting the nonempty half-open byte range. Rank decoding uses the recovered three-bit box.

The synthetic audit enumerated the finite BF16 ordinals independently, including both signed zeros, and derived every addressed width and checkpoint on six seals. It checked score caps against exact integer BF16 dots and decoded 778 shuffled or repeated IDs, including 504 records spanning rank lines. It covered zero-byte rank records, a checkpoint line transition at row 512, and finite BF16 extrema and subnormals.

The paid pivot puts second- and third-depth caps in one descending best-first queue. A cap below the funded incumbent can be pruned, while equal caps are kept. Tail and retained exact rank witnesses provide the incumbent. At offsets 0 and 383 the pivot obtained 6 and 17 exact sealed witnesses and paid 9,088 and 16,256 B for third-plane lines, 256 and 384 B for checkpoints, and 1,408 and 4,736 B for rank lines. Those costs are charged in the in-call unions. An independent directed recomputation matched the paid third-, fourth-, checkpoint- and rank-line hashes and the exact row mask on all 22 queries. The terminal third-plane predictions included every line bought during pivots.

The paid split reader uses the writer's byte streams, the purchased tail, the generated clock tree and retained data from funded reads. It earns each stop with its own traversal. Completed tape, dense key scores, saved stopping levels and comparator receipts are consulted in the split reader's audit after the paid walk. The dense witness checks common shifts, every reached threshold event and heavy set, raw words and sampled outputs. The signed comparator independently earns its stops against the same inputs, clock tape and threshold rule. Its dense witness enters only the assertions, and its sealed V norm is the shared precomputed norm charge in the byte model.

## Publication and schedule

All 22 paired paid comparisons favor the split reader. Aggregate split and signed query K are 77,077,248 and 100,522,240 B. The actual paired readers therefore give 23,444,992 B gross query saving, with p95 of 3,880,608 and 4,752,128 B. The second- and third-depth split adds 16,640 B of checkpoint publication relative to 3+1 across the four seals. I independently reconstructed the four resident extents and the issued write and prior-line-read charges from both writers' metadata. After publication the saving is 20,977,792 B for fused writes, 20,977,920 B with the unbuffered directory model, and 4,233,472 B when the candidate alone rereads the same incoming raw K. Common V, original tail operations and norm charges cancel on the matched queries.

On the already-screened Qwen3 RULER 32K L13 G0 control, all 22 analytic margins are negative, totaling −17,299,968 B. Independently running both paid readers at offsets 0 and 383 confirmed losses of 493,952 and 889,088 B. Both reproduced the control's analytic charge and earned transcript.

## Scope and boundary case

The measurements count unique persistent lines with in-call retention. In the measured development endpoints, adaptive envelope checks increased from 36,356 and 29,552 to 100,485 and 96,886. The modeled scratch round-trip increased from 38,872,578 and 37,343,584 to 47,150,770 and 45,992,048 B. These figures omit actual spills, repeated decoding from retained buffers, the new pivot heap and writer repack temporaries. Throughput and device traffic remain unmeasured. The replay verifies exact-candidate sample recovery on the stated captures. K3's ordinary unopened attention mass criterion and a deployed emitted-output guarantee require separate evidence.

The inherited sparse implementation assumes the exact-dot pivot also gives the greatest nominal floating score. A finite BF16 counterexample puts +2^100, +3 and −2^100 at dimensions 0, 1 and 3 of the first sealed row, zeros elsewhere, a +2 tail row and an all-ones query. The integer dot check chooses the sealed row, while the nominal replay computes zero there and 0.17677669529663687 for the tail. The frozen panels passed the matched transcript and shift checks. A generic paid interface needs an explicit policy for pivot overlap and a no-stop fallback that opens remaining rank records and maintains already paid line unions. Keep the pure paid walk's inputs to the serialized layout, query, tail, V accessor and tape identity. Run archive and expected-transcript checks in a separate verifier. Apply a consistent directed exact-shift and emitted-word rule for dense completion.

## Reproduction

The review used base revision `2e303809` and the development NPZ with SHA-256 `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. An unmodified copy of the original `paid.py`, `screen.py` and `cadence.py` reproduced the frozen endpoint and cadence receipts byte for byte. The archived scripts use portable paths and preserve the data, comparison, and byte rules. [Installed reproduction commands](README.md#reproduce)

The split receipt from the 22-call paid replay has SHA-256 f046df15170e1735427bc5da69f9246580c60ad73000dd114e5aba11e50897c9. The corresponding signed receipt has SHA-256 6f43999db4c440540a1f6bdb2f717f01c1458e47fa07d5635ee935a05df56ff0. The two paid Qwen3 receipts are in an object with SHA-256 42181f368c4042ea25499aa270ea5228dea37646879d85f27175be24b251bf8b.

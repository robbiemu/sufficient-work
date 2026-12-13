# Independent Qwen reader review

**Supported within the reported scope.** I checked the [eight-bit comparison](https://github.com/robbiemu/sufficient-work/blob/b2b8b29e785c4f17bef5d6ee827acde73e188201/records/590a2555-956e-4748-b129-00cbdcde987a.md) and [two-seal continuation](https://github.com/robbiemu/sufficient-work/blob/b2b8b29e785c4f17bef5d6ee827acde73e188201/records/e1ba11dc-d349-4e06-ace8-4236b412e619.md). Across 32 positions in one dense teacher-forced Qwen3-0.6B history and two heads of one KV group in each of three layers, fixed eight-bit caps cost 300,381,440 B for ordinary mass and 328,256,000 B for RMS. These totals include construction from empty and cold backing transfers. They save 45,032,576 B and 38,405,504 B against immediate append full K. Every method adds 25,618,944 B for common input and output.

The [standalone check](qwen-audit/audit.py) used the deposited BF16 arrays, 3,264 address streams, selected frame sizes and append bodies to reconstruct 960 cold bills and the primary construction totals. It checked 1,920 integer gates, deduplicated purchases, the three full-K issuers’ matching value purchases and outputs, and all 245,760 FP32 words against a binary64 dense diagnostic. The [cold reader replay](qwen-audit/reissue.py) matched opening, paid and retained order, stopping fields, source bills and every emitted word on both requests at four calls, including layer 27 immediately before and after seal 129.

## The two stopping requests can disagree in either direction

[Integer enclosures](qwen-audit/cross.py) independently recover the exponential ticket floors and check all 512 emitted words against exact rounding midpoints on these four eight-bit head outputs. [Full intervals](qwen-audit/cross.json)

| Layer, position, head | Request | Retained rows | Original mass outside retained set | Actual error / original weighted RMS |
| --- | --- | ---: | ---: | ---: |
| 27, 16580, 1 | Ordinary | 81 | 2.202574–2.202575% | 5.824447–5.824448% |
| 27, 16580, 1 | RMS | 784 | 0.675612–0.675613% | 1.714009–1.714010% |
| 13, 16569, 1 | Ordinary | 3,689 | 2.188780–2.188781% | 0.584361–0.584362% |
| 13, 16569, 1 | RMS | 3,135 | 2.729623–2.729624% | 0.732838–0.732839% |

Both requests pass their own gate. A claim about both properties on the same execution would require further evidence.

## The p95 depends on the unit

In a [post hoc check](qwen-audit/cold_tail.py) of joint cold backing bytes, eight-bit caps beat immediate append full K in 85 of 96 ordinary pairs and 88 of 96 RMS pairs. Nearest-rank p95 across layer calls was higher for eight-bit caps. Summing all three selected layers first gave eight-bit caps a win at every position. [Exact costs](qwen-audit/cold_tail.json)

| Unit | Ordinary cap8 | Ordinary append | RMS cap8 | RMS append |
| --- | ---: | ---: | ---: | ---: |
| 96 layer calls | 4,029,952 | 3,900,288 | 4,172,928 | 3,978,624 |
| 32 three-layer sums | 10,131,968 | 10,714,240 | 10,502,912 | 10,991,744 |

## Verification limits

From `artifacts/kv-cache-reuse/li-k-search`, run each linked script with assertion-enabled `python -B`. The CPU checks used Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12. Both accounting entry points, both independent lifecycle checks, the synthetic fixtures and boundary checks, overlap, continuation evidence list, wrapper regression and deposited Decimal witness reproduced byte-for-byte.

I did not regenerate the original PyTorch forward, the full issuer matrix or the whole-prefix delivery frames. Exact frame extraction requires zlib 1.3.2. The native capture command checks AVX512, Python and package versions, and compares a manifest including the Linux kernel and libc string. Registration and capture are linked by hashes within the deposit. Their public Git history provides no separate timestamp for the freeze. The comparison supports finite K certificates under trusted serial publication. These linear scans establish neither sublinear discovery nor hardware latency, approximate-output feedback, or the separate pinned-trace K3 result.

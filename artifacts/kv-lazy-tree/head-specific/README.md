# Indexed ordinary mass and shared attention samples

A single append-only bank supports two different guarantees. The deterministic reader certifies the true ordinary mass outside the opened rows and can certify weighted-RMS output error. The randomized reader recovers Li’s sampled sets with shared marks under adaptive stopping. Both results name the dimensionality, finite representation and scope of the bank. [K3 settlement criterion](../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Li §7 and Appendix A.9](https://arxiv.org/html/2610.24991v1#S7)

## Ordinary mass with a stricter comparator

With an addressable proxy between each true weight and κ times that weight, open the leaf containing the greatest remaining proxy. If an exact comparator leaves at most η/κ ordinary mass after (k) row reads, the new reader needs at most (k) whole-leaf openings. Use the sum of the opened exact weights and the upper proxy mass of the unopened complement to certify η. The retained-row normalized output attains weighted-RMS error at most (sqrt{eta/(1-eta)}). Setting η to 1/401 certifies 5% output error. A rational, append-only integer bank permits κ arbitrarily close to one on a specified bounded (r)-dimensional query family, with an explicit publication cost. The independent-interval example needs linearly many exact reads if one compares at the same tolerance without this margin. [Deterministic proof](ordinary.md) · [Integer bank and margin](margin.md)

On an appendable signed scalar key sequence, live heads can move anywhere in ([3/4,1]) and ([-1,-3/4]). Up to four comparator rows suffice for each head at every prefix from 128 onward. An exact replay checks 11,526 prefix and head pairs. The independent proof also supplies a variant with distinct rational background keys. On ordinary-sparse inputs the resulting total normalized weight bounds the expected union of Li’s samples for a fixed grid with a positive last threshold. The earlier hot/uniform construction exhibits the converse boundary. [Growing witness and arithmetic](ordinary_check.py) · [Independent review](review/README.md) · [Hot/uniform separation](../mass-only/proof.md)

## Per-head proposals with shared marks

Independent proposal clocks give each head its own anchor tree. In the exact reveal, an unresolved row’s first proposal conditions the common mark on the full previous request history. A rejected proposal resolves the mark to the remaining upper interval, and later requests reuse that mark even when their own head does not propose the row. This reproduces the ideal adaptive shared-mark transcript in law. A region that has already yielded a true hit can change which thresholds later heads request. The extra event is charged explicitly in the expected distinct-read bound, without a multiplicative number-of-thresholds factor. The proof prices the pivot for the grid starting at one and states which temporary state and fallback terms require separate accounting. [Shared-mark proof](proof-v3.md) · [Exact adaptive transcript test](check.py) · [Independent transcript and shadow audit](review/README.md)

The result concerns query-indexed candidate retrieval and deterministic certificates in a named structured regime. Native byte and timing measurements require the query bank to be attainable on the actual operands. Fixed historical score bands and low-rank query fits on Qwen do not supply that regime on the tested panels. [Native rank and cap diagnostics](native-frontier/README.md)

The proofs build on the prior [shared clock and sum-only bound](../mass-only/proof.md). Coordinated shared seeds and output-sensitive sampling with probabilities already supplied have separate antecedents. [Cohen and Kaplan](https://arxiv.org/abs/1206.5637) · [Yi, Wang and Wei](https://arxiv.org/abs/2305.18785)

## Reproduce

Run from this directory. The tests use Python’s standard library.

```sh
rtk proxy python3 -B check.py
rtk proxy python3 -B ordinary_check.py
rtk proxy python3 -B margin_check.py
rtk proxy python3 -B review/verify.py
rtk proxy python3 -B review/ordinary_verify.py
rtk proxy python3 -B review/margin_verify.py
```

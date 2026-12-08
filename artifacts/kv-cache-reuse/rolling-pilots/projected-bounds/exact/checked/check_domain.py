#!/usr/bin/env python3
"""Reproduce the wrapped pivot, then exercise the checked reader domain."""

import argparse
import math
from pathlib import Path
import sys

import numpy as np


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def bf16(matrix):
    words = (np.asarray(matrix, dtype=np.float32).view(np.uint32) >> 16).astype(np.uint16)
    check(np.array_equal(matrix, reader.prior.decode(words)), "fixture must be exactly BF16")
    return words


def single_query(value):
    matrix = np.zeros((1, reader.D))
    matrix[0, 0] = value
    return reader.prior.decode(bf16(matrix))


def expected_error(operation, text):
    try:
        operation()
    except reader.ReaderDomainError as exc:
        check(text in str(exc), str(exc))
    else:
        raise AssertionError(f"expected ReaderDomainError for {text}")


def published(basis, widths, words):
    record = reader.Records(basis, widths)
    record.write(words)
    return record


def check_full_completion():
    from exact_slack import load_file
    import kv_cert_intervals as iv

    pilots = Path("artifacts/kv-cache-reuse/rolling-pilots")
    dense = load_file("existing_completion", pilots/"bound-slack/approximate/approximate_slack.py")
    dense.p = reader.wire
    dense.iv = iv
    dense.gate = load_file("existing_gate", pilots/"directed-sampled-output/gate.py")

    query = single_query(2**50)
    query[0, 1] = 1.
    words = np.zeros((2, reader.D), dtype=np.uint16)
    words[:, 0] = 0x5880  # +2**50
    words[1, 1] = 0x4180  # +16
    value = np.zeros_like(words)
    value[:, 0] = [0x3f80, 0xbf80]  # +1, -1
    keys = reader.prior.decode(words)
    estimate = query @ keys.T / math.sqrt(reader.D)
    check(estimate[0, 0] == estimate[0, 1], "dense nominal scores should tie")
    lo,hi = iv.exp_bounds(*iv.scores_shifted_exact(query,keys))
    check(hi[0, 0] < 0.25 and lo[0, 1] == 1., "exact shifted weights should separate")
    try:
        dense.full_completion(query,words,value)
    except AssertionError:
        print("Existing full_completion rejected a finite-BF16 large-common-offset example.")
    else:
        raise AssertionError("the existing nominal dense result should fail its exact certificate")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", action="store_true")
    args = parser.parse_args()
    if args.original:
        sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    global reader
    import physical_rows as reader

    unit = np.eye(reader.D, dtype=np.int64) << 9
    widths = np.full(reader.D, 2, dtype=np.int64)
    words = np.zeros((reader.wire.PAGE+1, reader.D), dtype=np.uint16)
    words[:-1, 0] = 0x4280  # +64
    words[-1, 0] = 0x3f80   # +1 suffix
    query = single_query(2**33)
    pool = words[:-1]
    record = published(unit,widths,pool)
    if args.original:
        caps = reader.Reader(record,query)
        keys = reader.wire.RawKeys(query,words,len(pool))
        _,_,winners = reader.choose_pivot(keys,caps)
        page = float(caps.pages[0, 0])
        row = float(caps.block(0)[0][0, 0])
        check(page == row == math.ulp(0.) and winners == [len(pool)],
              "original reader should have wrapped both caps and skipped the true maximizers")
        print(f"Original page and row caps {page!r}, winner {winners[0]}, true score {2**39/math.sqrt(reader.D)}.")
        return

    expected_error(lambda: reader.Reader(record,query), "signed page cap")
    expected_error(lambda: reader.answer(record,None,query,None,None,
                                         {"m": len(pool), "n": len(words)},None,None,None),
                   "signed page cap")
    expected_error(lambda: reader.Reader(record,single_query(2**21)), "signed row midpoint or support")
    expected_error(lambda: reader.Reader(record,single_query(2**34)), "remainder subtraction")
    expected_error(lambda: reader.Reader(record,single_query(2**35)), "query exceeds")
    non_bf16 = single_query(1.)
    non_bf16[0, 0] += 2.**-20
    expected_error(lambda: reader.Reader(record,non_bf16), "native BF16")

    bank_overflow = unit.copy()
    bank_overflow[0, 0] = 32768
    expected_error(lambda: reader.Records(bank_overflow,widths), "signed int16 lattice")
    bad_widths = np.full(reader.D, 255, dtype=np.uint8)
    expected_error(lambda: reader.Records(unit,bad_widths), "width must be an integer")
    expected_error(lambda: reader.Records(unit,np.zeros_like(widths)), "byte-aligned")

    baseline = (record.m,bytes(record.rails),bytes(record.codes),record.global_grid(),record.history.copy())
    for word,message in ((0x7f7f,"native key exceeds"),(0x0001,"off its fixed dyadic lattice"),
                         (0x7f80,"nonfinite"),(0x4400,"signed int16 page rails")):
        invalid = pool.copy()
        invalid[0, 0] = word
        expected_error(lambda: record.write(invalid), message)
        check((record.m,bytes(record.rails),bytes(record.codes),record.global_grid(),record.history) == baseline,
              "rejected publication changed records")

    projection = np.full((reader.D,reader.D), 32767, dtype=np.int64)
    too_wide = pool.copy()
    too_wide[0, 0] = 0x4a80  # +2**22
    expected_error(lambda: published(projection,widths,too_wide), "publication projection exceeds")
    zeros = np.zeros_like(pool)
    near_singular = unit.copy()
    near_singular[:2,:2] = [[16384,16383],[16385,16384]]
    ill = published(near_singular,widths,zeros)
    expected_error(lambda: reader.Reader(ill,single_query(2**26)), "query coefficient exceeds")
    expected_error(lambda: reader.Reader(ill,single_query(2**15)), "coefficient reconstruction")
    singular = published(np.zeros_like(unit),widths,zeros)
    expected_error(lambda: reader.Reader(singular,query), "coefficient solve")

    slanted = np.kron(np.eye(reader.D//2,dtype=np.int64), [[32767,32767],[32766,32767]])
    opposite = np.broadcast_to(np.tile([0x4600,0xc600], reader.D//2), pool.shape).astype(np.uint16)
    rem_record = published(slanted,widths,opposite)
    rem_query = reader.prior.decode(bf16(np.full((1,reader.D), 2.**-14)))
    expected_error(lambda: reader.Reader(rem_record,rem_query), "signed native remainder bound")

    admissible = pool.copy()
    admissible[:,0] = 0x43ff  # +510
    admissible[1::2,0] = 0xc400  # -512, the signed lower rail boundary
    mixed_widths = np.zeros(reader.D, dtype=np.int64)
    mixed_widths[:2] = [7,1]
    signed = published(unit,mixed_widths,admissible)
    queries = np.concatenate([single_query(1.),single_query(-1.)])
    caps = reader.Reader(signed,queries)
    all_caps = np.concatenate([caps.block(i)[0] for i in range(len(pool)//reader.wire.LEAF)],axis=1)
    count,winners = reader.audit_exact_word_caps(reader.prior.decode(admissible),queries,all_caps,len(pool))
    check(count == 2*len(pool) and winners == [0,1], "signed boundary failed its exact integer check")
    print("Checked publication, page, row, coefficient, and remainder boundaries.")
    if __debug__:
        check_full_completion()


if __name__ == "__main__":
    main()

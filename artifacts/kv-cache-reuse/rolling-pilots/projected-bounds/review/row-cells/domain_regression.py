"""Check rejection boundaries and a nominal-pivot cancellation on the guarded implementation."""
import json
import math
import sys
from pathlib import Path

import numpy as np

packet, output = map(Path, sys.argv[1:])
sys.path.insert(0, str(packet))
import physical_rows as physical


def packed(values):
    return (values.astype("<f4").view("<u4") >> 16).astype("<u2")


def refused(call):
    try:
        call()
    except physical.ReaderDomainError as exc:
        return str(exc)
    raise AssertionError("domain guard was not reached")


def main():
    D, N = 128, 128
    basis = 512 * np.eye(D, dtype=np.int64)
    widths = np.full(D, 2, dtype=np.int64)
    rail_words = np.zeros((N,D), dtype=np.uint16)
    rail_words[:,0] = 0x4280
    records = physical.Records(basis,widths)
    records.write(rail_words)
    small_query = np.eye(1,D)
    snapshot = physical.Reader(records,small_query)
    before = (records.m,bytes(records.codes),bytes(records.rails),records.global_grid(),len(records.history))
    errors = {}
    for name, word in (("subnormal", 1), ("infinite",0x7f80), ("NaN",0x7fc0),
                       ("negative_int64_min_K",int(packed(np.array([-2.**40]))[0])),
                       ("unrepresentable_page_endpoint",int(packed(np.array([512.]))[0]))):
        adverse = rail_words.copy()
        adverse[0,0] = word
        errors[name] = refused(lambda: records.write(adverse))
        assert before == (records.m,bytes(records.codes),bytes(records.rails),records.global_grid(),len(records.history))
    for name, value in (("query_off_grid",2.**-30),("negative_int64_min_q",-2.**35),
                        ("infinite_query",math.inf),("overflowing_page_product",2.**33)):
        q = small_query.copy()
        q[0,0] = value
        errors[name] = refused(lambda: physical.Reader(records,q))
    errors["singular_basis"] = refused(lambda: singular_record_query(rail_words,widths))
    invalid_widths=widths.copy()
    invalid_widths[0]=8
    errors["eight_bit_coordinate"] = refused(lambda: physical.Records(basis,invalid_widths))
    records.write(rail_words)
    errors["later_page_on_frozen_reader"] = refused(lambda: snapshot.block(N//16))
    # The nominal estimator's floating reduction is not an exact pivot shift,
    # even when every coordinate, coefficient, and cell interval passes the new guards.
    q = np.zeros((1,D), dtype="f8")
    q[0, [0,1,3,4]] = [16.,2.**-28,16.,2.**-28]
    values = np.zeros((N+1,D), dtype="f8")
    values[0, [0,1,3]] = [16.,2.**-22,-16.]
    values[N,4] = 2.**-23
    words = packed(values)
    current = physical.Records(basis,widths)
    current.write(words[:N])
    reader = physical.Reader(current,q)
    keys = physical.wire.RawKeys(q,words,N)
    nominal, _, winners = physical.choose_pivot(keys,reader)
    exact_numerators = [
        sum(int(qj * 2**28) * int(kj * 2**23) for qj,kj in zip(q[0],row))
        for row in values
    ]
    assert max(exact_numerators) == 2 and exact_numerators.index(2) == 0
    assert exact_numerators[N] == 1 and winners == [0]
    assert float(nominal[0]) == 0.
    assert keys.nominal[0,N] > nominal[0]
    boundary = dict(exact_maximum_dot="2^-50",exact_tail_dot="2^-51",winner=winners,
                    nominal_shift=float(nominal[0]),nominal_suffix_score=float(keys.nominal[0,N]))
    output.write_text(json.dumps(dict(guard_rejections=errors,nominal_boundary=boundary),indent=2,sort_keys=True)+"\n")


def singular_record_query(words,widths):
    records = physical.Records(np.zeros((128,128), dtype=np.int64),widths)
    records.write(words)
    return physical.Reader(records,np.eye(1,128))


if __name__=="__main__":
    main()


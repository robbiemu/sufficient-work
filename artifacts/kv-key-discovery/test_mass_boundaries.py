"""Check the 193-row uniform boundary, exact fallback, and verbatim packed pages."""
import numpy as np
from replay_paired_mass import Call, PackedIndex, describe


def main():
    keys = np.full((193,128), np.uint16(0x3f80))
    q = np.zeros((6,128),dtype=np.float64)
    index = PackedIndex(keys[:128])
    call = Call(q, np.ones((65,128)), index)
    assert not index.raw.any()
    for denom, expected_rows in ((40,4), (20,8), (1000,0)):
        opened, rounds = call.ordinary(index.raw,denom)
        row = describe(call,opened,rounds,index.raw)
        assert row["omitted_rows"] == expected_rows
        assert np.all(np.array(row["cap"]) >= expected_rows / 193)
        assert max(row["cap"]) <= 1 / denom
        assert row["full_scan"] == (expected_rows == 0)
        assert row["paid_key_bytes"] == index.reader.exact_bytes + 65*256 - 64*expected_rows
        print(denom, row["omitted_rows"],row["cap"][0],row["paid_key_bytes"])
    # A high-entropy record forces the baseline codec's raw escape fallback.
    rng = np.random.default_rng(51)
    raw = rng.integers(0, 0x7f80, (128,128),dtype="u2")
    raw_index = PackedIndex(raw)
    assert raw_index.raw.all()
    raw_call = Call(q,np.ones((65,128)),raw_index)
    opened, _ = raw_call.ordinary(raw_index.raw,40)
    assert opened.all()
    assert raw_call.evidence(opened)[3].tolist() == [0.]*6

if __name__=="__main__":
    main()

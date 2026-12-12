"""End-to-end BF16 fixtures. All dense measurements are external observers."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from decimal import Decimal as D, localcontext
import hashlib
import json
from pathlib import Path

import numpy as np

from bucket import DIM, units, head
from range_tree import Writer


def bf16(x):
    a = np.asarray(x, dtype="<f4").view("<u4")
    assert not (a & 65535).any()
    return (a >> 16).astype("<u2")


def fixture(n, rank):
    """Historical generators. The selector is not a measured dimension."""
    i = np.arange(n)[:, None]
    j = np.arange(DIM)[None, :]
    k = np.broadcast_to((j % 5 - 2)/4, (n, DIM)).copy()
    q = np.broadcast_to((j % 3 - 1)/8, (4, DIM)).copy()
    if rank:
        k[:, 0] = ((i[:, 0] % 128)-64)/32
    if rank == DIM:
        k = (((i*(2*j+1)+j*j) % 127)-63)/32
    q[:, 0] = [.25, -.25, .125, 0]
    v = (((i*19+3*j+7*i*j) % 193)-96)/64
    return bf16(k), bf16(v), bf16(q)


def key_profile(keys):
    """Count numerical keys and varying coordinates in decoded native BF16."""
    first = keys[0]
    varying = sum(any(k[j] != first[j] for k in keys) for j in range(DIM))
    return dict(varying=varying, distinct_keys=len(set(keys)))


def observe(k, v, q, x, n):
    """Exact scan and an 80-digit *diagnostic* dense RMS comparison."""
    a = units(q)
    bins = defaultdict(lambda: [0, [0]*DIM, 0])
    for key, value in zip(k, v):
        s = sum(b*c for b, c in zip(a, key))
        part = bins[s]
        part[0] += 1
        for j, y in enumerate(value):
            part[1][j] += y
        part[2] += sum(y*y for y in value)
    scores = sorted(bins)
    table = [(0, (0,)*DIM)]
    with localcontext() as ctx:
        ctx.prec = 80
        den = energy = D(0)
        z = [D(0)]*DIM
        scale = D(2)**266*D(DIM).sqrt()
        for s in reversed(scores):
            count, sums, square = bins[s]
            pop, prev = table[-1]
            table.append((pop+count, tuple(y+t for y, t in zip(prev, sums))))
            w = (D(s-scores[-1])/scale).exp()
            den += count*w
            energy += square*w
            z = [t+w*y for t, y in zip(z, sums)]
        error = sum((D(float(y))*D(2)**133-t/den)**2 for y, t in zip(x, z))
        root = (error*den/energy).sqrt() if energy else D(0)
        assert energy or not error
        assert root < D("0.036")
    table.reverse()

    def scan(a0, threshold):
        assert a0 == a
        return table[bisect_left(scores, threshold)]

    expected, receipt = head(n, q, scan)
    assert x.tobytes() == expected.tobytes()
    return receipt, format(root, ".8E")


def run_tree(k, v, q, cuts):
    n = len(k)
    w = Writer()
    begin = 0
    for stop in cuts:
        w.extend(k[begin:stop], v[begin:stop])
        begin = stop
    assert begin == n
    reader = w.reader()
    answers = reader.query(q)
    # The observer below is deliberately outside the receipt.
    keys = list(map(units, k))
    values = list(map(units, v))
    output = hashlib.sha256()
    errors = []
    for (x, record), row in zip(answers, q):
        expected_record, error = observe(keys, values, row, x, n)
        assert expected_record == record
        output.update(x.astype("<f4").tobytes())
        errors.append(error)
    assert reader.bill["ranges"] == sum(record["calls"] for _, record in answers)
    report = dict(n=n, **key_profile(keys), cuts=cuts, backing=w.size(), writer=dict(w.bill),
                  query=reader.cost(), dense_B=512*n, relative_error=errors,
                  fp32_sha256=output.hexdigest(), heads=[record for _, record in answers])
    return report, answers


def run(n, rank, cuts):
    report, _ = run_tree(*fixture(n, rank), cuts)
    if rank == DIM:
        assert report["query"]["native_B"] == report["dense_B"]
    if rank == 1 and n >= 4096:
        assert report["query"]["paid_B"] < report["dense_B"] and report["query"]["mixed"] > 0
    return report


HISTORIES = [(128, 0, [128]), (128, DIM, [128]), (4096, 1, [4096]),
             (4096, 1, [2032, 2047, 2048, 4095, 4096]),
             (1037, 1, [1024, 1036, 1037])]


def suite():
    reports = [run(n, rank, cuts) for n, rank, cuts in HISTORIES]
    assert [(r["varying"], r["distinct_keys"]) for r in reports] == [
        (0, 1), (127, 127), (1, 128), (1, 128), (1, 128)]
    assert reports[2]["fp32_sha256"] == reports[3]["fp32_sha256"]
    assert reports[2]["query"] == reports[3]["query"]
    return reports


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    result = json.loads(json.dumps(suite(), allow_nan=False))
    if args.write:
        args.write.write_text(json.dumps(result, sort_keys=True, indent=2)+"\n")
    else:
        assert result == json.loads(Path(__file__).with_name("evidence").joinpath("tree.json").read_text())
    for r in result:
        print(r["n"], r["varying"], r["distinct_keys"], r["query"]["paid_B"], r["dense_B"],
              r["query"]["mixed"], max(map(float, r["relative_error"])))

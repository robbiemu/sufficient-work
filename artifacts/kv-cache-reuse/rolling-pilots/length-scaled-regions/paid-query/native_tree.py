"""Exercise the all-raw-leaf case at the original 64K PG-19 interior seals."""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from bucket import DIM, STEP, head, _emit
from range_tree import Writer, dot
from inputs import history, checksum, digest, decode, iv, save
from audit_paid import checked_dots, population, audit, realized


def staged_raw(reader, query):
    """A local sorted cursor accelerates repeated queries on paid raw leaves.

    A real tree may contain aggregating nodes. This diagnostic requires *all*
    roots to be raw leaves and fails closed if the fixture changes.
    """
    rows = []
    for block, m, root in reader.roots:
        kind, ids = reader.get(block, root)
        assert kind == 0 and ids == tuple(range(block, block+m))
        rows.extend(reader.row(i) for i in ids)
    assert len(rows) == reader.n and reader.bill["native_B"] == 512*reader.n
    output, receipts = [], []
    for row in query:
        keys = []
        ordered = []
        sums = [0]*DIM
        pos = len(rows)

        def ge(q, t):
            nonlocal pos
            if not keys:
                pairs = sorted((dot(q, k), i) for i, (k, _) in enumerate(rows))
                keys.extend(s for s, _ in pairs)
                ordered.extend(rows[i][1] for _, i in pairs)
            stop = bisect_left(keys, t)
            reader.bill["ranges"] += 1
            reader.bill["cursor_rows"] += abs(stop-pos)
            for i in range(stop, pos):
                for j, x in enumerate(ordered[i]):
                    sums[j] += x
            for i in range(pos, stop):
                for j, x in enumerate(ordered[i]):
                    sums[j] -= x
            pos = stop
            return len(rows)-pos, tuple(sums)

        x, rec = head(len(rows), row, ge)
        output.append(x)
        receipts.append(rec)
    return np.stack(output), receipts


def observe(q, k, v, mpfr, out, records):
    """Independent native dot scaling, direct bin membership and numerator."""
    ki, shift = audit.integer_operands(k)
    dots, scale = checked_dots(q, ki, shift)
    values = iv._bf16_integer_table()[v]
    heads = []
    for row, x, rec in zip(dots, out, records, strict=True):
        top = int(row.max())
        assert top << (266+scale) == int(rec["maximum"])
        bins = [((top-int(a)) << (266+scale))//STEP for a in row]
        last = 96*rec["precision"]
        assert sum(j >= last for j in bins) == rec["tail"]
        assert Counter(j for j in bins if j < last) == {j: c for j, c, _ in rec["bins"]}
        coeffs = {j: y for j, _, y in rec["bins"]}
        w = np.asarray([coeffs.get(j, 0) for j in bins], dtype=object)
        assert sum(w) == int(rec["weighted_count"], 16)
        assert _emit(w @ values, sum(w)).tobytes() == x.tobytes()
        heads.append(dict(calls=rec["calls"], occupied=len(rec["bins"]), tail=rec["tail"],
                          receipt_sha256=sha256(json.dumps(rec, sort_keys=True).encode()).hexdigest()))
    m = (len(k)-64)//128*128
    _, _, lo, hi, vals = population(decode(q), k, v, m, mpfr)
    bounds = realized(lo, hi, vals, out)
    assert max(bounds) < .036
    return heads, bounds


def run(raw, mpfr):
    case = "pg19-65536"
    q, k, v, pos = history(raw, case)
    writer = Writer()
    prev, results = 0, []
    for offset in (127, 255):
        n = int(pos[offset])+1
        writer.extend(k[prev:n], v[prev:n])
        prev = n
        reader = writer.reader()
        x, records = staged_raw(reader, q[offset])
        assert reader.cost()["paid_B"] == sum(writer.size().values())
        heads, errors = observe(q[offset], k[:n], v[:n], mpfr, x, records)
        results.append(dict(offset=offset, visible=n, query=reader.cost(), cumulative_writer=dict(writer.bill),
                            backing=writer.size(), dense_B=512*n, fp32_sha256=digest(x), heads=heads,
                            realized_rms_upper=errors))
        print(offset, reader.cost()["paid_B"], 512*n, max(errors), digest(x), flush=True)
    return dict(case=case, source_sha256=checksum(raw/case/"layer_17.npz"), results=results)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("mpfr", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    data = run(args.raw, args.mpfr)
    if args.write:
        save(args.write, data)
    else:
        saved = json.loads((Path(__file__).parent/"evidence/native-tree.json").read_text())
        assert saved == data

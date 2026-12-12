"""Materialize stable root handles and charge every cold append in a small prefix."""
from collections import Counter

import numpy as np

from projection import (BF_UNIT, COMMON_HEADER, DIMENSION, GRID, LINE, MEAN_ADDRESS,
                        ROOT_DESC, SNAPSHOT, SOURCE_ROW, Purchaser, TaggedBlob,
                        _scaled_matrix, ordinal, ports_for, publish_common, query,
                        seal, unpack_vector, write_root)


ARENA_BASE = 1 << 40


class SplitIndex:
    """Physically separate immutable arena and replaceable directory."""
    def __init__(self, directory, arena):
        self.directory = Purchaser(directory)
        self.arena = Purchaser(arena)

    def get(self, address, size):
        if address < ARENA_BASE:
            return self.directory.get(address, size)
        return self.arena.get(address - ARENA_BASE, size)


def restore_common(data):
    port = Purchaser(data)
    n, axis, shift = COMMON_HEADER.unpack(port.get(0, COMMON_HEADER.size))
    stored = np.frombuffer(port.get(COMMON_HEADER.size, 4 * DIMENSION), dtype="<u2")
    low, high = ordinal(stored.reshape(2, DIMENSION))
    width_address = MEAN_ADDRESS + 4 * DIMENSION
    widths = port.get(width_address, DIMENSION)
    total = unpack_vector(port.get(width_address + DIMENSION, sum(widths)), widths) << shift
    return n, axis, low, high, total, port.paid()


def run_history(rows, qset, spacing=64, axis=0):
    """Each append directly seals its one new maximal binary suffix from retained K/V."""
    arena = TaggedBlob()
    order_gate = np.zeros((2, DIMENSION), dtype="<i2")
    order_gate[:, 0] = GRID
    gate_address = arena.put("shared_scalar_order_gate", order_gate.tobytes())
    raw, scalars = bytearray(), bytearray()
    directory = common = None
    cost = Counter()
    extent_by_perm = {}
    source = Purchaser(rows.tobytes())
    max_seal = 0
    for i in range(len(rows)):
        n = i + 1
        incoming = source.get(i * SOURCE_ROW.itemsize, SOURCE_ROW.itemsize)
        raw.extend(incoming)
        row = np.frombuffer(incoming, dtype=SOURCE_ROW)
        incoming_codes = ordinal(row["key"])[0]
        v, shift = _scaled_matrix(row["value"], "value")
        incoming_v = np.asarray(v[0], dtype=object) << shift
        if i:
            prior_n, prior_axis, low, high, total, restored = restore_common(common)
            assert prior_n == i and axis == prior_axis
            cost["previous_common_state_read_B"] += restored
            low, high = np.minimum(low, incoming_codes), np.maximum(high, incoming_codes)
            total += incoming_v
        else:
            low = high = incoming_codes
            total = incoming_v
        common = publish_common(n, axis, low, high, total).data
        cost["common_state_write_B"] += len(common)

        address = i * 2
        first = address - address % LINE
        if first == len(scalars):
            scalars.extend(bytes(LINE))
            cached = bytearray(LINE)
        else:
            previous_scalar = Purchaser(scalars)
            cached = bytearray(previous_scalar.get(first, LINE))
            cost["partial_scalar_line_read_B"] += previous_scalar.paid()
            del previous_scalar
        cached[address % LINE:address % LINE + 2] = row["key"][0, axis].tobytes()
        scalars[first:first + LINE] = cached
        cost["scalar_line_write_B"] += LINE

        live = []
        size = n & -n
        if directory is not None:
            old = Purchaser(directory)
            prior, nr = SNAPSHOT.unpack(old.get(0, SNAPSHOT.size))
            assert prior == i
            known = ROOT_DESC.iter_unpack(old.get(SNAPSHOT.size, nr * ROOT_DESC.size))
            live = [desc for desc in known if desc[0] > size]
            cost["previous_directory_read_B"] += old.paid()
        start = n - size
        original = Purchaser(raw)
        block = np.frombuffer(original.get(start * SOURCE_ROW.itemsize, size * SOURCE_ROW.itemsize),
                              dtype=SOURCE_ROW)
        cost["seal_original_KV_read_B"] += original.paid()
        max_seal = max(max_seal, original.paid())
        del original
        codes = ordinal(block["key"])
        values, shift = _scaled_matrix(block["value"], "value")
        begin = len(arena.data)
        new = write_root("adaptive", arena, start, block, codes, values, shift, axis, spacing, gate_address)
        length, gate, perm, widths, sums, scale, g = ROOT_DESC.unpack(new)
        live.append((length, ARENA_BASE + gate, ARENA_BASE + perm, ARENA_BASE + widths,
                     ARENA_BASE + sums, scale, g))
        extent_by_perm[ARENA_BASE + perm] = len(arena.data) - begin
        assert [d[0] for d in live] == [1 << k for k in reversed(range(n.bit_length())) if n & (1 << k)]
        next_directory = TaggedBlob()
        payload = SNAPSHOT.pack(n, len(live)) + b"".join(ROOT_DESC.pack(*d) for d in live)
        next_directory.put("live_roots", payload)
        directory = next_directory.data
        cost["directory_write_B"] += len(directory)

    cost.update({"incoming_original_read_B": source.paid(), "retained_original_write_B": len(raw),
                 "immutable_root_writes_including_shared_gate_B": len(arena.data)})
    live_roots = len(order_gate.tobytes()) + sum(extent_by_perm[d[2]] for d in live)
    static, _, static_writer = seal(rows, "adaptive", spacing=spacing, axis=axis)
    assert common == static["common"] and scalars == static["scalar"]
    assert live_roots + len(directory) + len(common) + len(scalars) == static_writer["resident_index_B"]
    outputs = {}
    for name, q in qset.items():
        ports = {"common": Purchaser(common), "scalar": Purchaser(scalars),
                 "aux": SplitIndex(directory, arena.data), "source": Purchaser(raw)}
        output, detail = query(ports, q, "adaptive")
        expected, expected_detail = query(ports_for(static), q, "adaptive")
        assert detail == expected_detail and output.tobytes() == expected.tobytes()
        outputs[name] = detail["branch"]
    return {
        "appends": len(rows), "new_immutable_roots": len(rows),
        "largest_single_seal_original_read_B": max_seal,
        "live_root_sizes": [d[0] for d in live],
        "cold_writer_B": dict(sorted(cost.items())),
        "all_history_index_writes_B": sum(cost[k] for k in ("immutable_root_writes_including_shared_gate_B",
            "common_state_write_B", "directory_write_B", "scalar_line_write_B")),
        "live_index_B": static_writer["resident_index_B"],
        "retired_root_B_in_append_only_test_arena": len(arena.data) - live_roots,
        "final_snapshot_query_agreement": outputs,
    }

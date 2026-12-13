"""Independent interpretation of the projection writer's native backing formats."""
from collections import Counter
from hashlib import sha256
from math import isqrt
import struct
from unittest.mock import patch

import numpy as np


LINE = 128


def padded(n):
    return LINE * ((n + LINE - 1) // LINE)


def merged_lines(ranges):
    spans = sorted((lo // LINE, (hi + LINE - 1) // LINE) for lo, hi in ranges if lo < hi)
    merged = []
    for first, last in spans:
        if merged and first <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(merged[-1][1], last)
        else:
            merged.append((first, last))
    return merged


class ReadOnlyPort:
    __slots__ = ("get",)

    def __init__(self, data, requests):
        def fetch(offset, size):
            if not 0 <= offset <= offset + size <= len(data):
                raise IndexError((offset, size, len(data)))
            requests.append((offset, offset + size))
            return bytes(data[offset:offset + size])
        self.get = fetch


def layout(files, method):
    """Parse object ranges from the exported streams, independently of writer labels."""
    objects = {name: [] for name in files if name != "source"}
    def add(name, label, start, length):
        assert start % LINE == 0
        objects[name].append((label, start // LINE, (start + padded(length)) // LINE))
    if method == "dense":
        return objects
    if method == "exact_monotone":
        add("aux", "exact_order_index", 0, len(files["aux"]))
        return objects
    common = files["common"]
    n, axis, _ = struct.unpack_from("<3Q", common)
    assert n * 512 == len(files["source"]) and axis < 128
    add("common", "count_axis_extrema", 0, 24 + 2 * 128 * 2)
    add("common", "global_mean_FP32", 640, 4 * 128)
    add("common", "writer_exact_total_widths", 1152, 128)
    add("common", "writer_exact_total", 1280, sum(common[1152:1280]))
    aux = files["aux"]
    if method != "mean":
        count, nr = struct.unpack_from("<2Q", aux)
        assert n == count and n.bit_count() == nr
        if method == "groups":
            add("aux", "root_directory", 0, 16 + 48 * nr)
            for j in range(nr):
                m, groups, entries, widths, sums, _ = struct.unpack_from("<6Q", aux, 16 + 48 * j)
                assert 0 < groups <= m
                add("aux", "scalar_and_count", entries, 6 * groups)
                add("aux", "group_sum_widths", widths, 128)
                add("aux", "signed_group_sums", sums, groups * sum(aux[widths:widths + 128]))
        else:
            add("aux", "root_directory", 0, 16 + 56 * nr)
            for j in range(nr):
                m, gate, perm, widths, sums, _, g = struct.unpack_from("<7Q", aux, 16 + 56 * j)
                if j == 0:
                    add("aux", "shared_scalar_order_gate", gate, 512)
                    common_gate = gate
                assert gate == common_gate
                add("aux", "rank_to_original_ID", perm, 4 * m)
                add("aux", "checkpoint_widths", widths, 128)
                add("aux", "signed_checkpoints", sums, ((m + g - 1) // g) * sum(aux[widths:widths + 128]))
            if method == "adaptive":
                add("scalar", "chronological_scalar_copy", 0, 2 * n)
    for name, spans in objects.items():
        address = 0
        for _, lo, hi in sorted(spans, key=lambda item: item[1]):
            assert lo == address
            address = hi
        assert address * LINE == len(files[name])
    return objects


def charge(journals, objects):
    result = Counter()
    def key_lines(end):
        return 2 * (end // 4) + min(2, end % 4)
    src = merged_lines(journals["source"])
    result["original_key"] = LINE * sum(key_lines(hi) - key_lines(lo) for lo, hi in src)
    result["original_value"] = LINE * sum(hi - lo for lo, hi in src) - result["original_key"]
    for stream, segments in objects.items():
        spans = merged_lines(journals[stream])
        for label, first, last in segments:
            result[label] += LINE * sum(max(0, min(hi, last) - max(lo, first)) for lo, hi in spans)
    return dict(sorted(result.items()))


def review_method(rows, qset, panel, method, g, receipt_name):
    import projection
    from chain import dense
    from prefix_compare import adaptive_query, seal_checkpoints

    if method == "exact_monotone":
        raw, index, _ = seal_checkpoints(rows, g)
        files = {"source": raw, "aux": index}
    elif method == "dense":
        files = {"source": rows.tobytes()}
    else:
        files, _, _ = projection.seal(rows, method, spacing=g)
        scaled_first = narrow_values(rows["value"][:, :1], 4)
        correct_mean_word = struct.pack("<f", int(scaled_first.sum()) / (4 * len(rows)))
        assert files["common"][640:644] == correct_mean_word
    assert sha256(files["source"]).hexdigest() == panel["input_BF16_sha256"]
    expected = panel[receipt_name]
    objects = layout(files, method)
    group = {name: [] for name in files}
    cold = 0
    for label, q in qset.items():
        logs = {name: [] for name in files}
        ports = {name: ReadOnlyPort(data, logs[name]) for name, data in files.items()}
        if method == "dense":
            words = dense(ports["source"], len(rows), q)
            head = expected["outputs"][label]
        elif method == "exact_monotone":
            words, detail = adaptive_query(ports["source"], ports["aux"], q)
            head = expected["heads"][label]
            assert detail["branch"] == head["branch"] == "dense"
        else:
            words, detail = projection.query(ports, q, method)
            head = expected["heads"][label]
            assert detail["branch"] == head["branch"]
        assert sha256(words.tobytes()).hexdigest() == head["output_FP32_sha256"]
        detailed = charge(logs, objects)
        if method not in ("dense", "exact_monotone"):
            assert detailed == head["objects_read_B"]
        cold += sum(detailed.values())
        for name in group:
            group[name].extend(logs[name])
    measured = charge(group, objects)
    total = sum(measured.values())
    index_B = sum(len(files[stream]) for stream in files if stream != "source")
    if method == "dense":
        assert total == expected["total_shared_read_B"] and index_B == 0
    else:
        assert total == expected["four_head_union"]["total_read_B"] and index_B == expected["writer"]["resident_index_B"]
        if method != "exact_monotone":
            assert measured == expected["four_head_union"]["objects_read_B"]
    result = {"shared_read_B": total, "sum_four_cold_B": cold, "resident_index_B": index_B,
              "original_K_B": measured["original_key"], "original_V_B": measured["original_value"]}
    if method == "adaptive" and g == 64:
        result["objects_shared_read_B"] = measured
    return result


def binary_scale(words):
    return max(struct.unpack("<f", struct.pack("<I", int(w) << 16))[0].as_integer_ratio()[1] for w in np.unique(words))


def narrow_values(words, scale):
    """Exact fixture decode to the requested integer grid, through IEEE binary32."""
    lut = np.zeros(65536, dtype=np.int64)
    for w in np.unique(words):
        v, = struct.unpack("<f", struct.pack("<I", int(w) << 16))
        x, y = v.as_integer_ratio()
        num = x * scale
        assert num % y == 0 and -(1 << 62) < num // y < 1 << 62
        lut[w] = num // y
    return lut[words]


def mean_lower(keys, values, q, key_unit):
    """A lower RMS bound from one coordinate using coarse dyadic weight enclosures."""
    assert all(x % (1 << 133) == 0 for x in q)
    qi = np.array([x // (1 << 133) for x in q], dtype=np.int64)
    sign = 1 if qi[0] > 0 else -1
    dots = keys @ qi
    deficits = np.max(dots) - dots
    energies = np.sum(values * values, axis=1)
    n = len(dots)
    coordinate = values[:, 0]
    centered = sign * (n * coordinate - int(np.sum(coordinate)))
    # n is a power of two; the uniform first coordinate round-trips through FP32.
    mean = int(np.sum(coordinate)) / (4 * n)
    assert struct.unpack("<f", struct.pack("<f", mean))[0] == mean
    bounds = {}
    for x in np.unique(deficits):
        d = int(x)
        lo = d // (8 * key_unit)
        hi = -((-2 * d) // (15 * key_unit))
        assert 0 <= lo <= hi <= 160
        bounds[d] = (1 << (160 - hi), 1 << (160 - lo))
    numer = mass = energy = 0
    for d, t, norm in zip(deficits, centered, energies, strict=True):
        low, high = bounds[int(d)]
        numer += int(t) * (low if t >= 0 else high)
        mass += high
        energy += high * int(norm)
    assert numer > 0
    ticks = isqrt((10**12 * numer**2) // (n * n * mass * energy))
    return f"{ticks // 10**6}.{ticks % 10**6:06d}"


def strict_order_pairs(keys, qset, panel):
    order = {"original_sum_order": np.argsort(keys.sum(axis=1), kind="stable"),
             "projected_scalar_order": np.argsort(keys[:, 0], kind="stable")}
    row = np.arange(len(keys))
    checked = 0
    for label, q in qset.items():
        # A grid of 1/32 also expresses the diffuse query exactly.
        qi, unit = np.array([x // (1 << 128) for x in q], dtype=np.int64), 1 << 128
        assert all(a % unit == 0 for a in q)
        dots = keys @ qi
        for name, ranks in order.items():
            inverse = np.empty(len(ranks), dtype=np.int64)
            inverse[ranks] = row
            for direction, (i, j) in panel["observer_strict_original_dot_increase_and_decrease_row_IDs"][label][name].items():
                assert inverse[j] == inverse[i] + 1
                assert (dots[j] > dots[i]) if direction == "strict_increase" else (dots[j] < dots[i])
                checked += 1
    return checked


def widths_of(matrix):
    widths = []
    for column in matrix.T:
        lo, hi = int(min(column)), int(max(column))
        size = 1
        while lo < -(1 << (8 * size - 1)) or hi >= (1 << (8 * size - 1)):
            size += 1
        widths.append(size)
    return bytes(widths)


def shift_of_nonzero(data):
    return min(((int(x) & -int(x)).bit_length() - 1 for x in data.flat if x), default=0)


def history_ledger(rows, qset, expected):
    """Rebuild every emitted root from its original BF16 suffix and compare its bytes."""
    import history

    keys = narrow_values(rows["key"][:, :1], binary_scale(rows["key"][:, :1]))[:, 0]
    values = narrow_values(rows["value"], 4)
    total = np.zeros(128, dtype=np.int64)
    snapshots = []
    observed_roots = {label: [] for label in ("rank_to_original_ID", "checkpoint_widths", "signed_checkpoints")}

    class TraceBlob(history.TaggedBlob):
        def put(self, label, payload):
            if label == "live_roots":
                snapshots.append(bytes(payload))
            elif label in observed_roots:
                observed_roots[label].append(bytes(payload))
            return super().put(label, payload)

    with patch.object(history, "TaggedBlob", TraceBlob):
        report = history.run_history(rows, qset, spacing=64)
    assert report == expected
    assert all(len(payloads) == len(rows) for payloads in observed_roots.values())
    assert len(snapshots) == len(rows)
    base = 1 << 40
    arena_bytes = 512
    prev_common = prev_dir = 0
    live = []
    cost = Counter()
    stable = sum_extents = 0
    for n, directory in enumerate(snapshots, 1):
        m = n & -n
        start = n - m
        idx = start + np.argsort(keys[start:n], kind="stable")
        block = values[idx]
        shift = shift_of_nonzero(block)
        cums = np.cumsum(block >> shift, axis=0)
        ends = list(range(64, m, 64)) + [m]
        checkpoints = cums[np.array(ends) - 1]
        w = widths_of(checkpoints)
        payload = b"".join(int(x).to_bytes(k, "little", signed=True) for vector in checkpoints for x, k in zip(vector, w, strict=True))
        assert observed_roots["rank_to_original_ID"][n - 1] == idx.astype("<u4").tobytes()
        assert observed_roots["checkpoint_widths"][n - 1] == w
        assert observed_roots["signed_checkpoints"][n - 1] == payload
        perm, widths, sums = base + arena_bytes, base + arena_bytes + padded(4 * m), base + arena_bytes + padded(4 * m) + 128
        extent = padded(4 * m) + 128 + padded(len(payload))
        new = (m, base, perm, widths, sums, 131 + shift, 64)
        live = [(desc, size) for desc, size in live if desc[0] > m]
        stable += len(live)
        live.append((new, extent))
        assert struct.unpack_from("<2Q", directory) == (n, n.bit_count())
        assert list(struct.iter_unpack("<7Q", directory[16:])) == [d for d, _ in live]
        arena_bytes += extent
        sum_extents = sum(size for _, size in live)
        total += values[n - 1]
        common = 1280 + padded(sum(widths_of((total >> shift_of_nonzero(total)).reshape(1, 128))))
        dir_extent = padded(16 + 56 * n.bit_count())
        cost["incoming_original_read_B"] += 512
        cost["retained_original_write_B"] += 512
        cost["seal_original_KV_read_B"] += 512 * m
        cost["directory_write_B"] += dir_extent
        cost["previous_directory_read_B"] += prev_dir
        cost["common_state_write_B"] += common
        cost["previous_common_state_read_B"] += (prev_common - 512) if prev_common else 0
        cost["scalar_line_write_B"] += 128
        cost["partial_scalar_line_read_B"] += (128 if (n - 1) % 64 else 0)
        prev_common, prev_dir = common, dir_extent
    cost["immutable_root_writes_including_shared_gate_B"] = arena_bytes
    assert dict(cost) == report["cold_writer_B"]
    retired = arena_bytes - 512 - sum_extents
    live_index = 512 + sum_extents + prev_common + prev_dir + padded(2 * len(rows))
    assert live_index == report["live_index_B"] and retired == report["retired_root_B_in_append_only_test_arena"]
    return {"exact_permutations_and_signed_payloads": len(rows), "unchanged_old_descriptors_checked": stable,
            "all_cold_writer_B": dict(sorted(cost.items())), "live_index_B": live_index,
            "retired_payload_B": retired, "unreclaimed_live_plus_retired_B": live_index + retired}

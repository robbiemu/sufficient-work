"""Protocol-only address meter, signed checkpoint oracle and finite edge controls."""
from functools import cache
from hashlib import sha256
import json
import struct

import numpy as np

import chain
import chain_replay as replay
import hits
import prefix_compare as prefix


class Trace:
    """Expose only get(). Price the union of rounded request intervals afterwards."""
    def __init__(self, data):
        self._raw = memoryview(data)
        self.requests = []

    def get(self, address, size):
        assert 0 <= address <= address+size <= len(self._raw)
        self.requests.append((address, size))
        return self._raw[address:address+size].tobytes()


def line_bill(requests):
    rounded = sorted((a//128, (a+s+127)//128) for a, s in requests if s)
    end = count = 0
    for lo, hi in rounded:
        if hi > end:
            count += hi-max(lo, end)
            end = hi
    return 128*count


def panel(author):
    n = 65536
    rows = replay.fixture(n)
    source_hash = sha256(rows.tobytes()).hexdigest()
    queries = [replay.queries()[s] for s in ("diffuse","concentrated","reverse","reverse_diffuse")]
    def observed(method, raw, index, record):
        paid_source, paid_index = Trace(raw), Trace(index)
        words = []
        for q in queries:
            out, info = method(paid_source, paid_index, q)
            assert info["branch"] != "dense"
            words.append(sha256(out.tobytes()).hexdigest())
        assert all(s == 256 and a%512 in (0,256) for a, s in paid_source.requests)
        paid = {"key_B": line_bill((a,s) for a,s in paid_source.requests if a%512 == 0),
                "value_B": line_bill((a,s) for a,s in paid_source.requests if a%512 == 256),
                "index_B": line_bill(paid_index.requests)}
        assert sum(paid.values()) == record
        return paid, words

    original = json.loads((author / "chain-receipt.json").read_text())
    fixed = next(s for s in original["panel"] if s["n"] == n)
    raw, data, _ = chain.snapshot(rows)
    assert fixed["source_sha256"] == source_hash and fixed["index_sha256"] == sha256(data).hexdigest()
    summary, _ = observed(chain.query, raw, data, fixed["four_head_shared_bill"]["total_read_B"])
    result = {"dense_B": len(raw), "source_sha256": source_hash,
              "fixed_rank_and_energy": {"line_reads": summary, "resident_index_B": len(data)}}
    panels = json.loads((author / "prefix-receipt.json").read_text())["panels"]
    shared_words = None
    for g in (64,1):
        raw, data, writer = prefix.seal_checkpoints(rows, g)
        entry = next(s for s in panels if (s["rows"],s["method"],s["spacing"]) == (n,"adaptive_ranges",g))
        assert entry["source_sha256"] == source_hash and entry["index_sha256"] == sha256(data).hexdigest()
        paid, words = observed(prefix.adaptive_query, raw, data, entry["four_head_shared"]["total_read_B"])
        assert words == [entry["single_heads"][s]["output_FP32_sha256"]
                         for s in ("diffuse","concentrated","reverse","reverse_diffuse")]
        if shared_words is not None:
            assert words == shared_words
        shared_words = words
        count, nr = struct.unpack_from("<2Q", data)
        size, gate, perm, widths, values, shift, spacing = struct.unpack_from("<7Q", data, 16)
        assert (count,nr,size,gate,perm,widths,values,spacing) == (n,1,n,128,640,640+4*n,768+4*n,g)
        assert struct.unpack_from("<256h", data, gate) == (0,)*128+(4096,)*128
        checkpoint_B = (n//spacing)*sum(data[widths:widths+128])
        assert len(data) == values+128*((checkpoint_B+127)//128)
        assert writer["index_write_B_including_zeroed_and_rewritten_directory"] == len(data)+128
        result[f"adaptive_spacing_{g}"] = {
            "line_reads": paid, "resident_index_B": len(data), "directory_and_slope_B": 640,
            "rankmap_B": 4*n, "width_header_B": 128, "checkpoint_payload_B": checkpoint_B}
    result["passing_strict_sign_patterns"] = 2
    result["all_strict_sign_patterns"] = 1 << 128
    return result


@cache
def exact_bf_word(word):
    # Lift the exact IEEE binary32 representation into BF16 lattice units.
    value, = struct.unpack("<f", struct.pack("<I", int(word) << 16))
    numerator, denominator = value.as_integer_ratio()
    return numerator*((1 << 133)//denominator)


def check_signed_storage():
    rows = replay.fixture(173)
    rows["value"] = 0
    r = np.arange(len(rows))
    rows["value"][:,0] = np.where(r % 3, 0x7f7f, 0xff7f)
    rows["value"][:,1] = np.where(r % 2, 0x0001, 0x8001)
    rows["value"][:,2] = np.where(r % 7, 0x8000, 0x3f80)
    rows["value"][:,3] = np.where(r % 5, 0, 0xc200)
    prefix_count = range_count = 0
    max_bytes = 0
    for g in (1,3,16,64,257):
        raw, data, _ = prefix.seal_checkpoints(rows, g)
        count, nr = struct.unpack_from("<2Q", data)
        assert count == len(rows)
        first = 0
        for root in range(nr):
            desc = struct.unpack_from("<7Q", data, 16+root*56)
            n, _, perm, widths, _, _, _ = desc
            # Sum of the word ordinals strictly increases along the source
            # path, even where BF16 exponent changes alter the physical steps.
            order = sorted(range(first, first+n), key=lambda i: sum(map(int,rows["key"][i])))
            assert list(struct.unpack_from(f"<{n}I", data, perm)) == order
            max_bytes = max(max_bytes, *data[widths:widths+128])
            cumulative = [np.zeros(128, dtype=object)]
            for i in order:
                v = [exact_bf_word(word) for word in rows["value"][i]]
                cumulative.append(cumulative[-1]+np.asarray(v, dtype=object))
            for sign in (-1,1):
                b = prefix.Block(desc, Trace(raw), Trace(data), (sign,)*128)
                for a in range(n+1):
                    assert np.array_equal(b.prefix(a), cumulative[a])
                    prefix_count += 1
                    stop = min(n,a+9)
                    lo, hi = (n-stop,n-a) if b.backward else (a,stop)
                    assert np.array_equal(b.range_sum(a,stop), cumulative[hi]-cumulative[lo])
                    range_count += 1
            first += n
    return {"rows": len(rows), "spacings": [1,3,16,64,257], "signed_prefix_vectors": prefix_count,
            "signed_range_vectors": range_count, "largest_signed_coordinate_bytes": max_bytes}


def persistence(author):
    n = 259
    doc = json.loads((author / "chain-receipt.json").read_text())["all_appends"]["writer"]
    # Fully reseal all 2^j blocks that finish at or before the current prefix.
    at_size = [n//(1 << j) for j in range(n.bit_length())]
    row_reads = sum(m*(1 << j) for j,m in enumerate(at_size))
    directory = [128*((16+56*i.bit_count()+127)//128) for i in range(1,n+1)]
    assert doc["sealed_roots_including_retired"] == sum(at_size)
    assert doc["source_KV_read_B"] == 512*row_reads
    assert doc["directory_write_B"] == sum(directory)
    assert doc["previous_directory_read_B"] == sum(directory[:-1])

    rows = replay.fixture(7)
    offsets = []
    for count in [6,7]:
        raw, data, _ = prefix.seal_checkpoints(rows[:count], 3)
        size, gate, perm, widths, values, _, _ = struct.unpack_from("<7Q", data, 16)
        assert size == 4
        offsets.append([gate,perm,widths,values])
    assert all(right-left == 128 for left,right in zip(*offsets))
    return {"coarse_sealed_roots": sum(at_size), "coarse_source_seal_read_B": row_reads*512,
            "coarse_directory_read_B_model": sum(directory[:-1]),
            "coarse_directory_write_B_model": sum(directory),
            "checkpoint_bulk_surviving_first_root_addresses_at_6_and_7": offsets,
            "checkpoint_bulk_per_prefix_source_read_B_through_259": 512*n*(n+1)//2}


def word_edges():
    # Half the smallest FP32 word is reached by one BF16 minimum among 2^17
    # equal weights. Either sign at the exact tie rounds to canonical +0.
    outcomes = []
    for n in [131071,131072,131073]:
        words = chain.emit([1,-1], n, 1 << 133).tolist()
        assert words == ([1,0x80000001] if n < 131072 else [0,0])
        outcomes.append(words)
    rows = np.zeros(2, dtype=chain.SOURCE_ROW)
    rows["key"][1,0], rows["value"][1,0] = 0xbf80,0x3f80
    raw, index, _ = prefix.seal_checkpoints(rows, 64)
    q = (2048*(1 << 133), *([0]*127))
    x, detail = prefix.adaptive_query(Trace(raw), Trace(index), q)
    assert not x.any() and detail["zero_weight_rows"] == 1
    # Fixed-92-bit dense weights give zero lower energy on this positive-RMS
    # example. The exact ratio has squared value t/(1+t), t=exp(-128 sqrt(2)).
    directed = replay.audit(rows, q, x)["RMS_error_ratio_upper"]
    assert directed == "0.000000000001"
    nonzero = x.copy()
    nonzero[0] = 1
    try:
        replay.audit(rows, q, nonzero)
    except ArithmeticError:
        unresolved = "explicitly inconclusive"
    else:
        raise AssertionError("unresolved positive energy was treated as zero")
    rows["key"][1,0] = 0x3f80
    raw, index, _ = prefix.seal_checkpoints(rows, 64)
    supplied = np.zeros(128, dtype=np.int64)
    supplied[0] = 1
    adapters = {}
    for label, method in [("adaptive", prefix.adaptive_query), ("score_bands", prefix.prefix_query)]:
        native, details = method(Trace(raw), Trace(index), supplied)
        normalized, other_details = method(Trace(raw), Trace(index), tuple(map(int,supplied)))
        assert normalized[0] == 0x3f000000 and not np.any(normalized[1:])
        assert np.array_equal(native, normalized) and details == other_details
        adapters[label] = "identical words and branch"
    raw, index, _ = chain.snapshot(rows)
    actual = hits.collect(rows, raw, index, [supplied], [[True]], 42)
    expected = hits.collect(rows, raw, index, [tuple(map(int,supplied))], [[True]], 42)
    assert actual == expected and actual["dense_memberships_matched"] == 2
    adapters["ranked_hits"] = "identical 2 membership decisions and receipt"
    return {"signed_minimum_words_at_denominators_131071_131072_131073": outcomes,
            "tiny_positive_energy": {"reader_words_nonzero": int(np.count_nonzero(x)),
                                     "directed_error_upper": directed,
                                     "nonzero_candidate_with_unresolved_energy": unresolved,
                                     "true_error_ratio_less_than": "2^-128"},
            "small_numpy_integer_vector_input": adapters, "python_integer_vector_output": "0x3f000000"}


def packed_checks(author):
    return {"published_panel_independent_address_union": panel(author),
            "signed_checkpoint_decoder": check_signed_storage(), "append": persistence(author),
            "word_edges": word_edges()}

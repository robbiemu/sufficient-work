"""Exact fixed-chunk dictionaries and lossless page-codec comparisons."""

from collections import Counter, OrderedDict
import struct
import zlib

import numpy as np

from physical import LINE, align


PAGE = 128
CACHE_BYTES = 256 * 1024
CHUNK_HEADER = struct.Struct("<8sIIII")
PAGE_HEADER = struct.Struct("<8sIII")
ENTRY = struct.Struct("<IBBH")
CHUNK_WORDS = (1, 2, 4, 8, 16, 32, 64, 128, 256, 512)
WIDTH_CUTS = np.array([1 << n for n in range(16)], dtype="<u2")


def pad(blob):
    return blob.ljust(align(len(blob)), b"\0")


def as_rows(operand):
    return np.ascontiguousarray(operand).reshape(len(operand), -1)


def distinct_rows(rows):
    return len({row.tobytes() for row in rows})


def intern(rows, words):
    chunks = as_rows(rows).reshape(-1, words)
    keys = chunks.view(np.dtype((np.void, 2 * words))).ravel()
    distinct, first, locations = np.unique(keys, return_index=True, return_inverse=True)
    order = np.argsort(first)
    new_address = np.empty(len(distinct), dtype=np.int64)
    new_address[order] = np.arange(len(distinct))
    return chunks[first[order]], new_address[locations]


def id_dtype(classes):
    for code in ("u1", "<u2", "<u4"):
        out = np.dtype(code)
        if classes <= np.iinfo(out).max + 1:
            return out
    raise OverflowError("dictionary indices exceed 32 bits")


def count_misses(index, width, slots):
    per_chunk_lines = max(1, width // LINE)
    first_lines = (index.astype(np.int64) * width // LINE).tolist()
    cache = OrderedDict()
    misses = 0
    for first in first_lines:
        for line in range(first, first + per_chunk_lines):
            if line in cache:
                cache.move_to_end(line)
            else:
                misses += 1
                if len(cache) == slots:
                    cache.popitem(last=False)
                cache[line] = None
    return misses


def dictionary(rows, total, words, cache_bytes=CACHE_BYTES):
    pooled, row_words = rows.shape
    bank, ids = intern(rows, words)
    width = words * 2
    kind = id_dtype(len(bank))
    header = pad(CHUNK_HEADER.pack(b"QKVFIX01", pooled, row_words, words, len(bank)))
    assignments = pad(ids.astype(kind).tobytes())
    payload = pad(bank.tobytes())

    magic, n, columns, chunk_words, classes = CHUNK_HEADER.unpack_from(header)
    assert magic == b"QKVFIX01"
    index = np.frombuffer(assignments, dtype=id_dtype(classes), count=n * columns // chunk_words)
    prototypes = np.frombuffer(payload, dtype="<u2", count=classes * chunk_words).reshape(classes, chunk_words)
    np.testing.assert_array_equal(prototypes[index].reshape(n, columns), rows)

    tail = (total - pooled) * row_words * 2
    fixed = len(header) + len(assignments) + tail
    line_count = len(payload) // LINE
    slots = cache_bytes // LINE
    misses = count_misses(index, width, slots)
    return dict(chunk_words=words, chunks=len(index), classes=classes, repeats=len(index)-classes,
                index_byte_width=kind.itemsize, header_bytes=len(header), index_bytes=len(assignments),
                payload_bytes=len(payload), raw_tail_bytes=tail, cold_read_bytes=fixed + len(payload),
                bounded_read_bytes=fixed + LINE * misses, bounded_line_misses=misses,
                bounded_line_references=len(index) * max(1, width // LINE),
                bounded_payload_workspace_bytes=cache_bytes,
                bounded_metadata_workspace_bytes=align(2 * line_count) + align(8 * slots))


def transpose_bytes(rows, mode):
    if mode == 1:
        return rows.tobytes()
    if mode == 2:
        r = rows.astype("<u2", copy=False).tobytes()
        return r[::2] + r[1::2]
    if mode == 3:
        r = rows.T.astype("<u2").tobytes()
        return r[::2] + r[1::2]
    if mode == 4:
        exponent = ((rows >> 7) & 255).astype("u1")
        sign_mantissa = ((rows & 127) | ((rows >> 8) & 128)).astype("u1")
        return exponent.T.tobytes() + sign_mantissa.T.tobytes()
    raise ValueError("unknown transform")


def untranspose_bytes(data, shape, mode):
    if mode in (0, 1):
        return np.frombuffer(data, dtype="<u2").reshape(shape).copy()
    low, high = np.frombuffer(data, dtype="u1").reshape(2, -1).astype("<u2")
    if mode == 4:
        rows = (low << 7) | (high & 127) | ((high & 128) << 8)
    else:
        rows = low | (high << 8)
    return rows.reshape(shape) if mode == 2 else rows.reshape(shape[::-1]).T.copy()


def coded_words(rows):
    modes = [(rows.tobytes(), 0)]
    modes.extend((zlib.compress(transpose_bytes(rows, mode), level=6), mode) for mode in range(1, 5))
    return min(modes, key=lambda record: len(record[0]))


def backrefs(tokens):
    previous = {}
    refs = np.zeros(len(tokens), dtype="u1")
    for i, token_id in enumerate(map(int, tokens)):
        last = previous.get(token_id, i)
        previous[token_id] = i
        refs[i] = i - last
    return refs


def residuals(rows, refs):
    out = rows.copy()
    take = np.flatnonzero(refs)
    out[take] ^= rows[take - refs[take]]
    return out


def literal_page(rows):
    blob, mode = coded_words(rows)
    return (blob, mode, 0, b"")


def predictive_page(rows, refs, kind, ids=b""):
    blob, mode = coded_words(residuals(rows, refs))
    return (blob, mode, kind, ids)


def length(record):
    return align(len(record[0]) + len(record[3]))


def paginate(pages, prior, rows, total):
    fields = []
    stream = bytearray()
    model_counts = Counter()
    for payload, mode, predictor, ids in pages:
        fields.append(ENTRY.pack(len(payload), mode, predictor, len(ids)))
        stream.extend(pad(payload + ids))
        model_counts[str(predictor)] += 1
    header = pad(PAGE_HEADER.pack(b"QKVPG001", rows.shape[1], len(pages), PAGE) + b"".join(fields))
    decoded, counts = unpack_pages(header, stream)
    np.testing.assert_array_equal(decoded, rows)
    tail = (total - len(rows)) * rows.shape[1] * 2
    return dict(read_bytes=len(header) + len(stream) + tail, page_directory_bytes=len(header),
                page_stream_bytes=len(stream), raw_tail_bytes=tail, modes=dict(model_counts),
                encoded_reference_bytes=sum(len(p[3]) for p in pages),
                predictor_fast_read_bytes=counts["predictor_rows"] * rows.shape[1] * 2,
                predictor_workspace_bytes=PAGE * rows.shape[1] * 2 if counts else 0,
                external_predictor_bytes=0, predictor_xor_words=counts["predictor_rows"] * rows.shape[1],
                literal_page_bytes_saved=sum(length(old) - length(new) for old, new in zip(prior, pages)),
                pages_below_literal=sum(length(new) < length(old) for old, new in zip(prior, pages)))


def unpack_pages(directory, stream):
    magic, cols, num, page_rows = PAGE_HEADER.unpack_from(directory)
    assert magic == b"QKVPG001" and page_rows == PAGE
    counts = Counter()
    position = 0
    decoded = []
    for i in range(num):
        payload_bytes, mode, predictor, ids_bytes = ENTRY.unpack_from(directory, PAGE_HEADER.size + i * ENTRY.size)
        blob = bytes(stream[position:position+payload_bytes])
        ids = bytes(stream[position+payload_bytes:position+payload_bytes+ids_bytes])
        position += align(payload_bytes + ids_bytes)
        assert mode in range(5) and predictor in range(4)
        restored = untranspose_bytes(zlib.decompress(blob) if mode else blob, (PAGE, cols), mode)
        if predictor == 1:
            refs = np.ones(PAGE, dtype="u1")
            refs[0] = 0
        elif predictor in (2, 3):
            refs = np.frombuffer(zlib.decompress(ids) if predictor == 3 else ids, dtype="u1")
        else:
            refs = ()
        for row, delta in enumerate(map(int, refs)):
            if delta:
                assert delta <= row
                restored[row] ^= restored[row - delta]
                counts["predictor_rows"] += 1
        decoded.append(restored)
    assert position == len(stream)
    return np.concatenate(decoded), counts


def page_models(rows, tokens, total):
    literal, previous, same_token, mixed = [], [], [], []
    previous_counts = np.zeros(17, dtype=np.int64)
    same_token_counts = np.zeros(17, dtype=np.int64)
    previous_ref = np.ones(PAGE, dtype="u1")
    previous_ref[0] = 0
    for start in range(0, len(rows), PAGE):
        page = rows[start:start + PAGE]
        same_ref = backrefs(tokens[start:start + PAGE])
        packed_refs = zlib.compress(same_ref.tobytes(), level=6)
        if len(packed_refs) < same_ref.nbytes:
            same = predictive_page(page, same_ref, 3, packed_refs)
        else:
            same = predictive_page(page, same_ref, 2, same_ref.tobytes())
        plain = literal_page(page)
        prior = predictive_page(page, previous_ref, 1)
        literal.append(plain)
        previous.append(prior)
        same_token.append(same)
        mixed.append(min((plain, prior, same), key=length))
        previous_counts += np.bincount(np.searchsorted(WIDTH_CUTS, residuals(page, previous_ref), side="right").ravel(),
                                       minlength=17)
        same_token_counts += np.bincount(np.searchsorted(WIDTH_CUTS, residuals(page, same_ref), side="right").ravel(),
                                         minlength=17)
    return dict(directory_entry_bytes=ENTRY.size, zlib_level=6,
                previous_residual_width_counts=previous_counts.tolist(),
                token_residual_width_counts=same_token_counts.tolist(),
                literal=paginate(literal, literal, rows, total),
                previous=paginate(previous, literal, rows, total),
                token=paginate(same_token, literal, rows, total),
                mixed=paginate(mixed, literal, rows, total))

"""Layer-zero joint BF16 classes in 128-byte-aligned files."""

from collections import OrderedDict
import struct

import numpy as np
import torch


LINE = TILE = 128
CACHE_ENTRIES = 256
HEADER = struct.Struct("<8sIIHH")
MAGIC = b"NATIVEKV"


def align(size):
    return (size + LINE - 1) // LINE * LINE


def pad(data):
    return data.ljust(align(len(data)), b"\0")


def words(tensor):
    assert tensor.device.type == "cpu" and tensor.dtype == torch.bfloat16
    return tensor.contiguous().view(torch.uint16).numpy().astype("<u2", copy=True)


def as_bf16(array):
    return torch.from_numpy(array.astype(np.uint16, copy=True)).view(torch.bfloat16)


def factors(inv_freq, positions):
    phase = torch.as_tensor(positions.astype(np.float32))[:, None] * torch.as_tensor(inv_freq)
    return phase.cos().bfloat16(), phase.sin().bfloat16()


def rotate(projected, inv_freq, positions, round_products=True):
    """Apply half-split Llama rotation to exact BF16 projection words."""
    cosine, sine = (factor[:, None] for factor in factors(inv_freq, positions))
    low, high = as_bf16(projected).chunk(2, dim=-1)
    if not round_products:
        cosine, sine, low, high = (tensor.float() for tensor in (cosine, sine, low, high))
    lower = low * cosine + (-high) * sine
    upper = high * cosine + low * sine
    return words(torch.cat((lower, upper), dim=-1).bfloat16())


def write_store(root, tokens, projected, current_tail, inv_freq):
    """Use native pre-rotation K and V at seal and the native raw tail."""
    root.mkdir()
    n, pair_count, groups, width = projected.shape
    assert n > 0 and n % TILE == 0 and pair_count == 2
    assert projected.shape[1:] == current_tail.shape[1:]
    assert inv_freq.shape == (width // 2,)
    row_bytes = 2 * pair_count * groups * width
    assert row_bytes % LINE == 0
    classes = {}
    index = np.empty(n, dtype="<u2")
    tokenbook = bytearray()
    with (root / "prototypes").open("wb") as bank:
        for position, (token, pair) in enumerate(zip(map(int, tokens), projected, strict=True)):
            payload = pair.tobytes()
            signature = (token, payload)
            prototype = classes.get(signature)
            if prototype is None:
                prototype = len(classes)
                assert prototype < 1 << 16
                classes[signature] = prototype
                bank.write(payload)
                tokenbook.extend(struct.pack("<I", token))
            index[position] = prototype
    (root / "header").write_bytes(pad(HEADER.pack(MAGIC, n, len(classes), groups, width)))
    (root / "inv_freq").write_bytes(pad(inv_freq.astype("<f4", copy=False).tobytes()))
    (root / "indices").write_bytes(pad(index.tobytes()))
    (root / "writer_tokens").write_bytes(pad(tokenbook))
    (root / "tail").write_bytes(current_tail.tobytes())
    token_count = len(set(map(int, tokens)))
    return dict(prototypes=len(classes), distinct_tokens=token_count, extra_token_classes=len(classes)-token_count,
                writer_projection_and_token_input_bytes=n * (row_bytes+4),
                writer_hash_entries=len(classes))


def read_store(root, visible, cache_entries=None):
    """Open the paid files and restore a visible prefix in chronological tiles."""
    raw_header = (root / "header").read_bytes()
    magic, sealed, count, groups, width = HEADER.unpack_from(raw_header)
    assert magic == MAGIC and len(raw_header) == LINE and sealed <= visible
    assert sealed % TILE == 0 and cache_entries in (None, CACHE_ENTRIES)
    inverse_bytes = (root / "inv_freq").read_bytes()
    assert len(inverse_bytes) == align(width // 2 * 4)
    inv_freq = np.frombuffer(inverse_bytes, dtype="<f4", count=width // 2).copy()
    row_bytes = 4 * groups * width
    miss_count = 0
    lru = OrderedDict()
    output = []
    with ((root / "prototypes").open("rb", buffering=0) as bank,
          (root / "indices").open("rb", buffering=0) as indices,
          (root / "tail").open("rb", buffering=0) as tail):
        if cache_entries is None:
            table = bank.read(count * row_bytes)
            assert len(table) == count * row_bytes
            miss_count = count
        for start in range(0, sealed, TILE):
            assignment_bytes = indices.read(2 * TILE)
            assert len(assignment_bytes) == 2 * TILE
            ids = np.frombuffer(assignment_bytes, dtype="<u2")
            records = []
            for prototype in map(int, ids):
                assert prototype < count
                offset = prototype * row_bytes
                if cache_entries is None:
                    records.append(table[offset:offset+row_bytes])
                    continue
                if prototype not in lru:
                    if len(lru) == cache_entries:
                        lru.popitem(last=False)
                    bank.seek(offset)
                    record = bank.read(row_bytes)
                    assert len(record) == row_bytes
                    lru[prototype] = record
                    miss_count += 1
                lru.move_to_end(prototype)
                records.append(lru[prototype])
            tile = np.frombuffer(b"".join(records), dtype="<u2").reshape(TILE, 2, groups, width).copy()
            tile[:, 0] = rotate(tile[:, 0], inv_freq, np.arange(start, start + TILE))
            output.append(tile)
        tail_bytes = tail.read((visible-sealed) * row_bytes)
        assert len(tail_bytes) == (visible-sealed) * row_bytes
        output.append(np.frombuffer(tail_bytes, dtype="<u2").reshape(-1, 2, groups, width))
    bill = dict(header_bytes=len(raw_header), inv_freq_bytes=len(inverse_bytes), index_bytes=2*sealed,
                prototype_reads=miss_count, prototype_bytes=miss_count*row_bytes,
                tail_bytes=len(tail_bytes))
    bill["read_bytes"] = sum(bill[name] for name in ("header_bytes", "inv_freq_bytes", "index_bytes",
                                                     "prototype_bytes", "tail_bytes"))
    bill["prototype_payload_workspace_bytes"] = (count if cache_entries is None else cache_entries) * row_bytes
    bill["compact_cache_metadata_bytes"] = 0 if cache_entries is None else align(2*count) + align(8*cache_entries)
    return np.concatenate(output), bill

"""Instrument the submitted growth replay with native-word, wire, and clock checks."""
from contextlib import ExitStack
from hashlib import sha256, shake_256
import json
import os
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

packed_dir, aggregate, scratch = map(Path, sys.argv[1:])
repo = Path(os.environ["K_ROOT_REPO"])
sys.path[:0] = [str(packed_dir), str(aggregate), str(repo / "artifacts/kv-cache-reuse/rolling-pilots/regional-hull/packed-backing")]
import growth_fixture as grow
import packed_backing
import packed_growth

grow.d.setup(repo)
receipt = json.loads((aggregate / "receipts/growth.json").read_bytes())
expected = json.loads((packed_dir / "packed-growth.json").read_bytes())
with np.load(Path(os.environ["K_ROOT_RAW"]) / "ruler-65536/layer_17.npz") as archive:
    bank = packed_backing.encode_bank(archive["k"][:, 0])

expected_keys = np.zeros((65536 + 64, 128), dtype="<u2")
expected_values = np.zeros_like(expected_keys)
expected_values[:, 16] = 0x3f80
for s in range(8, 17):
    word = struct.unpack("<I", struct.pack("<f", s * s))[0]
    assert word & 65535 == 0
    expected_keys[2**s:2**s + 64, :4] = word >> 16
for s in range(7, 16):
    expected_values[2**s + 77, 16] = 0xbf80
word = np.zeros((4, 128), "<f4")
word[:, 16] = 1
outputs = []

original_publish = grow.publish_at
original_get = packed_growth.QueryKeys.__getitem__
original_marks = grow.d.approx.acquired_tape
original_issue = grow.d.issue


def check_publish(m, path):
    q, k, v = original_publish(m, path)
    assert np.array_equal(q, 8 * np.eye(4, 128))
    assert np.array_equal(k, expected_keys[:m+64])
    assert np.array_equal(v, expected_values[:m+64])
    hot = np.flatnonzero(k[:m, 0] != 0)
    zero = np.flatnonzero(k[:m, 0] == 0)
    want_ids = np.sort(np.r_[hot, zero[:7768-len(hot)]])
    assert np.array_equal(want_ids, np.fromfile(path / "rank.bin", "<u2"))
    assert struct.unpack_from("<4Q", (path / "directory.bin").read_bytes()) == (0, m, m + 63, 7768)
    scale_weight = int(np.ceil(float(grow.iv.exp_bounds(np.array(0.), np.array(1e-6))[1]) * 2**42))
    for h in range(4):
        header = (path / f"head{h}.bin").read_bytes()
        assert len(header) == 69756
        a0 = np.zeros(128, "<f4")
        a0[h] = .5
        assert np.array_equal(np.frombuffer(header[:512], "<f4"), a0)
        assert np.array_equal(np.frombuffer(header[512:1024], "<f4"), np.zeros(128))
        assert np.array_equal(np.frombuffer(header[1024:66560], "<f4").reshape(128,128), np.eye(128))
        assert struct.unpack_from("<dqid", header, 66560) == (0., (m-7768)*scale_weight, -42, 1.)
        seed_message = f"K Li root finite characteristic f0 per phase 0, head {h}, version 1"
        assert header[-3168:] == shake_256(seed_message.encode()).digest(3168)
        assert (path / f"coef{h}.bin").read_bytes() == bytes([127, 0])*65536
    assert (path / "norm.bin").stat().st_size == 128
    assert sum((f.stat().st_size+127)//128*128 for f in path.iterdir() if f.name != "norm.bin") == 819072
    return q,k,v


def check_get(reader, order):
    result = original_get(reader, order)
    assert np.array_equal(expected_keys[order], result)
    assert np.array_equal(order[-64:], np.arange(reader.m, reader.m+64))
    packed = reader.writer
    assert packed.sizes == dict(shared=7768, cold_only=0, last_only=0, complement=reader.m-7768)
    resident = sum(len(getattr(store, part)) for name, store in packed.stores.items() if packed.sizes[name]
                   for part in ("bank", "directory", "exponents", "signed_mantissas"))
    bitmaps = sum((len(bits)+127)//128*128 for bits in packed.bitmaps)
    assert bitmaps == 2048 and packed.resident_bytes() == resident + bitmaps
    assert resident == sum(count for store in packed.initial_writes.values() for name, count in store.items()
                           if name.endswith(("_write_B", "_reread_B")))
    return result


def check_marks(m, ids, seed):
    original = json.dumps(["finite-root", "growth", m, 17, 0, m+63, 0], separators=(",",":")).encode()
    assert seed == [0x4B3307, *struct.unpack("<4I", sha256(original).digest()[:16])]
    selected, states, visits = original_marks(m, ids, seed)
    complete = grow.d.pr.ref.ClockForest(grow.d.pr.ref.dyadic_roots(m), seed).complete(m)
    assert np.array_equal(selected, complete[ids])
    return selected, states, visits


def check_issue(*args):
    state = original_issue(*args)
    assert state["stops"] == [13]*4
    assert state["words"].dtype == np.float32 and state["words"].tobytes() == word.tobytes()
    assert state["values"] == 64*256
    return state


with ExitStack() as stack:
    stack.enter_context(patch.object(grow, "publish_at", check_publish))
    stack.enter_context(patch.object(packed_growth.QueryKeys, "__getitem__", check_get))
    stack.enter_context(patch.object(grow.d.approx, "acquired_tape", check_marks))
    stack.enter_context(patch.object(grow.d, "issue", check_issue))
    work = Path(stack.enter_context(TemporaryDirectory(dir=scratch)))
    for control, target in zip(receipt, expected, strict=True):
        m = control["m"]
        actual = packed_growth.one(grow, bank, packed_backing.Backing, m, work, control)
        assert actual == target
        exact = actual["logical_exact_transfer"]
        assert exact["shared"] == dict(bank=384, directory=512, exponents=1002112, raw_suffix=0, signed_mantissas=994304)
        assert exact["selected_rank_bitmap_B"] == 1024 and exact["second_rank_on_dense_B"] == 0
        assert actual["packed_K_B"] == 819072 + 384 + 512 + 1002112 + 994304 + 16384 + 1024
        assert actual["V_B"] == 16384 and actual["norm_B"] == 128
        assert actual["pivot"] == [m]*4 and actual["output_sha256"] == sha256(word.tobytes()).hexdigest()
        outputs.append([m, m-7768, actual["clock_nodes"], actual["packed_K_B"], actual["fused_publication_K_B"]])
print(json.dumps(outputs))


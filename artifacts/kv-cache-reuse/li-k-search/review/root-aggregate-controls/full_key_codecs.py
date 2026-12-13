"""Actually encode/decode prespecified reversible whole-BF16-key controls."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import struct
import zlib

import numpy as np


HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
LINE = 128
HEADER = struct.Struct("<4sBBHQQQ")
NAMES = {1: "original_le", 2: "global_byte_planes", 3: "global_bit_planes",
         4: "coordinate_byte_planes", 5: "coordinate_bit_planes",
         6: "xor_coordinate_byte_planes", 7: "xor_coordinate_bit_planes"}
KINDS = ("mass_1_over_40", "RMS_value")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def pad(raw):
    return raw + bytes((-len(raw)) % LINE)


def rearrange(words, code):
    n, dim = words.shape
    assert words.dtype == np.dtype("<u2") and dim == 128
    data = words
    if code in (6, 7):
        data = words.copy()
        data[1:] = np.bitwise_xor(words[1:], words[:-1])
    octets = data.view("u1").reshape(n, dim, 2)
    if code == 1:
        return data.tobytes()
    if code == 2:
        return octets.reshape(-1, 2).T.copy().tobytes()
    if code == 3:
        bits = np.unpackbits(octets.reshape(-1, 2), axis=1, bitorder="little")
        return np.packbits(bits.T.reshape(-1), bitorder="little").tobytes()
    if code in (4, 6):
        return octets.transpose(1, 2, 0).copy().tobytes()
    if code in (5, 7):
        bits = np.unpackbits(octets, axis=2, bitorder="little")
        return np.packbits(bits.transpose(1, 2, 0).reshape(-1), bitorder="little").tobytes()
    raise ValueError(code)


def publish(words, code):
    transformed = rearrange(words, code)
    assert len(transformed) == words.nbytes
    payload = zlib.compress(transformed, level=9)
    descriptor = HEADER.pack(b"KZ01", code, 9, 128, len(words), words.nbytes, len(payload))
    frame = pad(descriptor) + pad(payload)
    return frame, len(payload)


def restore(frame):
    magic, code, level, dim, n, raw_length, compressed_length = HEADER.unpack_from(frame)
    assert magic == b"KZ01" and code in NAMES and level == 9 and dim == 128
    assert raw_length == 2 * n * dim and len(frame) == LINE + ((compressed_length + LINE - 1) // LINE) * LINE
    assert not any(frame[HEADER.size:LINE])
    payload = frame[LINE:LINE + compressed_length]
    assert not any(frame[LINE + compressed_length:])
    raw = zlib.decompress(payload)
    assert len(raw) == raw_length
    octets = np.frombuffer(raw, dtype="u1")
    if code == 1:
        words = octets.copy().view("<u2").reshape(n, dim)
    elif code == 2:
        words = octets.reshape(2, n * dim).T.copy().view("<u2").reshape(n, dim)
    elif code == 3:
        bits = np.unpackbits(octets, bitorder="little").reshape(16, n * dim).T
        words = np.packbits(bits, axis=1, bitorder="little").copy().view("<u2").reshape(n, dim)
    elif code in (4, 6):
        words = octets.reshape(dim, 2, n).transpose(2, 0, 1).copy().view("<u2").reshape(n, dim)
    else:
        bits = np.unpackbits(octets, bitorder="little").reshape(dim, 16, n).transpose(2, 0, 1)
        words = np.packbits(bits, axis=2, bitorder="little").copy().view("<u2").reshape(n, dim)
    if code in (6, 7):
        words = np.bitwise_xor.accumulate(words, axis=0)
    return np.asarray(words, dtype="<u2").tobytes()


def one_call(words):
    original = words.tobytes()
    sizes = []
    for code, name in NAMES.items():
        frame, payload_size = publish(words, code)
        assert restore(frame) == original
        sizes.append({"codec": name, "id": code, "payload_B": payload_size,
                      "frame_B": len(frame), "frame_sha256": sha(frame),
                      "decoded_sha256": sha(original)})
    chosen = min(sizes, key=lambda x: (x["frame_B"], x["id"]))
    return {"raw_K_B": len(original), "source_sha256": sha(original),
            "candidates": sizes, "selected_codec": chosen["codec"],
            "selected_frame_B": chosen["frame_B"],
            "publication_original_K_read_B": len(original),
            "publication_selected_frame_write_B": chosen["frame_B"],
            "query_byte_per_bit_array_B_if_bit_planes": 8 * len(original) if chosen["id"] in (3, 5, 7) else 0}


def main():
    all_rows = []
    counts = {}
    # The actual bit words include both zero signs in the native arrays. This
    # small separate control checks them even if a future panel contains none.
    edge = np.zeros((3, 128), dtype="<u2")
    edge[0, :8] = [0, 0x8000, 1, 0x8001, 0x3F80, 0xBF80, 0x7F7F, 0xFF7F]
    edge[1] = edge[0, ::-1]
    edge[2] = np.bitwise_xor(edge[0], edge[1])
    edge_hashes = {name: sha(restore(publish(edge, code)[0])) for code, name in NAMES.items()}
    assert set(edge_hashes.values()) == {sha(edge.tobytes())}
    panels = (("alice", SEARCH / "native-screen/capture", SEARCH / "aggregate-mass"),
              ("cpython", SEARCH / "aggregate-native/capture", SEARCH / "aggregate-native/results"))
    for label, capture, receipts in panels:
        for layer in (0, 13, 27):
            data = np.load(capture / f"layer-{layer:02}.npz", allow_pickle=False)
            primary = json.loads((receipts / f"receipt-{layer:02}.json").read_text())
            secondary = json.loads((receipts / f"incremental-{layer:02}.json").read_text())
            for c, s in zip(primary["calls"], secondary["calls"], strict=True):
                n = c["rows"]
                assert n == s["rows"]
                base = one_call(data["key_words"][:n])
                row = {"panel": label, "layer": layer, "rows": n, "codec": base, "comparisons": {}}
                arms = {a["cells"]: a for a in c["arms"]}
                modes = {m["mark_stage"]: m for m in s["modes"]}
                for kind in KINDS:
                    controls = arms[16]["closures"][kind]["moment"]["controls"]
                    other = controls["raw_allK_select_V_B"] - base["raw_K_B"]
                    assert other >= 0
                    new_full = base["selected_frame_B"] + other
                    cap_bills = [arms[b]["closures"][kind]["cap"]["cold_including_external_tape_B"] for b in (4, 16)]
                    cap_bills += [modes[m]["results"]["cap"][kind]["cold_including_external_tape_B"] for m in (False, True)]
                    methods = {f"primary_{b}": arms[b]["closures"][kind]["moment"] for b in (4, 16)}
                    methods["secondary_no_mark"] = modes[False]["results"]["moment"][kind]
                    comparison = {"unchanged_value_and_norm_B": other,
                                  "new_full_K_plus_selected_V_B": new_full,
                                  "old_full_K_plus_selected_V_B": controls["compressed_allK_select_V_B"],
                                  "methods": {}}
                    for method, item in methods.items():
                        assert item["controls"] == controls
                        cost = item["cold_including_external_tape_B"]
                        flag = cost < min(new_full, *controls.values(), *cap_bills)
                        count = counts.setdefault(f"{label}/{method}/{kind}", Counter())
                        count["wins_new_full_key"] += int(cost < new_full)
                        count["wins_all_old_controls_and_new_full_key"] += int(flag)
                        comparison["methods"][method] = {"cold_B": cost, "wins_all": flag}
                    row["comparisons"][kind] = comparison
                all_rows.append(row)
    output = {"zlib_version": zlib.ZLIB_VERSION, "zlib_runtime_version": zlib.ZLIB_RUNTIME_VERSION,
              "codec_plan_sha256": sha((HERE / "codec-plan.md").read_bytes()),
              "source_sha256": sha(Path(__file__).read_bytes()), "edge_decode_sha256": edge_hashes,
              "calls": all_rows, "strict_wins_out_of_12_per_panel": counts,
              "scope": "Post-result whole-key codec control. Actual reversible frames and original-word decoder. Cold source/index bytes; no runtime or physical scratch-traffic claim."}
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

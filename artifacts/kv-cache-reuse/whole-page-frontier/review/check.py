"""Independently recost frozen layer-zero whole-key page wires and receipt deltas."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import statistics
import struct
import zlib

import numpy as np


def read_json(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def align(length):
    return (length + 127) // 128 * 128


def pad(data):
    return data + bytes(align(len(data)) - len(data))


def unpack_bf16(words):
    return (words.astype("<u4") << 16).view("<f4").astype("<f8")


def encode_bf16(values):
    bits = values.astype("<f4").view("<u4")
    return ((bits + 0x7FFF + ((bits >> 16) & 1)) >> 16).astype("<u2")


def order_by_features(features, rows, width):
    if len(rows) <= width:
        return np.sort(rows)
    blocks = (len(rows) + width - 1) // width
    pivot = (blocks // 2) * width
    direction = np.argmax(np.var(features[rows, :], axis=0))
    order = np.argsort(features[rows, direction], kind="stable")
    return np.r_[
        order_by_features(features, rows[order[:pivot]], width),
        order_by_features(features, rows[order[pivot:]], width),
    ]


def wire(rows, span):
    chunks = []
    starts = [0]
    for offset in range(0, len(rows), span):
        page = rows[offset:offset + span]
        direct = page.tobytes()
        transpose = page.T.tobytes()
        planes = (page.T & 255).astype("u1").tobytes()
        planes += (page.T >> 8).astype("u1").tobytes()
        options = [b"\0" + direct]
        options += [bytes([mode]) + zlib.compress(data, 6)
                    for mode, data in enumerate((direct, transpose, planes), start=1)]
        chunk = pad(min(options, key=lambda x: (align(len(x)), len(x), x[0])))
        chunks.append(chunk)
        starts.append(starts[-1] + len(chunk) // 128)
    directory = pad(struct.pack(f"<{len(starts)}Q", *starts))
    return directory, chunks


def page_model(words, value_words, ids, label):
    layout, width = label.split("-")
    width = int(width)
    keys, values = map(unpack_bf16, (words, value_words))
    order = np.arange(len(words))
    if layout != "id":
        order = order_by_features(keys if layout == "keys" else values, order, width)
    pages = [order[a:a + width] for a in range(0, len(order), width)]
    directory, chunks = wire(words[order], width)
    bounds = np.stack([np.r_[keys[page].min(0), keys[page].max(0)] for page in pages])
    summary_dir, summary = wire(encode_bf16(bounds), 512)
    centers = np.stack([values[page].mean(0) for page in pages])
    page_by_class = np.empty(len(order), dtype=int)
    page_by_class[order] = np.arange(len(order)) // width
    return dict(
        pages=len(pages), full_payload=sum(map(len, chunks)), directory=len(directory),
        permutation=0 if layout == "id" else align(2 * len(order)),
        synopsis=len(summary_dir) + sum(map(len, summary)),
        key_sha256=digest(directory + b"".join(chunks)),
        synopsis_sha256=digest(summary_dir + b"".join(summary)),
        prices=np.array(list(map(len, chunks))),
        page_by_class=page_by_class, page_by_row=page_by_class[ids],
        value_norms=3 * align(4 * len(pages)),
        center_wires_sha256=digest(encode_bf16(centers).tobytes()),
    )


def history_calls(receipt):
    return {(h["id"], c["offset"]): c for h in receipt["histories"] for c in h["calls"]}


def sample_exact():
    # Four closed rows have values (1, +1/32) three times and (1, -1/32) once.
    # Four exact tail rows equal (1, 0). All scores vanish, so masses are integer counts.
    z, closed_mass = 8, 4
    q = Fraction(8) + Fraction(1, 256)
    residual, radius = Fraction(1, 16), Fraction(1, 32)
    assert residual**2 / (z * q) < (closed_mass * radius)**2 / (z * q)
    assert (closed_mass * radius)**2 / (z * q) < Fraction(1, 20)**2
    # Replace the two closed values with +1 and -1 (same respective counts).
    # Swapping the signs still gives center 0, radius 1, floor 1 and closed mass 4.
    # Both completions have original energy 4 and their exact outputs are +/- 1/4.
    assert Fraction(2**2, 8 * 4) > Fraction(1, 20)**2
    print("Rational witness: 1/2 ordinary closed mass, center bound < 1/64."
          " Opposite signs can force squared relative error 1/8.")


def main(args):
    def packet_json(name):
        return read_json(args.packet / name)

    screens = {name: packet_json(name + ".json.gz") for name in (
        "development-pages", "temporal-pages", "center-grant", "center-extrema", "center-box")}
    baseline = read_json(args.baseline)
    base_calls = history_calls(baseline)
    manifest_sha256 = digest(args.manifest.read_bytes())
    for name, receipt in screens.items():
        source = "page_centers.py" if name.startswith("center-") else "page_screen.py"
        assert receipt["source_sha256"] == digest((args.packet / source).read_bytes()), source
        assert receipt["baseline_sha256"] == digest(args.baseline.read_bytes())
        assert receipt["manifest_sha256"] == manifest_sha256
        assert receipt["group"] == 1
        if name.startswith("center-"):
            assert receipt["pages_sha256"] == digest((args.packet / "page_screen.py").read_bytes())

    models = {}
    checked = 0
    win_without_state = []
    for name, receipt in screens.items():
        for history in receipt["histories"]:
            pid = history["id"]
            folder = args.stores / pid
            wires = {key: (folder / key).read_bytes() for key in history["store_sha256"]}
            assert {key: digest(b) for key, b in wires.items()} == history["store_sha256"]
            magic, m, classes, stride = struct.unpack_from("<8sIII", wires["header.bin"])
            assert (magic, stride) == (b"JOINTKV2", 1024)
            ids = np.frombuffer(wires["indices.bin"], dtype="<u2", count=m)
            bank = np.frombuffer(wires["prototypes.bin"], dtype="<u2").reshape(classes, 2, 2, 128)
            for label, expected in history.get("key_pages", history.get("layouts", {})).items():
                if (pid, label) not in models:
                    models[pid, label] = page_model(bank[:, 0, 1], bank[:, 1, 1], ids, label)
                actual = models[pid, label]
                aliases = {"key_payload": "full_payload", "exact_key_sha256": "key_sha256"}
                assert expected == {key: actual[aliases.get(key, key)] for key in expected}, (pid, label)
            for call in history["calls"]:
                off = call["offset"]
                control = base_calls[pid, off]["methods"]["staged"]
                g0, g1 = (group["components"] for group in control["groups"])
                assert control["layer_bytes"] == sum(g0.values()) + sum(g1.values()) - control["shared_bytes"]
                fixed = control["layer_bytes"] - sum(
                    g1.get(key, 0) for key in ("keys", "coarse_keys", "residual_keys", "values"))
                for key, row in call["variants"].items():
                    label, mode = key.split("/")
                    model = models[pid, label]
                    if name.startswith("center-"):
                        if "layer_bytes" in row:
                            assert row["bound"] <= .05 and max(row["observed"]) <= row["bound"] + 1e-13
                            assert row["value_bytes"] % 256 == 0
                            assert row["layer_bytes"] == control["layer_bytes"] + row["delta"]
                        else:
                            assert row["bound"] > .05 and row["value_bytes"] is None
                        continue
                    checked += 1
                    closed = np.unpackbits(np.frombuffer(bytes.fromhex(row["mask"]), dtype="u1"),
                                           bitorder="little")[:model["pages"]].astype(bool)
                    assert len(closed) == model["pages"]
                    assert row["closed_pages"] == closed.sum()
                    assert row["closed_classes"] == closed[model["page_by_class"]].sum()
                    assert row["closed_rows"] == closed[model["page_by_row"]].sum()
                    page_read = model["prices"][~closed].sum()
                    assert row["page_reads"] == page_read
                    synopsis = model["synopsis"] if mode == "box" else (
                        align(4 * classes) if mode == "temporal-norm" else 0)
                    assert row["synopsis"] == synopsis
                    key_bytes = page_read + model["directory"] + model["permutation"] + synopsis
                    assert row["key_bytes"] == key_bytes
                    assert row["value_bytes"] % 256 == 0
                    assert row["fallback_bytes"] == 0
                    total = fixed + key_bytes + row["value_bytes"]
                    assert row["layer_bytes"] == total and row["delta"] == total - control["layer_bytes"]
                    assert max(row["observed"]) <= row["max_bound"] + 1e-13 and row["max_bound"] <= .05
                    if mode.startswith("temporal"):
                        state = 2 * align(4 * 6 * classes) + align(6 * 264)
                        assert row["state_read"] == state and row["state_write"] == state
                        assert row["delta_with_read"] == row["delta"] + state
                        assert row["delta_with_refresh"] == row["delta"] + 2 * state
                        if row["delta"] < 0:
                            insufficient = row["delta"] + 2 * align(4 * 6 * row["closed_classes"])
                            assert insufficient > 0
                            win_without_state.append(insufficient)

    assert checked == 480
    assert len(win_without_state) == 5
    print(f"Independently recosted {checked} matched cases from {len(models)} exact key page formats."
          f" Temporal best delta even with closed-class-only prior reads: +{min(win_without_state):,} B.")

    def rows(name, label):
        return [c["variants"][label] for c in history_calls(screens[name]).values()]

    development = screens["development-pages"]
    for label in development["histories"][0]["key_pages"]:
        assert sum(row["delta"] < 0 for row in rows("development-pages", label + "/.05")) == 18
        assert sum(row["delta"] < 0 for row in rows("development-pages", label + "/box")) == 0
    assert statistics.median(-row["delta"] for row in rows("development-pages", "id-4/.05")) == 316224
    ideal_center = rows("center-grant", "id-16/0.035")
    assert sum(row["delta"] < 0 for row in ideal_center) == 18
    assert statistics.median(-row["delta"] for row in ideal_center) == 141120
    assert statistics.median(row["closed_pages"] for row in ideal_center) == 126.5
    failed = [(c["offset"], label) for c in history_calls(screens["center-box"]).values()
              for label, row in c["variants"].items() if "delta" not in row]
    assert len(failed) == 4
    print(f"{len(ideal_center)} exact-grant ID-order width-16 center wins with median savings "
          f"{statistics.median(-row['delta'] for row in ideal_center):,.0f} B."
          f" Paid centers had {len(failed)} rejected setting/call combinations.")

    if args.replays:
        for name, file in (("development-pages", "plain"), ("temporal-pages", "temporal"),
                           ("center-grant", "grant"), ("center-extrema", "extrema"), ("center-box", "box")):
            got = read_json(args.replays / f"page-frontier-review-{file}.json.gz")
            want = dict(screens[name])
            used = {h["id"] for h in got["histories"]}
            want["histories"] = [h for h in want["histories"] if h["id"] in used]
            assert len(used) == 2 and got == want
        print("All 328 representative variant records exactly match their regenerated replay.")

    sample_exact()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("packet", "manifest", "stores", "baseline"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--replays", type=Path)
    main(parser.parse_args())

"""Chronological independent native source/side streams and canonical fine archive publication."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np

import wire

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
PREVIOUS = HERE.parent/"decode-workload"
SUBJECT = SEARCH/"append-fine"
CAPTURE = SEARCH/"decode-workload"/"capture"
CAP_DIGEST = "8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913"
SUBJECT_INDEX = "81fca7cc3f0b4166736914b35ee03d56e15af54bc7ee2df17b0cd644ee8ea20b"
sys.path.insert(0, str(PREVIOUS))
from sources import LAYERS, POSITIONS, arrays, file_hash, manifest, read, write
sys.path.insert(0, str(HERE.parent/"aggregate-mass"))
from arithmetic import block_writer, decode, grid, scalar_norms, sequential


def reader_files(home, g):
    return home/f"desc-{g}", home/f"ends-{g}", home/"frames"


def spectrum(count):
    return wire.filled(b"SM01" + wire.uint(16, 2) + wire.uint(128, 2) + wire.uint(count, 4), wire.LINE)


def native_capture(layer):
    header = manifest(CAP_DIGEST)
    return arrays(header, layer)


def read_page_update(port, slot, slots_per_page, value):
    page_no, item = divmod(slot, slots_per_page)
    width = len(value)
    assert width*slots_per_page == wire.LINE
    previous = wire.exact_read(port, page_no*wire.LINE, wire.LINE) if item else b""
    line = bytearray(previous or bytes(wire.LINE))
    assert not any(line[item*width:])
    line[item*width:(item+1)*width] = value
    return len(previous), wire.exact_write(port, page_no*wire.LINE, line)


def check_old(view, old):
    legacy_p = bytearray(view.header)
    legacy_n = bytearray(view.header)
    for b in view.blocks:
        raw = b.endpoints+b.high+b.low
        legacy_p.extend(raw)
        legacy_n.extend(wire.to_nibbles(raw))
    old_wires = [sequential(bytes(p)) for p in (legacy_p, legacy_n)]
    choice = min(range(2), key=lambda i: len(old_wires[i]))
    winner = old_wires[choice]
    assert len(legacy_p) == old["raw_snapshot_read_B"]
    assert ("planes", "nibbles")[choice] == old["format"]
    assert len(winner) == old["global_snapshot_write_B"] and wire.sha(winner) == old["selected_sha256"]
    return {"global_frame_B":len(winner), "layout":old["format"], "sha256":wire.sha(winner),
            "raw_B":len(legacy_p), "global_selected_raw_plane_sha256":wire.sha(legacy_p)}


def writer(root, src):
    """src contains ingress only. At each seal, native ports end 64 rows past the new frozen pool."""
    old_receipt = read(PREVIOUS/f"backing-{src['layer']:02}.json")
    assert old_receipt["layer_sha256"] == file_hash(CAPTURE/f"layer-{src['layer']:02}.npz")
    current_rows = 0
    events, cuts = [], {}
    prior_immutable = sha256()
    expected_ends = []
    with ExitStack() as stack:
        open_stream = lambda label: stack.enter_context((root/label).open("w+b", buffering=0))
        desc, ends, frames = (open_stream(s) for s in ("desc", "ends", "frames"))
        sdesc, means, radii, norms = (open_stream(s) for s in ("sdesc", "means", "radii", "norms"))
        key, value = (open_stream(s) for s in ("ingress_K", "ingress_V"))
        init = {"fine":wire.exact_write(desc, 0, wire.root_wire(0, 0, 0)),
                "spectral":wire.exact_write(sdesc, 0, spectrum(0)), "norm":0}
        for j in range(127):
            due = (j+1)*128+64
            # Common ingress fixture is outside the candidate method's bill. No future word is addressable.
            for port, words in ((key, src["key_words"]), (value, src["value_words"])):
                wire.exact_write(port, current_rows*256, words[current_rows:due].tobytes())
                assert port.seek(0, 2) == due*256
            current_rows = due
            source_offset = j*32768
            kstage = wire.exact_read(key, source_offset, 32768)
            kw = np.frombuffer(kstage, "<u2").reshape(128, 128)
            e = grid(kw)
            dk = decode(kw, e)
            assert int(np.abs(dk).max()) < 2**53
            # One audited original K gather feeds both fine and spectral constructors.
            primitive = block_writer(kw, dk)
            canonical = primitive.endpoint + primitive.hiwire + primitive.lowire
            frame, winner, trials = wire.candidates(canonical, j, e, primitive.endpoint+primitive.nibble)
            vstage = wire.exact_read(value, source_offset, 32768)
            vw = np.frombuffer(vstage, "<u2").reshape(128, 128)
            norm_packet = scalar_norms(vw)[0].tobytes()
            mean = primitive.mean[16].astype("<i2").tobytes()
            radius = wire.uint(primitive.radius[16], 2)
            prior = wire.exact_read(desc, 0, wire.LINE)
            count, old_grid, start, old_dir_B = wire.root_fields(prior)
            assert count == j and start == (expected_ends[-1] if expected_ends else 0)
            next_grid = min(e, old_grid) if j else e
            end = start + len(frame)
            written = wire.exact_write(frames, start, frame)
            before, line = read_page_update(ends, j, 16, wire.uint(end, 8))
            fd = wire.exact_write(desc, 0, wire.root_wire(j+1, next_grid, end))
            fine = {"original_K_B":len(kstage), "descriptor_read_B":len(prior), "descriptor_write_B":fd,
                    "frame_write_B":written, "previous_directory_read_B":before, "directory_write_B":line}
            start_spec = wire.exact_read(sdesc, 0, wire.LINE)
            assert start_spec == spectrum(j)
            sw = wire.exact_write(means, j*256, mean)
            rb, rw = read_page_update(radii, j, 64, radius)
            spec = {"descriptor_read_B":len(start_spec), "descriptor_write_B":wire.exact_write(sdesc,0,spectrum(j+1)),
                    "mean_write_B":sw, "previous_radius_read_B":rb, "radius_write_B":rw}
            norm = {"original_V_B":len(vstage), "norm_write_B":wire.exact_write(norms, j*256, norm_packet)}
            previous = old_receipt["fine_snapshots"][j]
            assert previous["spectral_mean_sha256"] == wire.sha(mean)
            assert previous["spectral_radius_sha256"] == wire.sha(radius)
            assert previous["immutable_norm_packet_sha256"] == wire.sha(norm_packet)
            assert previous["key_grid"] == e and previous["cumulative_key_grid"] == next_grid
            # Observers use independent file handles and the framing decoder. Their reads do not enter fine/spec/norm.
            old_archive = prior_immutable.copy().hexdigest()
            prior_immutable.update(frame)
            expected_ends.append(end)
            with (root/"frames").open("rb", buffering=0) as fp:
                assert wire.sha(wire.exact_read(fp, 0, start)) == old_archive
                selected = wire.exact_read(fp, start, end-start)
                assert wire.inverse(selected, j) == (canonical, e)
                assert fp.read(1) == b""
            found_desc = (root/"desc").read_bytes()
            found_ends = (root/"ends").read_bytes()
            assert wire.root_fields(found_desc) == (j+1, next_grid, end, wire.aligned(8*(j+1)))
            assert found_ends == wire.directory(expected_ends)
            row = {"seq":j, "first_row":j*128, "seal_at_rows":due, "K_source_extent":[source_offset,len(kstage)],
                   "V_source_extent":[source_offset,len(vstage)], "block_grid":e, "prefix_grid":next_grid,
                   "K_words_sha256":wire.sha(kstage), "V_words_sha256":wire.sha(vstage), "raw_fine_sha256":wire.sha(canonical),
                   "directory_sha256":wire.sha(found_ends), "descriptor_sha256":wire.sha(found_desc),
                   "frame_prefix_sha256":prior_immutable.hexdigest(), "end":end, "winner":winner, "trials":trials,
                   "mean_sha256":wire.sha(mean),"radius_sha256":wire.sha(radius),"norm_sha256":wire.sha(norm_packet),
                   "writes":{"fine":fine, "spectral":spec, "norm":norm}}
            events.append(row)
            if j+1 in (1, 15, 16, 17, 31, 63, 64, 65, 126, 127):
                (root/f"desc-{j+1}").write_bytes(found_desc)
                (root/f"ends-{j+1}").write_bytes(found_ends)
                if j+1 in (31,127):
                    (root/f"spectral-{j+1}").write_bytes((root/"sdesc").read_bytes()+(root/"means").read_bytes()
                                                          +(root/"radii").read_bytes())
                    (root/f"norms-{j+1}").write_bytes((root/"norms").read_bytes())
        # Reopen all saved short descriptors against the final extended frame file.
        for g in (1, 15, 16, 17, 31, 63, 64, 65, 126, 127):
            view, cold = wire.read_paths(reader_files(root,g), g)
            prior_snapshot = old_receipt["fine_snapshots"][g-1]
            assert cold["sources"]["frames_B"] == events[g-1]["end"]
            global_wire = check_old(view, prior_snapshot)
            assert global_wire["global_selected_raw_plane_sha256"] == cold["canonical_sha256"]
            out = {"index":cold,"legacy":global_wire}
            if g in (31,127):
                sw = (root/f"spectral-{g}").read_bytes()
                nw = (root/f"norms-{g}").read_bytes()
                assert wire.sha(sw) == prior_snapshot["spectrum_wire_sha256"]
                assert wire.sha(nw) == prior_snapshot["norm_wire_sha256"]
                out.update(spectral_B=len(sw), norms_B=len(nw), spectral_sha256=wire.sha(sw), norms_sha256=wire.sha(nw))
            cuts[str(g)] = out
    for g in (1,16,17,31,64,65,127):
        subtotal = sum(sum(e["writes"]["fine"].values()) for e in events[:g]) + init["fine"]
        assert subtotal == 32768*g + events[g-1]["end"] + 128*(4*g+1-(g+15)//16)
    return {"layer":src["layer"], "capture":CAP_DIGEST, "initial_writes_B":init, "events":events, "views":cuts}


def build(root, layer):
    src = native_capture(layer)
    src["layer"] = layer
    return src, writer(root, src)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer", type=int, choices=LAYERS)
    p.add_argument("--output", type=Path, required=True)
    opts = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        _, result = build(Path(tmp), opts.layer)
    write(opts.output, result)

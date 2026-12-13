"""Independently serialize and cold-read the append archive, every global fine snapshot and all full-prefix candidates."""
import argparse
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import struct
import sys
import tempfile
import zlib

import numpy as np

from sources import CAP, D, HERE, POSITIONS, arrays, file_hash, manifest, sha, write

REVIEW = HERE.parent
CODECS = REVIEW / "key-codecs"
assert file_hash(CODECS / "check.py") == "cdf16716d41295b86b2d455fbfdc59a1c705dce7fdd65e3e52da71299984757a"
assert file_hash(CODECS / "planes.c") == "e3167b9a7eeb8ded25d54ca2860043a85e9c8dd05144ab6ab0e7546a91cb2765"
spec = spec_from_file_location("prior_seven_layout_audit", CODECS / "check.py")
prior = module_from_spec(spec)
spec.loader.exec_module(prior)
sys.path.insert(0, str(REVIEW / "aggregate-mass"))
from arithmetic import block_writer, decode, grid, pad, scalar_norms, sequential, summary_wire

CODES = prior.CODECS


def directory(ends):
    return pad(b"".join(x.to_bytes(8,"little") for x in ends))


def descriptor(ends):
    return pad(b"ABK1\x01\x08\x80\x00" + len(ends).to_bytes(8,"little")
               + (ends[-1] if ends else 0).to_bytes(8,"little")
               + len(directory(ends)).to_bytes(8,"little"))


def candidates(layouts, source):
    result, trials = [], []
    for code,name in enumerate(CODES,1):
        data = layouts.publish(source,code)
        words, comp = layouts.open_frame(data)
        assert words == source
        result.append({"id":code,"codec":name,"payload_B":comp,"frame_B":len(data),
                       "padding_and_header_B":len(data)-comp,"frame_sha256":sha(data)})
        trials.append(data)
    selected = min(result, key=lambda r:(r["frame_B"],r["id"]))
    return trials[selected["id"]-1], {"candidates":result,"winner":selected,"rows":len(source)//256,
        "raw_B":len(source),"original_words_sha256":sha(source),
        "encode_input_B_summed_over_candidates":len(source)*7,
        "inverse_output_B_summed_over_candidates":len(source)*7,
        "inverse_payload_input_B_summed_over_candidates":sum(d["payload_B"] for d in result),
        "one_byte_per_bit_array_capacity_for_bit_transforms_B":len(source)*8,
        "zlib_runtime":zlib.ZLIB_RUNTIME_VERSION}


def fetch(desc, pointers, frame_data, tail, layouts):
    # Decode from root metadata and exactly the bounded, paid frame/directory/raw-tail bytestreams.
    assert len(desc)==128 and desc[:8] == b"ABK1\x01\x08\x80\x00"
    count, extent, directory_B = struct.unpack_from("<QQQ",desc,8)
    assert desc[32:] == bytes(96) and len(frame_data) == extent
    assert len(pointers)==directory_B==128*((count+15)//16)
    assert pointers[8*count:] == bytes(len(pointers)-8*count)
    start, maxbit = 0,0
    restored = bytearray()
    for j in range(count):
        end = int.from_bytes(pointers[j*8:(j+1)*8],"little")
        assert start < end <= extent and not end%128
        frame = bytes(frame_data[start:end])
        assert int.from_bytes(frame[8:16],"little") == 128
        block, comp = layouts.open_frame(frame)
        assert comp > 0 and len(block)==32768
        restored.extend(block)
        if frame[4] in (3,5,7):
            maxbit = 32768*8
        start = end
    assert start == extent and len(tail)%256==0
    restored.extend(tail)
    sources = {"descriptor_B":len(desc),"directory_B":len(pointers),
               "all_immutable_frames_B":len(frame_data),"unsealed_original_K_B":len(tail)}
    return restored, {"blocks":count,"tail_rows":len(tail)//256,"sources":sources,
        "cold_K_B":sum(sources.values()),"descriptor_sha256":sha(desc),"directory_sha256":sha(pointers),
        "decoded_K_sha256":sha(restored),"decoded_K_B":len(restored),"max_one_byte_per_bit_decode_array_B":maxbit}


def native(original):
    compressed = zlib.compress(original,9)
    possibility = pad(struct.pack("<QQ", len(original),len(compressed)))+pad(compressed)
    if len(possibility)<len(original):
        stored, mode = possibility, "native_zlib9"
        raw_B, compressed_B = struct.unpack_from("<QQ",stored)
        assert zlib.decompress(stored[128:128+compressed_B]) == original and raw_B==len(original)
    else:
        stored,mode = original,"raw"
    return {"raw_B":len(original),"selected_B":len(stored),"selected_form":mode,
            "stored_sha256":sha(stored),"decoded_sha256":sha(original),"compressed_payload_B":len(compressed)}


def fine_write(key_words, value_words):
    planes, nibbles = bytearray(),bytearray()
    prefix_grid = 127
    l2, min_grid = [],[]
    events = []
    for j in range(127):
        key = key_words[128*j:128*(j+1)].copy()
        val = value_words[128*j:128*(j+1)].copy()
        e = grid(key)
        block = block_writer(key,decode(key,e))
        min_grid.append(e)
        prefix_grid = min(prefix_grid,e)
        planes.extend(block.endpoint+block.hiwire+block.lowire)
        nibbles.extend(block.endpoint+block.nibble)
        header = pad(struct.pack("<4sIh",b"LP01",128*(j+1),prefix_grid))
        p, n = bytes(header+planes),bytes(header+nibbles)
        wires = [(sequential(p),"planes"),(sequential(n),"nibbles")]
        selected, form = min(wires,key=lambda t:len(t[0]))
        assert len(p)==len(n)==128+8704*(j+1)
        codes,_,_ = scalar_norms(val)
        l2.append(block)
        event = {"seal":j+1,"key_grid":e,"cumulative_key_grid":prefix_grid,"format":form,
            "raw_snapshot_read_B":len(p),"global_snapshot_write_B":len(selected),"selected_sha256":sha(selected),
            "bytes_fed_to_two_DEFLATE_candidates":len(p)+len(n),
            "spectral_mean_sha256":sha(block.mean[16].astype("<i2").tobytes()),
            "spectral_radius_sha256":sha(int(block.radius[16]).to_bytes(2,"little")),
            "immutable_norm_packet_sha256":sha(codes.tobytes())}
        if j+1 in (31,127):
            event["spectrum_wire_sha256"] = sha(summary_wire(l2,16))
            event["norm_wire_sha256"] = sha(scalar_norms(value_words[:128*(j+1)])[0].tobytes())
        events.append(event)
    return events


def run(layer, digest):
    data = manifest(digest)
    a = arrays(data,layer)
    key,value=a["key_words"],a["value_words"]
    fine = fine_write(key,value)
    print(f"Layer {layer} republished all {len(fine)} global fine snapshots",flush=True)
    with tempfile.TemporaryDirectory(prefix="decode-workload-layout-review-") as temp:
        enc = prior.Layouts(temp)
        body, ends, blocks = bytearray(),[],[]
        for j in range(128):
            raw = key[128*j:128*(j+1)].tobytes(order="C")
            frame,rec = candidates(enc,raw)
            start = len(body)
            # Full bytes for previous blocks are immutable; a new end appends one slot.
            body.extend(frame)
            ends.append(len(body))
            rec.update({"block":j,"first_row":128*j,"start_byte":start,"end_byte":len(body),
                        "writer":{"original_K_refetch_B":len(raw),"frame_write_B":len(frame),
                           "descriptor_prior_read_B":128,"descriptor_write_B":128,
                           "directory_prior_line_read_B":128*int(j%16!=0),"directory_line_write_B":128},
                        "descriptor_sha256":sha(descriptor(ends)),"directory_sha256":sha(directory(ends))})
            blocks.append(rec)
        print(f"Layer {layer} inverse-checked 896 block candidates",flush=True)
        calls = []
        for pos in POSITIONS:
            n = pos+1
            source = key[:n].tobytes()
            frame,whole = candidates(enc,source)
            assert enc.open_frame(frame)[0] == source
            record = {"position":pos,"rows":n,"whole_prefix_seven":whole,"native_prefix":native(source)}
            for lbl,count in (("append_complete_blocks",n//128),("append_frozen_pool",(n-64)//128)):
                snapshot = ends[:count]
                # Exclude all later bytes before making the cold decoder call, including the next pointer.
                keys, info = fetch(descriptor(snapshot),directory(snapshot),
                    memoryview(body)[:snapshot[-1]],key[128*count:n].tobytes(),enc)
                assert keys==source
                record[lbl] = info
            calls.append(record)
            print(f"Layer {layer}, {n} rows: seven whole-prefix frames and both cold directories",flush=True)
    return {"layer":layer,"capture_manifest_sha256":digest,"layer_sha256":file_hash(CAP/f"layer-{layer:02}.npz"),
            "fine_snapshots":fine,"blocks":blocks,"calls":calls,
            "block_winner_codec_counts":dict(Counter(x["winner"]["codec"] for x in blocks))}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("layer",type=int,choices=(0,13,27))
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    write(a.output or HERE/f"backing-{a.layer:02}.json",run(a.layer,a.manifest_sha256))

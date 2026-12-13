"""Losslessly transport the actual selected KZ01 files without their repeated original prefixes."""
import argparse
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import struct
import tempfile
import zlib

from schedule import NEW, SEARCH, digest, file_sha, save

MAGIC = b"SKZF\x01\x00\x00\x00"
HEADER = struct.Struct("<8sI8s")
ENTRY = struct.Struct("<IIII32s128s")


def layouts(work):
    module_path = SEARCH/"review"/"key-codecs"/"check.py"
    assert file_sha(module_path) == "cdf16716d41295b86b2d455fbfdc59a1c705dce7fdd65e3e52da71299984757a"
    assert file_sha(module_path.with_name("planes.c")) == "e3167b9a7eeb8ded25d54ca2860043a85e9c8dd05144ab6ab0e7546a91cb2765"
    spec = spec_from_file_location("sealed_kz01",module_path)
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.Layouts(work)


def pack(files, bundle, codec):
    clear = bytearray()
    previous = b""
    for pos in NEW:
        measured = (files/f"whole-{pos}.kz").read_bytes()
        source,_ = codec.open_frame(measured)
        assert len(source) == (pos+1)*256 and source.startswith(previous)
        suffix = source[len(previous):]
        canonical = codec.publish(source,measured[4])
        fallback = b"" if canonical == measured else measured
        clear.extend(ENTRY.pack(pos,len(suffix),len(measured),len(fallback),
                                hashlib.sha256(measured).digest(),measured[:128]))
        clear.extend(suffix)
        clear.extend(fallback)
        previous = source
    version = zlib.ZLIB_RUNTIME_VERSION.encode()
    assert len(version) <= 8
    bundle.write_bytes(HEADER.pack(MAGIC,len(NEW),version)+zlib.compress(clear,9))


def unpack(bundle, codec):
    data = bundle.read_bytes()
    magic,count,version = HEADER.unpack_from(data)
    assert magic == MAGIC and count == len(NEW) and version.rstrip(b"\x00").decode() == zlib.ZLIB_RUNTIME_VERSION
    stream = zlib.decompressobj()
    clear = stream.decompress(data[HEADER.size:])
    assert stream.eof and not stream.unused_data and not stream.unconsumed_tail
    source,at = bytearray(),0
    for expected in NEW:
        pos,suffix_n,frame_n,fallback_n,h,header = ENTRY.unpack_from(clear,at)
        at += ENTRY.size
        assert pos == expected and suffix_n == (pos+1)*256-len(source)
        assert fallback_n in (0,frame_n) and frame_n%128 == 0 and 0 < frame_n
        assert at+suffix_n+fallback_n <= len(clear) and header[:4] == b"KZ01" and 1 <= header[4] <= 7
        source.extend(clear[at:at+suffix_n])
        at += suffix_n
        if fallback_n:
            frame = clear[at:at+fallback_n]
            at += fallback_n
        else:
            frame = codec.publish(bytes(source),header[4])
        assert frame[:128] == header and len(frame) == frame_n and hashlib.sha256(frame).digest() == h
        assert codec.open_frame(frame)[0] == source
        yield pos, frame, bool(fallback_n)
    assert at == len(clear)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("bundle",type=Path)
    ap.add_argument("--pack-from",type=Path,help="directory of actual measured whole-position.kz files")
    ap.add_argument("--compare-with",type=Path,help="compare every unpacked byte with the original files")
    ap.add_argument("--extract-to",type=Path,help="write every reconstructed original KZ01 file here")
    ap.add_argument("--receipt",type=Path)
    a=ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        codec=layouts(tmp)
        if a.pack_from is not None:
            pack(a.pack_from,a.bundle,codec)
        if a.extract_to:
            a.extract_to.mkdir(parents=True,exist_ok=True)
        entries=[]
        for pos,frame,fallback in unpack(a.bundle,codec):
            name=f"whole-{pos}.kz"
            if a.compare_with:
                assert (a.compare_with/name).read_bytes() == frame
            if a.extract_to:
                assert (a.extract_to/name).write_bytes(frame) == len(frame)
            entries.append({"position":pos,"frame_B":len(frame),"frame_sha256":digest(frame),"literal_fallback":fallback})
        if a.receipt:
            save(a.receipt,{"bundle_sha256":file_sha(a.bundle),"bundle_B":a.bundle.stat().st_size,
                 "reconstructed_frame_B":sum(e["frame_B"] for e in entries),"frames":entries,
                 "compared_byte_for_byte_to_measured_files":bool(a.compare_with),
                 "external_model_or_capture_needed_to_extract":False,"zlib_runtime":zlib.ZLIB_RUNTIME_VERSION})


if __name__ == "__main__":
    main()

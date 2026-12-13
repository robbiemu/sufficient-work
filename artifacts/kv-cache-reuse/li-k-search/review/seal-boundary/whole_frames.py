"""Rebuild seven candidate KZ01 files using NumPy and compare both bundle decoders with physical measured bytes."""
import argparse
from pathlib import Path
import struct
import sys
import tempfile
import zlib

from boundary_common import CAP_SHA, HERE, KINDS, LAYERS, NEW, SUBJECT, arrays, digest, file_hash, read, write

sys.path.insert(0,str(HERE.parent/'root-aggregate-controls'))
import full_key_codecs as numpy_codec
sys.path.insert(0,str(SUBJECT))
import frame_bundle as delivery


def exact_zlib(payload, length=None):
    member = zlib.decompressobj()
    decoded = member.decompress(payload) if length is None else member.decompress(payload,length+1)
    assert member.eof and not member.unused_data and not member.unconsumed_tail
    assert length is None or len(decoded) == length
    return decoded


def trials(words, claim):
    raw = words.tobytes()
    assert claim['original_words_sha256'] == digest(raw) and claim['raw_B'] == len(raw) and claim['rows'] == len(words)
    frames=[]
    assert len(claim['candidates']) == 7
    for code,r in enumerate(claim['candidates'],1):
        frame,comp = numpy_codec.publish(words,code)
        header = struct.unpack_from('<4sBBHQQQ',frame)
        assert header == (b'KZ01',code,9,128,len(words),len(raw),comp)
        assert frame[32:128] == bytes(96) and frame[128+comp:] == bytes(-comp%128)
        assert len(exact_zlib(frame[128:128+comp],len(raw))) == len(raw) and numpy_codec.restore(frame) == raw
        got = dict(id=code,codec=numpy_codec.NAMES[code],payload_B=comp,frame_B=len(frame),
                   padding_and_header_B=len(frame)-comp,frame_sha256=digest(frame))
        assert r == got, (code,len(words),'frame candidate')
        frames.append((frame,got))
    chosen,record = min(frames,key=lambda t:(len(t[0]),t[1]['id']))
    assert record == claim['winner']
    assert claim['packed_C_layout_destination_B'] == len(raw)
    assert claim['all_seven_aligned_candidate_frames_held_B'] == sum(len(f) for f,r in frames)
    assert claim['historical_byte_per_bit_array_reference_B'] == 8*len(raw)
    assert claim['encode_input_B_summed_over_candidates'] == claim['inverse_output_B_summed_over_candidates'] == 7*len(raw)
    assert claim['inverse_payload_input_B_summed_over_candidates'] == sum(r['payload_B'] for f,r in frames)
    return chosen


def run(layer,physical):
    folder = SUBJECT/'results'/f'layer-{layer:02}'/'full'
    nominal = physical/f'layer-{layer:02}'
    # The reproduction script retains individual .kz files in the full/ subdirectory.
    measured_dir = nominal/'full' if (nominal/'full').is_dir() else nominal
    assert set(p.name for p in measured_dir.glob('whole-*.kz')) == {f'whole-{i}.kz' for i in NEW}
    writer = read(folder/'writer.json')
    calls = read(folder/'receipt.json')['calls']
    bundle = folder/'whole-frames.bundle'
    trans = read(folder/'bundle.json')
    data = bundle.read_bytes()
    assert digest(data) == trans['bundle_sha256'] and len(data) == trans['bundle_B']
    assert zlib.ZLIB_RUNTIME_VERSION == '1.3.2' and data[:8] == b'SKZF\x01\0\0\0'
    count = int.from_bytes(data[8:12],'little')
    assert count == 32 and data[12:20] == b'1.3.2\0\0\0'
    clear = exact_zlib(data[20:])
    offset = 0
    prefix = bytearray()
    src = arrays(layer)['key_words']
    entries = []
    with tempfile.TemporaryDirectory(prefix='boundary-delivery-review-') as tmp:
        decoded = delivery.unpack(bundle,delivery.layouts(tmp))
        for pos,w,call,entry,unpacked in zip(NEW,writer['whole_prefixes'],calls,trans['frames'],decoded,strict=True):
            fp,frame,flag = unpacked
            assert pos == fp == call['position'] == w['position'] == entry['position']
            p,delta,extent,fallback = struct.unpack_from('<IIII',clear,offset)
            sha,header = clear[offset+16:offset+48],clear[offset+48:offset+176]
            offset += 176
            assert p == pos and delta == 256*(pos+1)-len(prefix) and fallback == 0 and flag is False
            prefix.extend(clear[offset:offset+delta])
            offset += delta
            native = src[:pos+1]
            assert prefix == native.tobytes() and extent == len(frame) and sha.hex() == digest(frame)
            measured = (measured_dir/f'whole-{pos}.kz').read_bytes()
            winner = trials(native,w)
            assert winner == measured == frame and header == winner[:128]
            assert entry == dict(position=pos,frame_B=extent,frame_sha256=sha.hex(),literal_fallback=False)
            assert w['writer'] == dict(whole_prefix_original_K_reads_B=256*(pos+1),whole_prefix_selected_frame_writes_B=len(measured))
            for kind in KINDS:
                issued = next(r for r in call['decisions'] if (r['method'],r['criterion']) == ('whole_prefix_seven',kind))
                assert issued['sources']['selected_K_frame_B'] == extent
                assert issued['decoded_full_K_sha256'] == digest(prefix) and issued['decoded_full_K_rows'] == pos+1
            entries.append(dict(position=pos,layout=frame[4],physical_and_both_reconstructions_sha256=sha.hex(),
                                original_K_sha256=digest(prefix),selected_frame_B=extent,source_suffix_B=delta))
            print(f'Physical and delivered {pos} at layer {layer} match all candidate receipts',flush=True)
    assert len(clear)==offset and len(entries)==32
    extent=sum(e['selected_frame_B'] for e in entries)
    assert extent == trans['reconstructed_frame_B']
    return dict(layer=layer,capture_sha256=CAP_SHA,bundle_sha256=file_hash(bundle),bundle_B=len(data),
                original_aligned_frame_B=extent,compared_physical_files=len(entries),candidate_inverses=7*len(entries),
                layout_implementation='Original NumPy seven-way writer and inverse cross-checked against the current C codec.',
                literal_fallbacks=0,frames=entries)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('physical',type=Path,help='Root of measured layer-NN/whole-*.kz or regenerated results/layer-NN/full/whole-*.kz')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer,a.physical))

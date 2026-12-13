"""Chronological independent writers for the two fine archives, immediate full-K, spectrum and each RMS installation."""
import argparse
from hashlib import sha256
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np

from boundary_common import CAP_SHA, HERE, LAYERS, METHODS, SUBJECT, arrays, digest, read, write
from whole_frames import trials

sys.path.insert(0,str(HERE.parent/'finer-cap'))
import archive_review as eight
sys.path.insert(0,str(HERE.parent/'append-fine'))
import wire as four
from arithmetic import block_writer,decode,grid,scalar_norms


def put(path,offset,data):
    with path.open('r+b',buffering=0) as out:
        out.seek(offset)
        assert out.write(data)==len(data)
    return len(data)


def get(path,offset,size):
    with path.open('rb',buffering=0) as src:
        src.seek(offset)
        raw=src.read(size)
        assert len(raw)==size
    return raw


def fill(raw):
    return raw+bytes(-len(raw)%128)


def descriptor(method,count,exp,end):
    if method=='cap8':
        return eight.descriptor(count,exp,end)
    if method=='quadratic':
        return four.root_wire(count,exp,end)
    return fill(b'ABK1\x01\x08\x80\x00'+struct.pack('<QQQ',count,end,((count+15)//16)*128))


def specroot(count):
    return fill(struct.pack('<4sHHI',b'SM01',16,128,count))


def update_page(path,index,width,value):
    page,slot=divmod(index,128//width)
    prior=get(path,128*page,128) if slot else b''
    line=bytearray(prior or bytes(128))
    assert len(value)==width and not any(line[width*slot:])
    line[width*slot:width*(slot+1)]=value
    return len(prior),put(path,128*page,line)


def normalize_four(s):
    return {'encoding':s['codec'],'layout':s['layout'],'frame_B':s['frame_B'],'payload_B':s['payload_B'],'frame_sha256':s['sha256']}


def run(layer):
    source=arrays(layer)
    dest=SUBJECT/'results'/f'layer-{layer:02}'
    fine,full=(read(dest/m/'writer.json') for m in ('fine','full'))
    assert fine['capture_manifest_sha256']==full['capture_manifest_sha256']==CAP_SHA
    assert full['initial_append_descriptor_B']==128
    events={**fine['events'],METHODS[2]:full['append_blocks']}
    assert all(len(e)==129 for e in events.values())
    assert fine['initial']=={'cap8':{'initial_descriptor_B':128},'quadratic':{'initial_descriptor_B':128,'initial_spectral_descriptor_B':128}}
    ends={m:[] for m in METHODS[:3]}
    body_hash={m:sha256() for m in METHODS[:3]}
    grids={m:None for m in METHODS[:3]}
    cuts={}
    receipts={m:[] for m in METHODS[:3]}
    with tempfile.TemporaryDirectory(prefix='boundary-archives-review-') as temp:
        work=Path(temp)
        for name in ('ingress_K','ingress_V','mean','radius'):
            (work/name).touch()
        (work/'spectrum_root').write_bytes(specroot(0))
        for m in METHODS:
            (work/m).mkdir()
            (work/m/'norm').touch()
            if m in ends:
                for name in ('body','directory'):
                    (work/m/name).touch()
                (work/m/'root').write_bytes(descriptor(m,0,0,0))
        prior=0
        def extend(n):
            nonlocal prior
            assert prior<n<=16583
            for name,field in (('K','key_words'),('V','value_words')):
                path=work/f'ingress_{name}'
                assert path.stat().st_size==256*prior
                put(path,256*prior,source[field][prior:n].tobytes())
                assert path.stat().st_size==256*n
            prior=n
        for j in range(129):
            count=j+1
            for fine_due,methods in ((False,[METHODS[2]]),(True,METHODS[:2])):
                due=128*count+64*int(fine_due)
                extend(due)
                for m in methods:
                    home=work/m
                    e=events[m][j]
                    assert e['seal']==count and e['eligible_at_rows']==due
                    kstage=get(work/'ingress_K',32768*j,32768)
                    k=np.frombuffer(kstage,'<u2').reshape(128,128)
                    exponent=grid(k)
                    old=grids[m]
                    start=ends[m][-1] if j else 0
                    record=e['writer']
                    if m=='cap8':
                        raw,exp=eight.make_block(k)
                        assert exp==exponent and digest(raw)==e['canonical_sha256']
                        frame,winner,candidates=eight.candidates(raw,j,exp)
                        assert winner==e['selected'] and candidates==e['candidates']
                        assert e['two_deflate_input_B']==2*len(raw) and e['four_inverse_output_B']==4*len(raw)
                    elif m=='quadratic':
                        # One purchased block feeds both the four-bit endpoints/codes and mean/radius computation.
                        block=block_writer(k,decode(k,exponent))
                        raw=block.endpoint+block.hiwire+block.lowire
                        assert digest(raw)==e['canonical_fine_sha256']
                        frame,winner,candidates=four.candidates(raw,j,exponent,block.endpoint+block.nibble)
                        assert normalize_four(winner)==e['selected'] and [normalize_four(x) for x in candidates]==e['candidates']
                        assert e['two_DEFLATE_input_B']==2*len(raw) and e['four_inverse_output_B']==4*len(raw)
                        mean=block.mean[16].astype('<i2').tobytes()
                        radius=int(block.radius[16]).to_bytes(2,'little')
                        assert digest(mean)==e['spectral_mean_sha256'] and digest(radius)==e['spectral_radius_sha256']
                        sr=get(work/'spectrum_root',0,128)
                        assert sr==specroot(j)
                        previous,written=update_page(work/'radius',j,2,radius)
                        side=dict(spectral_descriptor_prior_reads_B=len(sr),spectral_descriptor_writes_B=put(work/'spectrum_root',0,specroot(count)),
                                  spectral_immutable_mean_writes_B=put(work/'mean',256*j,mean),spectral_prior_radius_line_reads_B=previous,
                                  spectral_radius_line_writes_B=written)
                        assert e['spectral']==side and e['spectral_writer']==dict(blocks=1,rows=128,dimensions=128,original_K_stage_shared_with_fine_B=len(kstage))
                    else:
                        frame=trials(k,e)
                    if m in METHODS[:2]:
                        assert e['four_inverse_payload_input_B']==sum(t['payload_B'] for t in e['candidates'])
                        assert e['raw_original_K_block_sha256']==digest(kstage) and e['block_grid']==exponent
                    else:
                        assert e['original_words_sha256']==digest(kstage)
                    old_root=get(home/'root',0,128)
                    assert old_root==descriptor(m,j,old or 0,start) and (home/'body').stat().st_size==start
                    nwrite=put(home/'body',start,frame)
                    end=start+nwrite
                    prior_dir,dirwrite=update_page(home/'directory',j,8,end.to_bytes(8,'little'))
                    pref=min(old,exponent) if old is not None else exponent
                    root=descriptor(m,count,pref,end)
                    name='original_sealed_K_B' if fine_due else 'original_K_refetch_B'
                    measured={name:len(kstage),'descriptor_prior_read_B':len(old_root),'descriptor_write_B':put(home/'root',0,root),
                              'frame_write_B':nwrite,'directory_prior_line_read_B':prior_dir,'directory_line_write_B':dirwrite}
                    assert measured==record and e['start_B']==start and e['end_B']==end
                    grids[m]=pref
                    ends[m].append(end)
                    body_hash[m].update(frame)
                    direct=fill(np.asarray(ends[m],dtype='<u8').tobytes())
                    assert direct==(home/'directory').read_bytes() and digest(direct)==e['directory_sha256']
                    assert digest(root)==e['descriptor_sha256']
                    if fine_due:
                        assert e['prefix_grid']==pref and e['frame_stream_sha256']==body_hash[m].hexdigest()
                    receipts[m].append(dict(end=end,selected_frame_B=nwrite,descriptor_read_B=len(old_root),
                        directory_prior_read_B=prior_dir,paid_source_K_B=len(kstage),writer_B=sum(measured.values()),
                        writer_sha256=digest(frame),spectrum_build_B=sum(side.values()) if m=='quadratic' else 0))
                    if count in (127,128,129):
                        folder=dest/('fine' if fine_due else 'full')
                        prefix=m+'-' if fine_due else 'full_'
                        assert root==(folder/f'{prefix}root-{count}.bin').read_bytes()
                        assert direct==(folder/f'{prefix}ends-{count}.bin').read_bytes()
                        cuts.setdefault(count,{})[m]=dict(descriptor_sha256=digest(root),directory_B=len(direct),
                            prefix_frame_B=end,prior_line_read_B=prior_dir,writer_B=sum(measured.values()))
                if fine_due:
                    for m in METHODS:
                        vstage=get(work/'ingress_V',32768*j,32768)
                        v=np.frombuffer(vstage,'<u2').reshape(128,128)
                        packet=scalar_norms(v)[0].astype('<u2').tobytes()
                        paid=dict(original_V_read_for_sealed_norms_B=len(vstage),immutable_norm_writes_B=put(work/m/'norm',256*j,packet))
                        assert len(packet)==256
                        if m in METHODS[:2]:
                            e=events[m][j]
                            h=e['immutable_norm_sha256'] if m=='cap8' else e['immutable_norm_packet_sha256']
                            assert h==digest(packet) and e['norm']==paid and e['raw_original_V_block_sha256']==digest(vstage)
                        else:
                            e=full['norm_events'][m][j]
                            assert e==dict(eligible_at_rows=due,norm_sha256=digest(packet),original_V_sha256=digest(vstage),seal=count,writer=paid)
                    if count in cuts:
                        norm=(work/METHODS[0]/'norm').read_bytes()
                        spectrum=b''.join((work/f).read_bytes() for f in ('spectrum_root','mean','radius'))
                        assert spectrum==(dest/'fine'/f'quadratic-spectrum-{count}.bin').read_bytes()
                        assert digest(spectrum)==fine['snapshots'][str(count)]['spectrum_sha256']
                        assert all((work/m/'norm').read_bytes()==norm for m in METHODS)
                        assert digest(norm)==fine['snapshots'][str(count)]['norm_sha256']==full['norm_prefix_hashes'][str(count)]
                        cuts[count].update(spectrum_B=len(spectrum),norm_prefix_B=len(norm),norm_sha256=digest(norm))
        extend(16583)
        for m in METHODS[:3]:
            folder,name=(dest/'fine',m+'-frames.bin') if m in METHODS[:2] else (dest/'full','append-frames.bin')
            assert (work/m/'body').read_bytes()==(folder/name).read_bytes()
        for m in METHODS:
            assert (work/m/'norm').read_bytes()==(dest/'fine'/'norms.bin').read_bytes()==(dest/'full'/'norms.bin').read_bytes()
        assert all((work/f'ingress_{c}').stat().st_size==16583*256 for c in 'KV')
    return dict(layer=layer,capture_sha256=CAP_SHA,blocks_per_writer=129,common_original_ingress_B=2*16583*256,
                candidate_inverses=dict(cap8=4*129,quadratic=4*129,append_complete_blocks=7*129),
                independently_rebuilt_norm_packets_per_RMS_installation=129,cuts=cuts,events=receipts)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))

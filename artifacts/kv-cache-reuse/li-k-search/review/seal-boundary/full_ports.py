"""A fresh full-K issuer using original-code decimal exponentials and disk-restricted original V."""
import argparse
from pathlib import Path
import struct
import sys
import tempfile

import numpy as np

from boundary_common import CAP_SHA, KINDS, LAYERS, METHODS, NEW, POSITIONS, SEARCH, SUBJECT, arrays, digest, read, write
from address import open_lists
from whole_frames import numpy_codec

# These are the original implementation's direct exponential, geometry and rational-output primitives.
# The current subject full_issuer uses the review's separate 224-bit factor implementation instead.
sys.path.insert(0,str(SEARCH/'local-envelope'))
from adaptive_closure import sufficient
from closure import digest_ids, issue, low_grid_words
from geometry import integers, native_grid
from replay import TicketGrid
from weights import weight_units


def fetch(stream, offset, length):
    stream.seek(offset)
    payload = stream.read(length)
    assert len(payload) == length
    return payload


def open_keys(folder, physical, home, method, n):
    if method == 'raw_K':
        raw = (home/'K').read_bytes()
        bill = dict(raw_K_B=len(raw))
    elif method == 'whole_prefix_seven':
        frame = (physical/f'whole-{n-1}.kz').read_bytes()
        raw = numpy_codec.restore(frame)
        bill = dict(selected_K_frame_B=len(frame))
    else:
        assert method=='append_complete_blocks'
        b = n//128
        root = (folder/f'full_root-{b}.bin').read_bytes()
        ends = (folder/f'full_ends-{b}.bin').read_bytes()
        assert len(root) == 128 and root[:8] == b'ABK1\x01\x08\x80\x00' and root[32:] == bytes(96)
        count,extent,directory_B = struct.unpack_from('<QQQ',root,8)
        assert count == b and directory_B == len(ends) == ((b+15)//16)*128 and not any(ends[b*8:])
        to = np.frombuffer(ends,dtype='<u8',count=b).tolist()
        assert len(set(to))==b and all(e>0 and e%128 == 0 for e in to) and sorted(to)==to and to[-1]==extent
        chunks=[]
        with (folder/'append-frames.bin').open('rb',buffering=0) as frames:
            for start,stop in zip([0]+to,to):
                frame=fetch(frames,start,stop-start)
                assert len(frame)==stop-start and int.from_bytes(frame[8:16],'little')==128
                chunks.append(numpy_codec.restore(frame))
        with (home/'K').open('rb',buffering=0) as k:
            tail=fetch(k,b*32768,(n%128)*256)
        raw=b''.join(chunks)+tail
        bill=dict(descriptor_B=len(root),directory_B=len(ends),all_immutable_frames_B=extent,unsealed_original_K_B=len(tail))
    assert len(raw)==n*256
    return np.frombuffer(raw,'<u2').reshape(n,128),bill


def full_decision(folder,physical,home,n,q,kind,method,exp_memo):
    key,bill=open_keys(folder,physical,home,method,n)
    kg,qg=native_grid(key),native_grid(q)
    k,qi=integers(key,kg),integers(q,qg)
    assert int(np.abs(k).max())*int(np.abs(qi).sum(axis=1).max()) < 2**63
    dots=k @ qi.T
    maximum=dots.max(axis=0)
    # Each invocation rebuilds dots and both tick arrays. Only scalar exp(gap) values can be memoized across modes.
    e=kg+qg
    if e not in exp_memo:
        exp_memo[e]=TicketGrid(e)
    lo,hi=exp_memo[e].bounds(dots,maximum)
    g=(n-64)//128
    pool=128*g
    tail=np.arange(pool,n)
    cache={}
    heads=[]
    with (home/'V').open('rb',buffering=0) as source:
        def gather(ids):
            for i in ids:
                i=int(i)
                assert 0<=i<n
                if i not in cache:
                    cache[i]=fetch(source,256*i,256)
            return np.frombuffer(b''.join(cache[int(i)] for i in ids),'<u2').reshape(-1,128)
        seed=gather(tail)
        if kind==KINDS[1]:
            with (home/'norms').open('rb',buffering=0) as side:
                norms=fetch(side,0,2*pool)
            assert (home/'norms').stat().st_size == len(norms)
            tail_norm=low_grid_words(seed)
            codes=np.r_[np.frombuffer(norms,'<u2'),np.frombuffer(tail_norm,'<u2',count=len(tail))]
            weights=[weight_units(int(c)) for c in codes]
        else:
            norms=b''
            weights=[0]*n
        for h in (0,1):
            # Expose a row only when its head's signed score places it next in this exact order.
            ranked=np.argsort(-dots[:pool,h],kind='stable')
            a=sum(int(lo[i,h]) for i in tail)
            rounding=sum(int(hi[i,h]-lo[i,h]) for i in tail)
            sa=sum(int(lo[i,h])*weights[i] for i in tail)
            sa2=sum(int(lo[i,h])*weights[i]**2 for i in tail)
            es=sum(int(hi[i,h]-lo[i,h])*weights[i] for i in tail)
            u=sum(map(int,hi[:pool,h]))
            us=sum(int(t)*w for t,w in zip(hi[:pool,h],weights[:pool],strict=True))
            count=0
            while not sufficient(kind,a,rounding,sa,sa2,es,u,us):
                i=ranked[count]
                count+=1
                lower,upper,w=int(lo[i,h]),int(hi[i,h]),weights[i]
                a+=lower
                rounding+=upper-lower
                u-=upper
                sa+=lower*w
                sa2+=lower*w*w
                es+=(upper-lower)*w
                us-=upper*w
            order=np.r_[ranked[:count],tail]
            paid=gather(order)
            words=issue(paid,np.arange(len(paid)),lo[order,h])
            heads.append((order,dict(pool_retained=count,order=digest_ids(order),FP32_sha256=digest(words.tobytes()),
                FP32_words_little_endian_hex=words.tobytes().hex(),retained_floor=a,rounding_allowance=rounding,
                unopened_upper=u,retained_norm=sa,retained_norm2=sa2,rounding_norm=es,unopened_norm_upper=us)))
    bill.update(norm_B=len(norms),selected_original_V_B=256*len(cache))
    return dict(sources=bill,cold_B=sum(bill.values()),true_maximum=maximum.tolist(),decoded_full_K_sha256=digest(key.tobytes()),
                decoded_full_K_rows=n,bought_V_ID_union_sha256=digest_ids(sorted(cache)),source_V_cache_payload_B=256*len(cache)),list(cache),heads


def run(layer,physical):
    folder=SUBJECT/'results'/f'layer-{layer:02}'/'full'
    nominal=physical/f'layer-{layer:02}'
    physical=nominal/'full' if (nominal/'full').is_dir() else nominal
    src=arrays(layer)
    calls=read(folder/'receipt.json')['calls']
    wire=(folder/'addresses.zstreams').read_bytes()
    all_norms=(folder/'norms.bin').read_bytes()
    out=[]
    with tempfile.TemporaryDirectory(prefix='boundary-full-ports-') as temp:
        home=Path(temp)
        for pos,call in zip(NEW,calls,strict=True):
            n=pos+1
            g=(n-64)//128
            assert call['position']==pos
            q=src['query_words'][POSITIONS.index(pos)].copy()
            for field,name in [('key_words','K'),('value_words','V')]:
                (home/name).write_bytes(src[field][:n].tobytes())
            (home/'norms').write_bytes(all_norms[:256*g])
            cases=[]
            exp={}
            for method in METHODS[2:]:
                for kind in KINDS:
                    row, v_order, heads=full_decision(folder,physical,home,n,q,kind,method,exp)
                    expected=next(r for r in call['decisions'] if (r['method'],r['criterion'])==(method,kind))
                    assert all(expected[k]==v for k,v in row.items())
                    addrs=open_lists(expected,wire,n)
                    assert addrs['V_first_paid_order']==v_order
                    for h,(order,data) in enumerate(heads):
                        assert all(expected['heads'][h][k]==v for k,v in data.items()), (layer,pos,kind,method,h)
                        assert addrs[f'head{h}_retained_order']==order.tolist()
                    cases.append(dict(method=method,criterion=kind,sources=row['sources'],K_sha256=row['decoded_full_K_sha256'],
                                      V_purchase_order=digest_ids(v_order),head_word_hashes=[a['FP32_sha256'] for o,a in heads]))
            out.append(dict(position=pos,cases=cases))
            print(f'Original arithmetic and separate paid files match all full-K calls at {layer}, {pos}',flush=True)
    return dict(layer=layer,capture=CAP_SHA,calls=out,executed=len(out)*6)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('physical',type=Path)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer,a.physical))

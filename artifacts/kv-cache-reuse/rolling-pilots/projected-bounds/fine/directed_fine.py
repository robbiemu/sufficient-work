#!/usr/bin/env python3
"""Serialize and replay a directed fine stage beneath explicit dense parent grants."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

from joint_quant import codebook, quantize
from rank_screen import load


DIM = 128
G = 16
LEAF = 8
LINE = 128
ROW = 256
CODE_B = 80
NORM_B = 16
LEAF_B = LEAF*(CODE_B+NORM_B)
BOOK_B = DIM*32*2


class FineWriter:
    def __init__(self, cold_k):
        """Fit once on the first sealed keys and pin the decoded half centers."""
        self.book = codebook(cold_k).astype('<f2').tobytes()
        assert len(self.book) == BOOK_B
        self.payload = bytearray()
        self.rows = 0

    def advance(self, raw, upto):
        assert upto >= self.rows and upto % 128 == 0
        logical = upto - self.rows
        if not logical:
            return dict(rows=upto,new_rows=0,write_B=0,index_resident_B=len(self.payload)+BOOK_B)
        keys = p.prior.decode(raw[self.rows:upto])
        quantizer = np.frombuffer(self.book,dtype='<f2').reshape(DIM,32).astype(np.float64)
        centers, code = quantize(keys,quantizer)
        norms = iv.distance_upper(keys.reshape(-1,DIM//G,G),centers.reshape(-1,DIM//G,G))
        radii = p.prior.outward_half(norms,True)
        assert np.isfinite(radii).all()
        encoded = np.packbits(((code[:,:,None] >> np.arange(5,dtype='u1'))&1).reshape(logical,-1),axis=1,bitorder='little')
        assert encoded.shape == (logical,CODE_B)
        records=np.concatenate((encoded,radii.view('u1').reshape(logical,NORM_B)),axis=1)
        self.payload.extend(records.tobytes())
        assert len(self.payload) == upto*(CODE_B+NORM_B)
        self.rows = upto
        return dict(rows=upto,new_rows=logical,write_B=records.nbytes,raw_key_input_B=logical*ROW,
                    index_resident_B=len(self.payload)+BOOK_B,fine_sha256=p.prior.sha(self.payload))


class MixedCaps:
    def __init__(self, input_payload, directory, heads, q, writer):
        self.parents = input_payload
        self.directory = directory
        self.heads = heads
        self.q = q
        self.qnorm = iv.norm_bounds(q.reshape(heads,DIM//G,G))[1]
        self.writer = writer
        self.touched = set()
        self.retained = {}
        self.leaves = {}
        self.book = None

    def get(self, node):
        self.touched.add(node)
        start,width = node
        if width > LEAF:
            record_size = 8*self.heads
            page = width.bit_length()-(16).bit_length()
            address = int(self.directory[page])+record_size*(start//width)
            line,inset = divmod(address,LINE)
            key = ('parents',line)
            if key not in self.retained:
                self.retained[key]=self.parents[line*LINE:(line+1)*LINE]
                assert len(self.retained[key])==LINE
            return np.frombuffer(self.retained[key],dtype='<f8',count=self.heads,offset=inset)
        if node in self.leaves:
            return self.leaves[node]
        assert width==LEAF and start%LEAF==0
        if self.book is None:
            for address in range(0,BOOK_B,LINE):
                self.retained['book',address//LINE]=self.writer.book[address:address+LINE]
            booked=b''.join(self.retained['book',i] for i in range(BOOK_B//LINE))
            self.book=np.frombuffer(booked,dtype='<f2').reshape(DIM,32)
        ptr=start*(CODE_B+NORM_B)
        for address in range(ptr,ptr+LEAF_B,LINE):
            assert address % LINE==0
            self.retained['fine',address//LINE]=bytes(self.writer.payload[address:address+LINE])
        physical=b''.join(self.retained['fine',i] for i in range(ptr//LINE,(ptr+LEAF_B)//LINE))
        packed=np.frombuffer(physical,dtype='u1').reshape(LEAF,CODE_B+NORM_B)
        bit=np.unpackbits(packed[:,:CODE_B],axis=1,bitorder='little').reshape(LEAF,DIM,5)
        code=(bit * (1 << np.arange(5,dtype='u1'))).sum(axis=2)
        radius=packed[:,CODE_B:].copy().view('<f2').astype(np.float64)
        center=self.book[np.arange(DIM)[None,:],code].astype(np.float64)
        dot=iv.scores(self.q,center)[1]
        delta=iv.positive_sum_bounds(iv.up(self.qnorm[:,None,:]*radius[None,:,:]))[1]
        score_cap=iv.up(dot+iv.up(delta*p.prior.inv_sqrt(DIM)[1]))
        self.leaves[node]=score_cap.max(axis=1)
        return self.leaves[node]


def main():
    global p,iv
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','out'):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    assert __debug__
    root=args.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    packet=root/'bound-slack/ladder'
    baseline=json.loads((packet/'ladder-pg19-v2.json').read_bytes())
    case=next(item for item in baseline['cases'] if item['case']=='smollm3-pg19-65536')
    previous=json.loads((packet/'hierarchical-pg19.json').read_bytes())
    original={row['offset']:row for row in previous['results'] if row['case']==case['case']}
    sys.path.insert(0,str(root/'progressive-prefix'))
    import progressive_rows as p
    import kv_cert_intervals as iv

    walker=load('hierarchical_grant',packet/'hierarchical_grant.py')
    walker.p,walker.iv=p,iv
    issuer=load('issuer',root/'directed-sampled-output/replay.py')
    gate=load('gate',root/'directed-sampled-output/gate.py')
    issuer.p,issuer.iv=p,iv
    issuer.glo,issuer.ghi=gate.exact_grid(p.GRID)
    source=args.raw/'pg19-65536/layer_17.npz'
    assert p.prior.digest(source)==case['archive_sha256']
    with np.load(source,allow_pickle=False) as z:
        k,v=z['k'][:,0],z['v'][:,0]
        q=p.prior.decode(z['q'][:,:4]); pos=z['query_positions']
    history=case['case'].removeprefix('smollm3-')
    cold=case['rows'][0]['pool']
    writer=FineWriter(p.prior.decode(k[:cold]))
    bundle=dict(archive_sha256=case['archive_sha256'],numpy=np.__version__,book_resident_B=BOOK_B,
                book_sha256=p.prior.sha(writer.book),key_geometry_fit_input_B=cold*ROW,
                book_initial_write_B=BOOK_B,fine_row_record_B=CODE_B+NORM_B,fine_leaf_record_B=LEAF_B,results=[],publication=[])
    for ref in case['rows']:
        off,m=ref['offset'],ref['pool']; n=int(pos[off])+1
        while writer.rows < m:
            end=cold if writer.rows == 0 else writer.rows + 128
            bundle['publication'].append(writer.advance(k,end))
        assert writer.rows==m
        vmax=float(iv.norm_bounds(p.prior.decode(v[:m]))[1].max())
        seed=p.ref.seed_for(('smollm3',history.split('-')[0],case['nominal'],17,0,n-1),0)
        # Begin as a separate upper-level grant when the sealed bytes are
        # available offline. Its current-query manufacture scans the prefix.
        walker.LEAF=16
        payload,directory=walker.build_grant(q[off],k,m)
        physical=[]
        def factory(a,b,c):
            reader=MixedCaps(a,b,c,q[off],writer)
            physical.append(reader)
            return reader
        walker.LEAF=LEAF
        walker.Caps=factory
        result,working=walker.serve(q[off],k,v,m,n,vmax,seed,payload,directory,issuer,gate)
        walker.validate(result,working,q[off],k,v,m,n,seed,ref)
        reader,=physical
        counts={name:sum(tag==name for tag,_ in reader.retained)*LINE for name in ('parents','book','fine')}
        assert sum(counts.values())==result['cap_line_B']
        baseline_result=original[off]
        assert result['same_nominal_transcript'] and result['same_nominal_stops']
        assert result['output_sha256']==baseline_result['output_sha256']
        assert result['V_B']==baseline_result['V_B'] and result['norm_B']==baseline_result['norm_B']

        # Independent dense upper comparison is strictly after query service.
        _,truth=iv.scores(q[off],p.prior.decode(k[:m]))
        worst=[]
        for (start,width),cap in reader.leaves.items():
            raw_peak=truth[:,start:start+width].max(axis=1)
            assert (cap >= raw_peak).all()
            worst.extend(cap-raw_peak)
        result.update(offset=off,pool=m,read_B_by_stream=counts,verified_touched_leaf_caps=len(reader.leaves),
                      touched_leaf_excess_p50_p95=np.quantile(worst,[.5,.95]).tolist(),
                      dense_parent_grant_manufacture_raw_K_B=m*ROW,
                      dense_parent_grant_payload_write_B=len(payload)+p.ceil_line(directory.nbytes),
                      matched_split_K_B=ref['split']['query_K_B'],matched_signed_K_B=ref['signed']['query_K_B'])
        print(off,result['paid_K_B'],counts,result['raw_reveal_and_suffix_B'],result['same_nominal_transcript'],flush=True)
        bundle['results'].append(result)
    with args.out.open('x') as out:
        json.dump(bundle,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')


if __name__=='__main__':
    main()

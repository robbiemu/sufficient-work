"""Chronological append-sealed nested local cells with paid four-row refinement lines."""
from __future__ import annotations

import argparse
import copy
from dataclasses import dataclass
import hashlib
import heapq
import json
import math
from pathlib import Path
import struct
import zlib

import numpy as np

from closure import fixed_marks,run_marks,score_index_set
from geometry import DIM,I64,LEAF,LINE,aligned,integers,native_grid,packed_codes,unpack_codes
from replay import HERE,MANIFEST,PREC,ROW_BYTES,SCALE,TICKETS,OriginalKeys,TicketGrid,distinct,extrema_line,load,sha,totals

SLOTS_PER_LINE = 4
PLANE_B = LEAF*DIM//4
DESC = struct.Struct('<4sIh')


def compressed(raw):
    encoded=zlib.compress(raw,level=9)
    assert zlib.decompress(encoded)==raw
    compressed_size=LINE+len(aligned(encoded))
    return {'wire_sha256':hashlib.sha256(raw).hexdigest(),'raw_aligned_B':len(aligned(raw)),
            'deflate_payload_B':len(encoded),'compressed_with_header_aligned_B':compressed_size,
            'smaller_sequential_B':min(len(aligned(raw)),compressed_size)}


@dataclass(frozen=True)
class Block:
    endpoints: bytes
    high: bytes
    low: bytes


def seal(words):
    grid=native_grid(words); k=integers(words,grid)
    mn,mx=k.min(axis=0),k.max(axis=0);span=mx-mn
    codes=np.minimum(15,16*(k-mn)//np.maximum(1,span))
    x=np.arange(DIM)
    endpoints=np.stack((words[np.argmin(k,axis=0),x],words[np.argmax(k,axis=0),x])).astype('<u2').tobytes()
    block=Block(endpoints,packed_codes(codes>>2,2).tobytes(),packed_codes(codes&3,2).tobytes())
    assert len(block.endpoints)==512 and len(block.high)==len(block.low)==PLANE_B
    return block,grid


class Writer:
    def __init__(self):
        self.blocks=[]; self.grid=None;self.n=0
        self.header=aligned(DESC.pack(b'LP01',0,0))

    def append(self,source):
        self.n+=1
        if self.n<64+LEAF or (self.n-64)%LEAF:
            return
        start=len(self.blocks)*LEAF
        # Seal only the block now leaving the retained window. All its raw K
        # words are bought once into construction scratch at this event.
        block,g=seal(source[start:start+LEAF]);self.blocks.append(block)
        self.grid=g if self.grid is None else min(self.grid,g)
        self.header=aligned(DESC.pack(b'LP01',len(self.blocks)*LEAF,self.grid))

    def receipt(self):
        b=len(self.blocks); index=b*(512+2*PLANE_B)+LINE
        wire=self.header+b''.join(p.endpoints+p.high+p.low for p in self.blocks)
        planes=b''.join(p.high+p.low for p in self.blocks)
        nibble=[]
        for p in self.blocks:
            code=4*unpack_codes(p.high,2,LEAF)+unpack_codes(p.low,2,LEAF)
            nibble.append(packed_codes(code,4).tobytes())
        assert len(wire)==index
        return {'native_appends':self.n,'seal_events':b,'resident_index_B':index,
                'source_key_refetch_B':b*LEAF*ROW_BYTES,'prior_header_read_B':b*LINE,
                'immutable_packet_writes_B':b*(512+2*PLANE_B),'header_writes_including_initial_B':(b+1)*LINE,
                'whole_index_sequential':compressed(wire),'4bit_planes_only':compressed(planes),
                '4bit_nibbles_only':compressed(b''.join(nibble))}


class Reader:
    def __init__(self,writer,q,tail_grid,eager):
        magic,self.pool,writer_grid=DESC.unpack_from(writer.header)
        assert magic==b'LP01' and self.pool==len(writer.blocks)*LEAF
        self.grid=min(writer_grid,tail_grid); self.q=q
        self.blocks=writer.blocks;self.end=[];self.high=[]
        self.paid=np.zeros(self.pool//SLOTS_PER_LINE,dtype=bool)
        self.upper=np.empty((self.pool,len(q)),dtype='i8')
        for g,p in enumerate(self.blocks):
            mn,mx=integers(np.frombuffer(p.endpoints,'<u2').reshape(2,DIM),self.grid)
            span=mx-mn;q1=int(np.abs(q).sum(axis=1).max())
            assert 16*q1*(int(np.abs(mn).max())+int(span.max()))<I64
            info=(mn @ q.T,(span*q).T,(span*np.maximum(q,0)).sum(axis=1))
            self.end.append(info);self.high.append(bytes(p.high))
            rows=slice(g*LEAF,(g+1)*LEAF)
            self.upper[rows]=self.support(g,unpack_codes(p.high,2,LEAF),4)
        self.initial=self.upper.copy()
        if eager:
            for line in range(len(self.paid)):
                self.refine(line)

    def support(self,g,code,count):
        bottom,weighted_span,positive=self.end[g]
        return bottom-(-(code @ weighted_span+positive)//count)

    def refine(self,line):
        if self.paid[line]:
            return
        self.paid[line]=True
        g,j=divmod(line,LEAF//SLOTS_PER_LINE)
        loc=slice(j*LINE,(j+1)*LINE)
        high=unpack_codes(self.high[g][loc],2,SLOTS_PER_LINE)
        # A low-coefficient fetch has exactly this aligned 128-byte extent.
        low=unpack_codes(self.blocks[g].low[loc],2,SLOTS_PER_LINE)
        sl=slice(line*SLOTS_PER_LINE,(line+1)*SLOTS_PER_LINE)
        fine=self.support(g,4*high+low,16)
        assert np.all(fine<=self.upper[sl]); self.upper[sl]=fine

    def fields(self):
        return LINE+len(self.blocks)*(512+PLANE_B)+LINE*int(self.paid.sum())

    def fork(self):
        out=copy.copy(self);out.upper=self.upper.copy();out.paid=self.paid.copy()
        return out


def prepare(reader,words):
    q,pool=reader.q,reader.pool
    source=OriginalKeys(words,reader.grid,q)
    source.buy(slice(pool,len(words)))
    openings=[]
    for h in range(len(q)):
        best=int(source.dots[source.seen,h].max())
        queue=[(-int(reader.upper[i,h]),int(i)) for i in np.flatnonzero(~source.seen[:pool])]
        heapq.heapify(queue); rows=[]; lines0=int(reader.paid.sum())
        while queue:
            neg,i=heapq.heappop(queue);u=-neg
            if u<=best:
                break
            if source.seen[i] or reader.upper[i,h]!=u:
                continue
            page=i//SLOTS_PER_LINE
            if not reader.paid[page]:
                reader.refine(page)
                for k in range(page*SLOTS_PER_LINE,(page+1)*SLOTS_PER_LINE):
                    if not source.seen[k]:
                        heapq.heappush(queue,(-int(reader.upper[k,h]),k))
            else:
                source.buy(i);rows.append(i);best=max(best,int(source.dots[i,h]))
        openings.append({'head':h,'new_low_lines':int(reader.paid.sum())-lines0,'new_pool_keys':len(rows),
                        'source_open_order_sha256':hashlib.sha256(np.array(rows,'<u4').tobytes()).hexdigest()})
    return source,source.dots[source.seen].max(axis=0),openings


def effective(reader,source):
    ret=np.concatenate((reader.upper,source.dots[reader.pool:]))
    ret[source.seen]=source.dots[source.seen]
    return ret


def marked(reader,source,maxima,numeric,marks,tau,words,values):
    pool=reader.pool
    coarse,_=numeric.bounds(effective(reader,source),maxima)
    possible=np.flatnonzero((marks[:,None]<=coarse[:pool]//tau).any(axis=1))
    for line in np.unique(possible//SLOTS_PER_LINE):
        reader.refine(int(line))
    dots=effective(reader,source);lo,hi=numeric.bounds(dots,maxima)
    rows,detail=run_marks(words,values,reader.q,reader.grid,maxima,numeric,pool,lo,hi,dots,source.seen,marks,tau,reader.fields())
    detail['total_low_plane_lines']=int(reader.paid.sum())
    return rows,detail


def price_mark(reader,source,coarse,fine,truth,tau):
    pool=reader.pool;den=TICKETS**SLOTS_PER_LINE
    pre=reader.fields()+ROW_BYTES*(int(source.seen.sum())+len(source.seen)-pool)
    cmax=(coarse[:pool]//tau).max(axis=1).reshape(-1,SLOTS_PER_LINE)
    line_n=sum(den-math.prod(TICKETS-int(c) for c in row) for row,paid in zip(cmax,reader.paid) if not paid)
    fine_union=(fine[:pool]//tau).max(axis=1)
    k_n=sum(map(int,fine_union[~source.seen[:pool]]))
    v_n=sum(map(int,(truth[:pool]//tau).max(axis=1)))
    total=pre*den+LINE*line_n+ROW_BYTES*(k_n+v_n)*(den//TICKETS)
    return {'threshold':tau,'low_lines_bought_after_max_numerator':line_n,'page_denominator':den,
            'expected_additional_low_lines':line_n/den,'raw_extra_key_numerator':k_n,'hit_value_numerator':v_n,
            'expected_source_index_B_numerator':total,'expected_source_index_B':total/den}


def grouped(a,pool):
    packed=a[:pool].reshape(-1,SLOTS_PER_LINE,a.shape[1]).sum(axis=1)
    return np.concatenate((packed,a[pool:]))


def price_categorical(reader,source,hi2,hi4,lo,hi,draws,values):
    pool=reader.pool
    skip=np.concatenate((reader.paid,np.ones(len(lo)-pool,dtype=bool)))
    lines=distinct(grouped(lo,pool),grouped(hi,pool),grouped(hi2,pool),draws,skip)
    keys=distinct(lo,hi,hi4,draws,source.seen)
    fixed=reader.fields()+ROW_BYTES*int(source.seen.sum())+LINE
    bill=[fixed*SCALE+ROW_BYTES*(k+v)+LINE*l for k,v,l in zip(keys,values,lines)]
    d=totals(lo)
    return {'draws_per_head':draws, 'mass_ratio_upper_coarse':[c/z for c,z in zip(totals(hi2),d)],
            'mass_ratio_upper_fine':[c/z for c,z in zip(totals(hi4),d)],
            'additional_low_lines_occupancy_ticks':lines,'additional_raw_key_occupancy_ticks':keys,
            'value_occupancy_ticks':values,'expected_source_index_B_outward_ticks':bill,
            'expected_source_index_B_outward_integer':[bill[0]//SCALE,-(-bill[1]//SCALE)]}


def original_codecs(words):
    out={}
    for name,packed in score_index_set(words):
        wire=b''.join(packed.buffers.values())
        out[name]={'whole_source_index':compressed(wire)}
        if 'row_codes' in packed.buffers:
            out[name]['codes_only']=compressed(packed.buffers['row_codes'])
    return out


def run(root,layer):
    data,source_hash=load(root,layer);writer=Writer();out={'layer':layer,'source_sha256':source_hash,'calls':[],'original_codec_controls':[]}
    previous=None
    for j,pos in enumerate(data['query_positions']):
        n=int(pos)+1;words=data['key_words'][:n];values=data['value_words'][:n]
        while writer.n<n:writer.append(words)
        pool=len(writer.blocks)*LEAF
        assert pool==(n-64)//LEAF*LEAF
        if previous!=pool:
            out['original_codec_controls'].append({'pool':pool,'variants':original_codecs(words[:pool])});previous=pool
        query=data['query_words'][j];qg=native_grid(query);q=integers(query,qg)
        tail_grid=native_grid(words[pool:]);marks=fixed_marks(layer,n,pool)
        extrema,ext=extrema_line(values);draws=[ext['draws_per_head']]*len(q)
        assert len(extrema)==LINE
        call={'rows':n,'pool':pool,'writer':writer.receipt(),'variants':{},'value_extrema':ext}
        # Eager and lazy obtain maxima independently. Dense information below is never passed to prepare or marked.
        numeric=None
        for name,eager in (('eager',True),('lazy',False)):
            reader=Reader(writer,q,tail_grid,eager)
            source,maxima,openings=prepare(reader,words)
            if numeric is None:numeric=TicketGrid(reader.grid+qg)
            executed=[marked(reader.fork(),source,maxima,numeric,marks,t,words,values) for t in (1,8)]
            dense=integers(words,reader.grid) @ q.T
            assert np.array_equal(dense.max(axis=0),maxima)
            if eager:
                fine_upper=reader.upper.copy()
                dlo,dhi=numeric.bounds(dense,maxima)
                value_count=distinct(dlo,dhi,None,draws,np.zeros(n,dtype=bool))
            assert np.all(reader.initial>=fine_upper) and np.all(fine_upper>=dense[:pool])
            co_lo,co_hi=numeric.bounds(effective(reader,source),maxima)
            future=np.concatenate((fine_upper,source.dots[pool:]));future[source.seen]=source.dots[source.seen]
            fi_lo,fi_hi=numeric.bounds(future,maxima)
            assert np.all(co_lo>=fi_lo) and np.all(fi_lo>=dlo)
            for hits,detail in executed:
                tau=detail['threshold']
                for h,ids in enumerate(hits):
                    assert np.array_equal(ids,np.flatnonzero(marks<=dlo[:pool,h]//tau))
                    assert detail['exact_original_dot_sha256_by_head'][h]==hashlib.sha256(dense[ids,h].astype('<i8').tobytes()).hexdigest()
            call['variants'][name]={'after_max_fields_B':reader.fields(),'after_max_fine_lines':int(reader.paid.sum()),
                    'total_fine_lines':len(reader.paid),'after_max_original_keys':int(source.seen.sum()),'maximum_steps':openings,
                    'exact_max_dot':maxima.tolist(),'dot_lattice_exponent':reader.grid+qg,
                    'row_head_inequalities':int(fine_upper.size),'fixed_tape':[d for _,d in executed],
                    'expected_marks':[price_mark(reader,source,co_lo,fi_lo,dlo,t) for t in (1,8)],
                    'expected_categorical':price_categorical(reader,source,co_hi,fi_hi,dlo,dhi,draws,value_count)}
        out['calls'].append(call)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',type=Path,default=HERE.parent/'native-screen'/'capture')
    p.add_argument('--layer',type=int,choices=(0,13,27),required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    receipt={'plan_sha256':sha(HERE/'progressive-plan.md'),'script_sha256':sha(Path(__file__)),
             'manifest_sha256':MANIFEST,'zlib_version':zlib.ZLIB_RUNTIME_VERSION,
             'occupancy_denominator':1<<PREC,'finite_mark_denominator':TICKETS,'result':run(a.capture,a.layer)}
    a.output.write_text(json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)+'\n')

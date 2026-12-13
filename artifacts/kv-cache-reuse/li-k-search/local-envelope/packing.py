"""Lossless append-sealable high packets and equally encoded eager read controls."""
import argparse
import hashlib
import json
from pathlib import Path
import zlib

import numpy as np

from closure import fixed_marks
from geometry import LEAF,LINE,aligned,integers,native_grid,packed_codes,unpack_codes
from progressive import Block,PLANE_B,Reader,Writer,compressed,marked,prepare
from replay import HERE,MANIFEST,SCALE,TICKETS,TicketGrid,load,sha

HIGH_B=512+PLANE_B


class Packets:
    def __init__(self,original):
        self.header=original.header
        self.bytes=[]; lengths=[]
        self.nibbles=[]
        for b in original.blocks:
            raw=b.endpoints+b.high
            enc=zlib.compress(raw,level=9)
            short=len(aligned(enc))<HIGH_B
            self.bytes.append(aligned(enc) if short else raw)
            lengths.append(len(enc) if short else 0)
            full=4*unpack_codes(b.high,2,LEAF)+unpack_codes(b.low,2,LEAF)
            self.nibbles.append(packed_codes(full,4).tobytes())
        self.directory=aligned(np.array(lengths,dtype='<u2').tobytes())
        self.blocks=[]
        for g,b in enumerate(original.blocks):
            n=int.from_bytes(self.directory[2*g:2*g+2],'little')
            at=self.bytes[g]
            payload=zlib.decompress(at[:n]) if n else at
            # Only the directory and high portions are mandatory. b.low keeps
            # its separate raw 128-byte query access in progressive.Reader.refine.
            dec=Block(payload[:512],payload[512:],b.low)
            assert dec==b
            self.blocks.append(dec)

    def layout(self):
        count=len(self.blocks)
        high=sum(map(len,self.bytes));dirs=len(self.directory)
        whole_plane=self.header+b''.join(b.endpoints+b.high+b.low for b in self.blocks)
        whole_nibble=self.header+b''.join(b.endpoints+n for b,n in zip(self.blocks,self.nibbles))
        formats={'planes':compressed(whole_plane),'nibbles':compressed(whole_nibble)}
        wire=hashlib.sha256(self.header+self.directory)
        for h,b in zip(self.bytes,self.blocks):wire.update(h+b.low)
        return {'directory_B':dirs,'mandatory_high_body_B':high,'prefix_descriptor_B':LINE,
                'low_plane_B':count*PLANE_B,'wire_sha256_excluding_reserved_holes':wire.hexdigest(),
                'occupied_index_B':LINE+dirs+high+count*PLANE_B,
                'reserved_index_B':LINE+dirs+count*(HIGH_B+PLANE_B),
                'raw_K_refetched_at_seals_B':count*LEAF*256,
                'packet_body_writes_B':high+count*PLANE_B,
                'directory_line_writes_B':count*LINE,
                'directory_prior_line_reads_B':count*LINE-dirs,
                'prefix_header_writes_including_initial_B':(count+1)*LINE,
                'prefix_header_reads_at_seals_B':count*LINE,
                'global_eager_full_index_formats':formats,
                'best_global_full_index_B':min(s['smaller_sequential_B'] for s in formats.values())}


def run(root,layer,prior_path=None):
    data,source_hash=load(root,layer)
    if prior_path is None:prior_path=HERE/f'progressive-{layer:02}.json'
    prior=json.loads(prior_path.read_text())
    assert prior['script_sha256']==sha(HERE/'progressive.py')
    out={'layer':layer,'capture_sha256':source_hash,'progressive_receipt_sha256':sha(prior_path),'calls':[]}
    writer=Writer()
    for j,raw in enumerate(prior['result']['calls']):
        n,pool=raw['rows'],raw['pool'];keys=data['key_words'][:n];values=data['value_words'][:n]
        while writer.n<n:writer.append(keys)
        packets=Packets(writer);layout=packets.layout()
        raw_index=raw['writer']['resident_index_B']
        packet_change=layout['occupied_index_B']-raw_index
        qwords=data['query_words'][j];qg=native_grid(qwords);q=integers(qwords,qg)
        marks=fixed_marks(layer,n,pool)
        call={'rows':n,'pool':pool,'writer':layout,'variants':{}}
        for name,eager in (('eager',True),('lazy',False)):
            base=raw['variants'][name]
            reader=Reader(packets,q,native_grid(keys[pool:]),eager)
            source,maxima,steps=prepare(reader,keys)
            assert steps==base['maximum_steps'] and maxima.tolist()==base['exact_max_dot']
            assert int(source.seen.sum())==base['after_max_original_keys'] and int(reader.paid.sum())==base['after_max_fine_lines']
            numeric=TicketGrid(qg+reader.grid)
            tapes=[];expect=[]
            for t,old,exp in zip((1,8),base['fixed_tape'],base['expected_marks']):
                _,detail=marked(reader.fork(),source,maxima,numeric,marks,t,keys,values)
                assert detail==old
                tapes.append({'threshold':t,'packet_source_index_B':detail['source_index_B']+packet_change})
                den=exp['page_denominator'];pay=exp['expected_source_index_B_numerator']+packet_change*den
                result={'threshold':t,'denominator':den,'packet_source_index_expectation_numerator':pay,
                        'packet_source_index_expectation_B':pay/den}
                if eager:
                    glob=exp['expected_source_index_B_numerator']+(layout['best_global_full_index_B']-raw_index)*den
                    result.update({'best_global_source_index_expectation_numerator':glob,
                                   'best_global_source_index_expectation_B':glob/den})
                expect.append(result)
            cat=[v+packet_change*SCALE for v in base['expected_categorical']['expected_source_index_B_outward_ticks']]
            record={'fixed_tapes':tapes,'expected_marks':expect,'categorical_packet_B_ticks':cat}
            if eager:
                record['categorical_best_global_B_ticks']=[v+(layout['best_global_full_index_B']-raw_index)*SCALE
                                    for v in base['expected_categorical']['expected_source_index_B_outward_ticks']]
            call['variants'][name]=record
        out['calls'].append(call)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',type=Path,default=HERE.parent/'native-screen'/'capture')
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    receipt={'plan_sha256':sha(HERE/'packing-plan.md'),'script_sha256':sha(Path(__file__)),
      'manifest_sha256':MANIFEST,'zlib_runtime_version':zlib.ZLIB_RUNTIME_VERSION,
      'mark_denominator':TICKETS,'occupancy_denominator':SCALE,'layers':[run(a.capture,l) for l in (0,13,27)]}
    a.output.write_text(json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)+'\n')

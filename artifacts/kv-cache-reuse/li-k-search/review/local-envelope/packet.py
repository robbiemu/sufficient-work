"""Read compressed mandatory blocks and the actual random low-line addresses."""
import argparse
import copy
from fractions import Fraction
import json
from pathlib import Path
import struct
import zlib

import numpy as np

from common import (BLOCK, DIM, LINE, ROW, SUBJECT, T, Port, Source, Tickets, decode, digest,
                    dumps, grid, ids_hash, pad, read_layer, tape)
from nested import GEOMETRY, PACKET, PLANE, Online, Read, codec, copied_port

HIGH=GEOMETRY+PLANE


class PacketWriter:
    """Independent directory arena and fixed-stride body arena; existing offsets never move."""
    def __init__(self):
        self.directory=bytearray()
        self.body=bytearray()
        self.occupied=[]
        self.blocks=0
        self.dir_reads=self.dir_writes=0

    def append_block(self,p):
        end,high,low,_,_=p
        a=end+high
        compressor=zlib.compressobj(9)
        enc=compressor.compress(end)+compressor.compress(high)+compressor.flush()
        size=len(enc) if len(pad(enc))<HIGH else 0
        payload=pad(enc) if size else a
        if self.blocks%64==0:
            self.directory.extend(bytes(LINE))
        else:
            self.dir_reads+=LINE
        self.directory[2*self.blocks:2*self.blocks+2]=size.to_bytes(2,"little")
        self.dir_writes+=LINE
        # Poison unused reserved space. The decoder must skip it by address.
        self.body.extend(payload+bytes([0xA5])*(HIGH-len(payload))+low)
        self.occupied.append(payload+low)
        self.blocks+=1

    def check(self,online,old):
        h=online.headers[-1]
        compressed_body=sum(map(len,self.occupied))-PLANE*self.blocks
        occupied=h+bytes(self.directory)+b"".join(self.occupied)
        reserve=LINE+len(self.directory)+len(self.body)
        assert old["wire_sha256_excluding_reserved_holes"]==digest(occupied)
        counts={"directory_B":len(self.directory),"mandatory_high_body_B":compressed_body,
            "prefix_descriptor_B":len(h),"low_plane_B":PLANE*self.blocks,"occupied_index_B":len(occupied),
            "reserved_index_B":reserve,"raw_K_refetched_at_seals_B":len(online.seal_reads)*LINE,
            "packet_body_writes_B":compressed_body+PLANE*self.blocks,"directory_line_writes_B":self.dir_writes,
            "directory_prior_line_reads_B":self.dir_reads,"prefix_header_writes_including_initial_B":LINE*len(online.headers),
            "prefix_header_reads_at_seals_B":self.blocks*LINE}
        for k,v in counts.items():
            assert v==old[k]
        formats={"planes":codec(online.wire()),"nibbles":codec(h+b"".join(p[0]+p[3] for p in online.seals))}
        assert formats==old["global_eager_full_index_formats"]
        best=min(z["smaller_sequential_B"] for z in formats.values())
        assert best==old["best_global_full_index_B"]
        return counts,best

    def port(self,header):
        return PacketPort(header,bytes(self.directory),bytes(self.body))


class PacketPort:
    """Logical raw read access backed by independently metered header, directory, body."""
    def __init__(self,header,directory,body):
        self.desc,self.dir,self.body=Port(header),Port(directory),Port(body)
        self.dirbytes=len(directory)
        self.lengths=None
        self.cache={}

    def read(self,start,size):
        if start==0:
            assert size==LINE
            return self.desc.read(0,LINE)
        if self.lengths is None:
            self.lengths=np.frombuffer(self.dir.read(0,self.dirbytes),"<u2")
        b,off=divmod(start-LINE,PACKET)
        if off<HIGH:
            assert off+size<=HIGH
            if b not in self.cache:
                length=int(self.lengths[b])
                if length:
                    source=self.body.read(b*PACKET,(length+LINE-1)//LINE*LINE)
                    self.cache[b]=zlib.decompress(source[:length])
                else:
                    self.cache[b]=self.body.read(b*PACKET,HIGH)
                assert len(self.cache[b])==HIGH
            return self.cache[b][off:off+size]
        assert size==LINE and off%LINE==0 and off+LINE<=PACKET
        return self.body.read(b*PACKET+off,LINE)

    @property
    def charged(self):
        return self.desc.charged+self.dir.charged+self.body.charged

    def fork(self):
        out=copy.copy(self)
        out.desc,out.dir,out.body=(copied_port(x) for x in (self.desc,self.dir,self.body))
        out.cache=dict(self.cache)
        return out


def run(layer,independent):
    old=next(g for g in json.loads((SUBJECT/"packing.json").read_text())["layers"] if g["layer"]==layer)
    data=read_layer(layer)
    online=Online();packed=PacketWriter();calls=[]
    for j,pos in enumerate(data["query_positions"]):
        n=int(pos)+1
        prev=old["calls"][j];raw=independent["calls"][j]
        k,v=data["key_words"][:n],data["value_words"][:n]
        while online.n<n:
            online.append(k[online.n].astype("<u2").tobytes())
            if len(online.seals)>packed.blocks:
                packed.append_block(online.seals[-1])
        layout,best=packed.check(online,prev["writer"])
        qword=data["query_words"][j]
        qg=grid(qword);q=decode(qword,qg)
        p=packed.blocks*BLOCK
        marks,tape_B,_=tape(layer,n,p)
        rec={"rows":n,"reserved_B":layout["reserved_index_B"],"occupied_B":layout["occupied_index_B"],
             "directory_B":layout["directory_B"],"global_full_eager_index_B":best,"variants":{}}
        change=layout["occupied_index_B"]-len(online.wire())
        for name in ("eager","lazy"):
            port=packed.port(online.headers[-1])
            read=Read(port,Source(k.astype("<u2").tobytes(),v.astype("<u2").tobytes(),n),q,name=="eager")
            m=read.max_search();num=Tickets(qg+read.e)
            ref=raw["variants"][name];pr=prev["variants"][name]
            assert ids_hash(sorted(read.paid))==ref["max_refined_page_ids_sha256"]
            assert ids_hash(sorted(read.dots))==ref["max_original_ids_sha256"]
            report=[]
            for t,tau in enumerate((1,8)):
                r=read.fork()
                actual,hits=r.marks(marks,tau,num)
                expected=ref["first_levels"][t]
                assert ids_hash(sorted(r.dots))==expected["fixed_original_key_ids_sha256"]
                assert ids_hash(sorted(r.s.bought_v))==expected["fixed_original_value_ids_sha256"]
                assert ids_hash(sorted(r.paid))==expected["fixed_low_line_ids_sha256"]
                assert actual["source_index_B"]==pr["fixed_tapes"][t]["packet_source_index_B"]
                assert r.index.charged==expected["fixed_index_B"]+change
                raw_num=expected["expected_B_over_T4_numerator"]
                numerator=raw_num+change*T**4
                assert numerator==pr["expected_marks"][t]["packet_source_index_expectation_numerator"]
                e={"tau":tau,"expected_B":float(Fraction(numerator,T**4)),
                    "fixed_B":actual["source_index_B"],"fixed_index_B":r.index.charged,"fixed_K_B":r.s.k.charged,
                    "fixed_V_B":r.s.v.charged,"fixed_physical_body_line_ids_sha256":ids_hash(sorted(r.index.body.lines)),
                    "fixed_header_plus_directory_B":r.index.desc.charged+r.index.dir.charged,
                    "low_pages":len(r.paid),"original_K_rows":len(r.dots),"original_V_rows":len(r.s.bought_v)}
                if name=="eager":
                    global_num=raw_num+(best-len(online.wire()))*T**4
                    assert global_num==pr["expected_marks"][t]["best_global_source_index_expectation_numerator"]
                    e["global_eager_B"]=float(Fraction(global_num,T**4))
                report.append(e)
            rec["variants"][name]=report
        rec["lazy_beats_global_eager_default"]=(rec["variants"]["lazy"][0]["expected_B"]<
                                               rec["variants"]["eager"][0]["global_eager_B"])
        rec["external_tape_B"]=tape_B
        calls.append(rec)
    return {"layer":layer,"calls":calls}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=int,choices=(0,13,27),required=True)
    p.add_argument("--nested",type=Path,required=True,help="Independent nested.py receipt for this layer")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    dumps(a.output,run(a.layer,json.loads(a.nested.read_text())))

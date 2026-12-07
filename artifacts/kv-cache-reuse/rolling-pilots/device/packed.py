"""Physical writer / snapshots; reader benchmarks open only the matching sealed files and exact tail."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import struct
import sys
from time import perf_counter

for setting in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS"):
    os.environ[setting]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
REPO=Path(os.environ["K_PILOT_REPO"]).resolve()
PACKET=REPO/"artifacts/kv-cache-reuse/rolling-generalization"
CASE=Path(os.environ["K_PILOT_CAPTURE"]).resolve()
STATE=Path(os.environ.get("K_PILOT_STATE",str(HERE/"snapshots"))).resolve()
OFFSETS=(0,382,383)
ARMS=("spectral-rolling","complete")
D=128
H=4
sys.path.insert(0,str(PACKET/"audit"))
import audit_native as audit
audit.setup(REPO,HERE)
import check_mass_formats as fmt
import rolling_replay as rolling
import split_values as sv
import greedy_baselines as base
import kv_cert_intervals as ci
import coded_value_stream as stream

def digest(buf):
    return hashlib.sha256(buf).hexdigest()

def receipt():
    name=PACKET/"holdout/smollm3-pg19-65536-L17.json.gz"
    with gzip.open(name) as f:
        return json.load(f)

def dump(path, value):
    path.write_text(json.dumps(value,allow_nan=False,indent=2)+"\n")

def snapshot_dir(arm,off):
    return STATE/f"{off:03}-{arm}"

class Writer:
    def __init__(self,arm,audit_prices=False):
        self.arm=arm
        self.key=fmt.DeflateCache()
        self.prefix=bytearray()
        self.suffix=bytearray()
        self.metadata=bytearray()
        self.entries=[]
        self.ring_k=np.empty((256,D),dtype="<u2")
        self.ring_v=np.empty_like(self.ring_k)
        self.modes=[0,0,0]
        self.prices=[] if audit_prices else None
        self.published_count=0
        self.count=0

    def append_tile(self,k,v):
        self.key.append(k)
        raw=rolling.decode(v)
        widths,full=base.encode(raw,.049)
        complete=self.arm=="complete"
        pre,ref,old=sv._encode(v,raw,widths,complete)
        first,ftag=sv._deflate(pre)
        second,stag=sv._deflate(ref) if ref else (b"",False)
        if complete:
            _,pu,_,su=sv._geometry(widths)
            joined=(pre[:pu]+ref[:su]).ljust(base.align(pu+su),b"\0")
            one,otag=sv._deflate(old.tobytes())
            both,btag=sv._deflate(joined)
            if self.prices is not None:
                self.prices.append([len(one),len(first),len(second),len(both)])
            blob,tag=min(((one,int(otag)<<2),(first+second,1|int(ftag)<<2|int(stag)<<3),
                          (both,2|int(btag)<<2)),key=lambda t:len(t[0]))
            self.entries.append(len(self.prefix)|tag)
            self.prefix.extend(blob)
            self.modes[tag&3]+=1
        else:
            self.entries.append((len(self.prefix)|int(ftag),len(self.suffix)|int(stag)))
            self.prefix.extend(first)
            self.suffix.extend(second)
            coarse=sv._decode(sv._inflate(first,ftag),None)
            cert=sv._metadata(raw,full,coarse)
            pos=self.count*784
            if self.published_count==self.count and pos%128:
                left=pos-pos%128
                self.metadata[left:pos+784]=self.metadata[left:pos]+cert
            else:
                self.metadata[pos:pos+784]=cert
        self.count+=1

    def publish(self):
        self.kdir=self.key.metadata()
        if self.arm=="complete":
            e=np.array([*self.entries,len(self.prefix)],dtype="<u8")
            hd=struct.pack("<8sQQQ",b"AUDIT001",self.count*D,D,1)
        else:
            e=np.array([*self.entries,(len(self.prefix),len(self.suffix))],dtype="<u8")
            hd=struct.pack("<8sQQQ",b"KVVSPL01",self.count*D,D,784)
        self.vdir=sv._pad(hd+e.tobytes())
        self.metadata.extend(bytes(-len(self.metadata)%D))
        self.published_count=self.count

    def snapshot(self,off,n,q,wire):
        path=snapshot_dir(self.arm,off)
        path.mkdir(exist_ok=True,parents=True)
        pool=self.count*D
        slots=np.arange(pool,n)%256
        for k,v in (("tail-k",self.ring_k[slots]),("tail-v",self.ring_v[slots]),("query",q)):
            np.save(path/(k+".npy"),v,allow_pickle=False)
        kprices=np.diff(np.frombuffer(self.kdir,dtype="<u8",count=self.count+1,offset=32).astype("u8")>>16)
        assert kprices.tolist()==wire["keys"][:self.count]
        if self.arm=="complete":
            assert self.prices==wire["values"][:self.count]
        else:
            entries=np.frombuffer(self.vdir,dtype="<u8",count=2*(self.count+1),offset=32).reshape(-1,2)
            fees=np.diff(entries - entries%128,axis=0)
            assert fees.tolist()==[z[1:3] for z in wire["values"][:self.count]]
        payloads={"key":self.key.stream,"kdir":self.kdir,"value":self.prefix,"vdir":self.vdir}
        if self.arm!="complete":
            payloads.update(suffix=self.suffix,certificate=self.metadata)
        for field,buf in payloads.items():
            with (path/field).open("wb") as f:
                f.write(buf)
                if field=="certificate":
                    f.write(bytes(-len(buf)%D))
        return dict(offset=off,pages=self.count,visible=n,mode_counts=self.modes.copy(),
                    certificate_sha256=(digest(memoryview(self.metadata)[:self.count*784]) if self.arm!="complete" else None),
                    files_B={k:(path/k).stat().st_size for k in payloads})

    def cold(self,kw,vw,n):
        end=((n-64)//128)*128
        for j in range(0,end,128):
            self.append_tile(kw[j:j+128],vw[j:j+128])
        for j in range(end,n):
            self.ring_k[j%256],self.ring_v[j%256]=kw[j],vw[j]
        self.publish()

    def append(self,kw,vw,n):
        j=n-1
        self.ring_k[j%256],self.ring_v[j%256]=kw[j],vw[j]
        if (n-64)//128>self.count:
            j=(self.count*128)%256
            self.append_tile(self.ring_k[j:j+128],self.ring_v[j:j+128])
            self.publish()

def main():
    cli=argparse.ArgumentParser()
    cli.add_argument("--rounds",type=int,default=6)
    cli.add_argument("--prepare-input",action="store_true")
    cli.add_argument("--output",type=Path,default=HERE/"writer.json")
    a=cli.parse_args()
    ledger=receipt()
    cap=CASE/"layer_17.npz"
    assert audit.digest(cap)==ledger["capture_sha256"]
    with np.load(cap) as z:
        pos=z["query_positions"]
        qs,kw,vw=z["q"][:,:H].copy(),z["k"][:,0].copy(),z["v"][:,0].copy()
    if a.prepare_input:
        STATE.mkdir(exist_ok=True,parents=True)
        kw.tofile(STATE/"input-k.u16")
        vw.tofile(STATE/"input-v.u16")
        np.save(STATE/"positions.npy",pos)
        np.save(STATE/"queries.npy",qs)
        if a.rounds==0:
            return
    raw=ledger["wire"][0]
    snapshots={}
    timed=[]
    for trial in range(a.rounds):
        for arm in (ARMS if trial%2==0 else ARMS[::-1]):
            tic=perf_counter()
            w=Writer(arm,audit_prices=True)
            w.cold(kw,vw,int(pos[0])+1)
            row={"trial":trial,"arm":arm,"cold_ms":1e3*(perf_counter()-tic)}
            if trial==0:
                snapshots[arm]=[w.snapshot(0,int(pos[0])+1,qs[0],raw)]
            for i in range(1,int(OFFSETS[-1])+1):
                n=int(pos[i])+1
                tic=perf_counter()
                w.append(kw,vw,n)
                elapsed=1e3*(perf_counter()-tic)
                if i in OFFSETS:
                    row["warm_append_ms" if i==382 else "seal_ms"]=elapsed
                    if trial==0:
                        snapshots[arm].append(w.snapshot(i,n,qs[i],raw))
            timed.append(row)
            dump(a.output,dict(revision="0fe489fd2f3bea791e9d3ffec4b6efe502b0a82a",capture_sha256=ledger["capture_sha256"],
                 frozen_final_certificate_sha256=raw["certificate_sha256"]["spectral"],snapshots=snapshots,raw=timed))
            print(row,flush=True)
            del w
if __name__=="__main__":
    main()

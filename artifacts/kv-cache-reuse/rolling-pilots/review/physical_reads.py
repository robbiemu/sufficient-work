"""Independently count bytes in the writer snapshots under the archived masks."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import zipfile
from exact_leaf import row

def npy(path):
    with path.open("rb") as f:
        assert f.read(8) == b"\x93NUMPY\x01\x00"
        n=struct.unpack("<H",f.read(2))[0]
        f.seek(n,1)
        return f.read()

def replay(receipt,capture,state):
    with gzip.open(receipt) as f:
        archive=json.load(f)
    out=[]
    with capture.open("rb") as f, zipfile.ZipFile(capture) as z:
        for off in (0,382,383):
            ref=next(r for r in archive["rows"] if r["group"]==0 and r["offset"]==off)
            n,p=ref["position"]+1,ref["pages"]
            qraw=b"".join(row(f,z,"q",off,h)[1] for h in range(4))
            tails={a:b"".join(row(f,z,a,r,0)[1] for r in range(p*128,n)) for a in ("k","v")}
            for arm in ("complete","spectral-rolling"):
                snap=state/f"{off:03}-{arm}"
                baseline=ref["arms"][arm]
                assert npy(snap/"query.npy")==qraw
                for name,raw in tails.items():
                    assert npy(snap/f"tail-{name}.npy")==raw
                sz=lambda k:(snap/k).stat().st_size
                actual=2*len(tails["k"])+sum(sz(k) for k in ("value","key","kdir","vdir"))
                if arm=="spectral-rolling":
                    vdir=(snap/"vdir").read_bytes()
                    suffix=[e & ~127 for e in struct.unpack_from("<"+"Q"*(2*(p+1)),vdir,32)[1::2]]
                    assert suffix[-1]==sz("suffix")
                    mask=bytes.fromhex(baseline["mask_hex"])
                    actual+=sz("certificate")+sum(b-a for i,(a,b) in enumerate(zip(suffix,suffix[1:])) if not(mask[i//8]>>(i%8)&1))
                expected=sum(baseline["bill"].get(k,0) for k in ("key_read","value_read","certificate_read","fallback_read"))
                assert actual==expected
                out.append(dict(offset=off,arm=arm,query_B=actual,query_sha256=hashlib.sha256(qraw).hexdigest(),pages=p))
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for key in ("receipt","capture","state"): p.add_argument(key,type=Path)
    print(json.dumps(replay(**vars(p.parse_args())),indent=2))

"""Dense, independent finite-tape reconstitution of implied sample and FP32 words."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import struct
import numpy as np


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def tape(identity, count):
    preseed = hashlib.sha256(json.dumps([*identity,0], separators=(",",":")).encode()).digest()
    seedwords = struct.unpack("<4I",preseed[:16])
    key = np.random.SeedSequence([0x4b3307,*seedwords]).generate_state(4).astype("<u4").tobytes()
    def random(address,size,channel):
        bits = hashlib.blake2b(struct.pack("<QQB",address,size,channel),key=key,digest_size=8).digest()
        return (int.from_bytes(bits,"little")//4096 + .5)*2.**-52
    stack=[]
    end=0
    while end<count:
        size=1<<((count-end).bit_length()-1)
        stack.append((end,size,-math.log1p(-random(end,size,0))/size))
        end+=size
    marks=np.empty(count)
    while stack:
        address,size,clock=stack.pop()
        if size==1:
            marks[address]=-math.expm1(-clock)
            continue
        half=size//2
        other_clock=clock-math.log1p(-random(address,size,2))/half
        pair=(clock,other_clock) if random(address,size,1)<.5 else (other_clock,clock)
        stack.extend([(address,half,pair[0]),(address+half,half,pair[1])])
    return marks


def decode(words):
    return (words.astype("<u4")<<16).view("<f4").astype("f8")


def exact_scaled(words):
    exp=(words[(words&0x7fff)!=0]>>7)&255
    assert exp.min()>0 and exp.max()<255
    power=max(0,134-int(exp.min()))
    values=decode(words)
    integer = np.ldexp(values,power).astype("i8")
    assert np.array_equal(np.ldexp(integer.astype(float),-power),values)
    return integer,power


def run_case(raw, model, name, visible_length, rows, aud, fixed):
    with np.load(raw,allow_pickle=False) as p:
        key, ks=exact_scaled(p["k"][:,0])
        qw=p["q"][:,:4].copy()
        value=decode(p["v"][:,0])
    grid=np.exp2(-np.arange(161)/4)
    stats=[]
    for result,proof in zip(rows,aud,strict=True):
        assert not result["fallback"]
        n,m,off=result["visible"],result["pool"],result["offset"]
        q, qs=exact_scaled(qw[off])
        assert 2*128*int(abs(key).max())*int(abs(q).max()) < 2**63
        dots = q @ key[:n].T
        refs=dots.argmax(axis=1)
        if fixed:
            eligible=np.r_[0,np.arange(m,n)]
            origin=eligible[dots[:,eligible].argmax(axis=1)]
            assert origin.tolist()==result["score_origin_rows"]
        else:
            origin=refs
            assert origin.tolist()==result["pivot"]
        shift = dots[np.arange(4),origin,None]
        weights=np.exp(np.ldexp((dots-shift).astype("f8"),-(ks+qs))/math.sqrt(128))
        dense=(weights @ value[:n])/weights.sum(axis=1)[:,None]
        rms=np.sqrt((weights @ np.einsum("ij,ij->i",value[:n],value[:n]))/weights.sum(axis=1))
        u=tape((model,name,visible_length,17,0,n-1),m)
        assert digest(u.astype("<f8").tobytes())==proof["shared_mark_sha256"]
        first=np.searchsorted(-grid,-(weights[:,:m]/u))
        stop=np.array(result["stops"])
        first=np.where(first<=stop[:,None],first,len(grid)).astype("<u2")
        hot=weights[:,:m]>=grid[stop,None]
        tr=dict(first_entry_sha256=digest(first.tobytes()),heavy_sha256=digest(hot.tobytes()),
                union_sha256=digest((first < len(grid)).any(axis=0).tobytes()))
        assert proof["transcript"]==tr
        got=np.frombuffer(bytes.fromhex(result["emitted_FP32_le_hex"]),dtype="<f4").reshape(4,128)
        words = []
        for h in range(4):
            hot_w=weights[h,:m][hot[h]]
            vh=value[:m][hot[h]]
            tl_w=weights[h,m:n]
            lt = (first[h]<len(grid))&~hot[h]
            den=tl_w.sum()+hot_w.sum()
            num=tl_w @ value[m:n]+hot_w @ vh
            x=((num+grid[stop[h]]*value[:m][lt].sum(axis=0))/(den+grid[stop[h]]*lt.sum())).astype("<f4")
            words.append(x)
        words=np.array(words)
        assert np.array_equal(words.view("<u4"), got.view("<u4")), (name,off,(words!=got).sum())
        assert digest(words.tobytes())==result["output_sha256"]
        worst=np.linalg.norm(got-dense,axis=1)/rms
        assert np.all(worst<=np.array(proof["directed_realized_RMS_billionths"])/1e9)
        assert result["V_B"]==256*((first<len(grid)).any(axis=0).sum()+n-m)
        assert all(int(i%128)==0 for i in [*result["ledger"].values(),*result["packed_exact_K_ledger"].values()])
        assert result["paid_K_B"]==sum(result["ledger"].values())+sum(result["packed_exact_K_ledger"].values())
        stats.append(dict(offset=off,peak_ordinary_weight=float(weights.max()),observed_ratio=float(worst.max()),bytes=result["paid_K_B"]))
    return stats


def main():
    ap=argparse.ArgumentParser()
    for name in ("input","raw","fresh","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pa,ve=[read(a.input/(name+".json")) for name in ("paid","verification")]
    if "cases" in pa:
        cases, checks=pa["cases"],ve["cases"]
        fixed=True
    else:
        cases,checks=[dict(site="later-window",rows=pa["rows"])],[ve]
        fixed=False
    out={}
    for c,v in zip(cases,checks,strict=True):
        loc=c["site"]
        if loc=="later-window":
            corpus, length, original="pg19-later-window-100000",65536,a.fresh/"layer_17.npz"
        else:
            corpus,length,original="pg19",int(loc),a.raw/("pg19-"+loc)/"layer_17.npz"
        out[loc]=run_case(original,"smollm3",corpus,length,c["rows"],v["rows"],fixed)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print([(k,len(v),max(row["observed_ratio"] for row in v)) for k,v in out.items()])


if __name__=="__main__":
    main()

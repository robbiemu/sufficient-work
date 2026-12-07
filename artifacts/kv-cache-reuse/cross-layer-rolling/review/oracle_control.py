"""Rebuild nested records from archived complete bytes and compare equal-quality full readers."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import struct
import sys
import zlib

for name in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
import numpy as np
from verify_rolling import align

T=128


def pack_fields(values,bits):
    digits=(values[:,:,None]>>np.arange(bits,dtype="u1"))&1
    return np.packbits(digits.reshape(len(values),-1),axis=1,bitorder="little")


def write_block(raw):
    compressed=zlib.compress(raw,1)
    need=2+len(compressed)
    if align(need)>=len(raw):return raw,0
    return (struct.pack("<H",len(compressed))+compressed).ljust(align(need),b"\0"),1


def open_block(data,flag):
    if not flag:return data
    n,=struct.unpack_from("<H",data)
    assert not any(data[n+2:])
    return zlib.decompress(data[2:2+n])


def used_sizes(header):
    tags=((np.frombuffer(header,dtype="u1",count=32)[:,None]>>np.arange(0,8,2,dtype="u1"))&3).ravel()
    widths=np.array([4,6,8,16],dtype=int)[tags]
    return 32+int(np.where(widths==16,256,68).sum()),int(np.where(widths==16,0,16*(widths-4)).sum())


def typed_tile(complete,pre,ref,joined):
    """Round-trip both stronger complete readers under the original directory geometry."""
    old,oc=write_block(complete)
    p,pc=write_block(pre)
    s,sc=write_block(ref)
    joint,jc=write_block(joined)
    # Low two directory bits distinguish old, two framed banks, joined banks.
    # Next two bits declare per-bank zlib framing. Addresses always clear the low 7 bits.
    candidates=[(old,oc<<2),(p+s,1|(pc<<2)|(sc<<3)),(joint,2|(jc<<2))]
    selected=[]
    for arms in (candidates[:2],candidates):
        chosen,flags=min(arms,key=lambda pair:len(pair[0]))
        from_directory=(128|flags)
        assert from_directory&~127==128
        kind=from_directory&3
        compressed=bool(from_directory&4)
        if kind==0:
            assert open_block(chosen,compressed)==complete
        elif kind==1:
            if compressed:
                end=align(2+struct.unpack_from("<H",chosen)[0])
            else:
                end=align(used_sizes(chosen)[0])
            assert open_block(chosen[:end],compressed)==pre
            assert open_block(chosen[end:],bool(from_directory&8))==ref
        else:
            unpacked=open_block(chosen,compressed)
            offset, count=used_sizes(unpacked)
            assert len(unpacked)==align(offset+count)
            assert not any(unpacked[offset+count:])
            assert unpacked[:offset].ljust(align(offset),b"\0")==pre
            assert unpacked[offset:offset+count].ljust(align(count),b"\0")==ref
        selected.append((kind,len(chosen)))
    assert selected[0][1]==min(len(old),len(p)+len(s))
    assert selected[1][1]==min(len(old),len(p)+len(s),len(joint))
    return (len(old),len(p),len(s),len(joint)),[a for a,_ in selected]


def recode(raw):
    buf=np.frombuffer(raw,dtype='u1')
    tags=((buf[:32,None]>>np.arange(0,8,2,dtype="u1")) & 3).ravel()
    bits=np.array([4,6,8,16],dtype=int)[tags]
    oldfee=16*bits+4*(bits!=16)
    prefee=np.where(bits==16,256,68)
    reffee=np.where(bits==16,0,16*(bits-4))
    o=32+np.cumsum(oldfee)-oldfee
    p=32+np.cumsum(prefee)-prefee
    r=np.cumsum(reffee)-reffee
    p_used=32+sum(prefee)
    r_used=sum(reffee)
    prefix=np.zeros(align(p_used),dtype="u1")
    refine=np.zeros(align(r_used),dtype="u1")
    prefix[:32]=buf[:32]
    for b in (4,6,8,16):
        rows=np.flatnonzero(bits==b)
        if not len(rows):continue
        offsets=o[rows,None]
        pp=p[rows,None]
        if b==16:
            ix=np.arange(256)
            prefix[pp+ix]=buf[offsets+ix]
            continue
        ix=np.arange(4)
        prefix[pp+ix]=buf[offsets+ix]
        enc=buf[offsets+4+np.arange(16*b)]
        if b==8:
            code=enc.view("i1").astype("i2")
        else:
            digits=np.unpackbits(enc,axis=1,bitorder="little").reshape(len(rows),128,b)
            word=np.sum(digits*(1<<np.arange(b)),axis=2)
            code=np.where(word&(1<<(b-1)),word-(1<<b),word)
        mag=np.abs(code).astype("u1")
        hi=(mag>>(b-4)) + 8*(code<0).astype("u1")
        prefix[pp+4+np.arange(64)]=pack_fields(hi,4)
        if b>4:
            lo=mag&((1<<(b-4))-1)
            refine[r[rows,None]+np.arange(16*(b-4))]=pack_fields(lo,b-4)
    pbytes=prefix.tobytes()
    rbytes=refine.tobytes()
    together=prefix[:p_used].tobytes()+refine[:r_used].tobytes()
    return pbytes,rbytes,together.ljust(align(len(together)),b"\0")


def group_cost(raw):
    from growing_wire import Values
    from split_values import _decode as decode_complete_split
    # Build the full comparator exactly as the archived reader did, including directed row choices.
    store=Values(.049)
    archived,_=store.append(raw)
    costs=[]
    bind=np.zeros((2,3),dtype=int)
    for page,(start,stop) in enumerate(zip(store.entries,store.entries[1:])):
        complete=bytes(store.stream[start:stop])
        p,s,joined=recode(complete)
        assert np.array_equal(decode_complete_split(p,s).view("u8"),archived[page*T:(page+1)*T].view("u8"))
        lens,selected=typed_tile(complete,p,s,joined)
        costs.append(lens)
        for ref,mode in enumerate(selected):bind[ref,mode]+=1
    return np.array(costs,dtype="i8"), bind.tolist()


def key_cost(raw):
    import check_mass_formats as fmt
    keys=fmt.DeflateCache()
    keys.append(raw)
    meta=keys.metadata()
    n,attrs=struct.unpack_from("<QQ",meta)
    assert n==len(raw) and attrs==3
    offsets=np.frombuffer(meta,dtype="<u8",count=n//T+1,offset=32)>>16
    prices=np.diff(offsets).astype("i8")
    assert prices.sum()==len(keys.stream)
    assert len(meta)==align(32+8*(n//T+1))
    return prices.tolist()


def task(job):
    capture, layer, out=job
    path=capture/f"layer_{layer:02d}.npz"
    meta=json.loads((capture/"manifest.json").read_bytes())
    read_digest=sha256(path.read_bytes()).hexdigest()
    assert read_digest==meta["layer_file_sha256"][path.name]
    with np.load(path,allow_pickle=False) as data:
        values=data["v"]
        keys=data["k"]
        positions=data["query_positions"]
    assert positions.tolist()==meta["query_positions"]
    pool=(int(positions[-1])+1-64)//128*128
    assert sha256(values.tobytes()).hexdigest()==meta["operand_sha256_le_u16"][str(layer)]["v"]
    assert sha256(keys.tobytes()).hexdigest()==meta["operand_sha256_le_u16"][str(layer)]["k"]
    records=[group_cost(values[:pool,g]) for g in (0,1)]
    keys=[key_cost(keys[:pool,g]) for g in (0,1)]
    dest=out/f"{capture.name}-L{layer:02d}.json.gz"
    price=dict(case=meta["id"],workload=meta["workload"],layer=layer,
               capture_sha256=read_digest,banks=[b.tolist() for b,_ in records],
               modes=[m for _,m in records],keys=keys,positions=positions.tolist())
    dest.write_bytes(gzip.compress(json.dumps(price,separators=(",",":")).encode(),mtime=0))
    return str(dest)


def summary(sealed,receipts,stride=896,physical=None):
    group_rows=defaultdict(list)
    cases=set()
    frequencies=np.zeros((2,3),dtype=int)
    physical_hits=0
    for path in sorted(sealed.glob("*.json.gz")):
        if not (receipts/path.name).is_file():continue
        price=json.loads(gzip.decompress(path.read_bytes()))
        data=json.loads(gzip.decompress((receipts/path.name).read_bytes()))
        assert price["capture_sha256"]==data["source"]["capture_sha256"]
        case,work,layer=price["case"],price["workload"],price["layer"]
        witness={}
        if physical and (physical/path.name).is_file():
            real=json.loads(gzip.decompress((physical/path.name).read_bytes()))
            assert real["source"]["capture_sha256"]==price["capture_sha256"]
            witness={(r["group"],r["offset"]):r for r in real["rows"]}
        cases.add(case)
        frequencies+=np.sum(np.array(price["modes"]),axis=0)
        for g,bank in enumerate(price["banks"]):
            costs=np.asarray(bank)
            original,prefix,refine,joined=costs.T
            alt=np.minimum(original,prefix+refine)
            alt2=np.minimum(alt,joined)
            previous=0
            K=np.asarray(price["keys"][g])
            for row in data["rows"]:
                if row["group"]!=g: continue
                position=row["offset"]
                p=row["sealed"]//T
                assert row["rows"]==price["positions"][position]+1
                assert p==(row["rows"]-64)//T and row["sealed"]==p*T
                phase="cold" if not position else "warm" if p==previous else "seal"
                assert row["phase"]==phase
                raw_tail=256*(row["rows"]-row["sealed"])
                om=align(32+8*(p+1))
                sm=align(32+16*(p+1))
                complete,nested=row["complete"],row["rolling"]
                assert not (complete["retry"] or nested["retry"])
                mask=np.unpackbits(np.frombuffer(bytes.fromhex(nested["coarse_mask_hex"]),dtype="u1"),
                                   count=p,bitorder="little").astype(bool)
                v0=om+int(original[:p].sum())+raw_tail
                v1=sm+int((prefix[:p]+refine[:p]*(~mask)).sum())+raw_tail
                assert complete["bill"]["value_read"]==v0 and nested["bill"]["value_read"]==v1
                assert nested["bill"]["certificate_read"]==896*p
                assert complete["bill"]["key_read"]==nested["bill"]["key_read"]
                assert int(mask.sum())==nested["coarse_tiles"]
                for arm,vd,var in ((complete,om,original),(nested,sm,prefix+refine)):
                    right={"key_read":om+int(K[:p].sum())+raw_tail,
                           "value_read":v0 if arm is complete else v1,"fallback_read":0}
                    if arm is nested: right["certificate_read"]=896*p
                    if position:right["append_raw_pair_write"]=512
                    if p>previous:
                        right.update(seal_raw_pair_read=512*T*(p-previous),
                                     seal_key_data_write=int(K[previous:p].sum()),
                                     seal_key_directory_write=om,seal_value_directory_write=vd,
                                     seal_value_data_write=int(var[previous:p].sum()),
                                     seal_static_write=(896*(p-previous) if arm is nested else 0))
                        if position:right["seal_directory_read"]=om+vd
                        else:right["cold_raw_tail_write"]=2*raw_tail
                    assert right==arm["bill"] and sum(right.values())==arm["bytes"]
                costs_for=[]
                for arr in (alt,alt2):
                    per=original-arr
                    costs_for.append(int(per[:p].sum()+per[previous:p].sum()))
                query_saving=align(stride*p)-896*p
                writer_delta=0
                if p>previous:
                    writer_delta=(align(stride*p)-(stride*previous//T)*T
                                  +(T if (stride*previous)%T else 0)-896*(p-previous))
                modeled_nested=int(nested["bytes"])+query_saving+writer_delta
                if (g,position) in witness:
                    r=witness[g,position]
                    assert r["rolling"]["output_sha256"]==nested["output_sha256"]
                    assert r["rolling"]["bound"]==nested["bound"]
                    assert r["rolling"]["coarse_mask_hex"]==nested["coarse_mask_hex"]
                    assert r["complete"]["bytes"]==complete["bytes"]
                    assert r["rolling"]["bytes"]==modeled_nested
                    assert r["rolling"]["bill"]["certificate_read"]==align(stride*p)
                    physical_hits+=1
                dd=int(modeled_nested-complete["bytes"])
                group_rows[(case,work,layer,position)].append((dd,dd+costs_for[0],dd+costs_for[1],
                                              int(complete["bytes"]),modeled_nested,512*row["rows"],row["phase"]))
                previous=p
    by_layer=defaultdict(list)
    by_stack=defaultdict(list)
    source=[]
    for (case,work,layer,pos),rows in group_rows.items():
        assert len(rows)==2 and rows[0][-1]==rows[1][-1]
        d,a,b,full,nest,raw=[sum(col) for col in zip(*[r[:-1] for r in rows])]
        by_layer[(work,layer)].append((d,a,b,raw,case))
        by_stack[(case,work,pos)].append((d,a,b,raw,case))
        source.append([case,work,layer,pos,rows[0][-1],d,a,b,full,nest,raw])

    def stats(rows):
        n=len(rows)
        if n==0:return {}
        get95=lambda x:sorted(x)[(95*n+99)//100-1]
        h=defaultdict(lambda:[0,0,0])
        for d,a,b,raw,case in rows:
            for i,x in enumerate((d,a,b)):h[case][i]+=x
        return dict(calls=n,histories=len(h),sum_delta=[sum(x[i] for x in rows) for i in range(3)],
                    wins=[sum(x[i]<0 for x in rows) for i in range(3)],
                    history_wins=[sum(x[i]<0 for x in h.values()) for i in range(3)],
                    p95=[get95([x[i] for x in rows]) for i in range(3)],
                    p95_pp=[100*float(get95([Fraction(x[i],x[3]) for x in rows])) for i in range(3)])
    layers={f"{work}/{layer}":stats(rows) for (work,layer),rows in sorted(by_layer.items())}
    hist=defaultdict(list)
    for (case,work,pos),rows in by_stack.items():
        if len(rows)==28:
            d,a,b,r=[sum(c) for c in zip(*[x[:4] for x in rows])]
            hist[work].append((d,a,b,r,case))
            hist["pooled"].append((d,a,b,r,case))
    phases=defaultdict(list)
    layer_cases=defaultdict(list)
    for case,work,layer,pos,phase,d,a,b,full,nest,raw in source:
        phases[phase].append((d,a,b,raw,case))
        layer_cases[(case,layer)].append((d,a,b,raw,case))
    ledger_dir=sealed/"paired"
    ledger_dir.mkdir(exist_ok=True)
    ledger=dict(columns=["case","workload","layer","offset","phase","original_delta_B","two_format_delta_B",
                         "three_format_delta_B","frozen_complete_B","nested_B","raw_KV_B"],rows=sorted(source))
    suffix="" if stride==896 else f"-stride{stride}"
    (ledger_dir/f"lines{suffix}.json.gz").write_bytes(gzip.compress(json.dumps(ledger,separators=(",",":")).encode(),mtime=0))
    return dict(cases=sorted(cases),metadata_stride=stride,physical_rows_checked=physical_hits,
        columns=["original_complete","tilewise_original_or_two_banks","tilewise_original_or_two_banks_or_joined"],
        mode_frequencies=frequencies.tolist(),phase={k:stats(v) for k,v in phases.items()},
        case_layer={f"{case}/{layer}":stats(v) for (case,layer),v in sorted(layer_cases.items())},
        layers=layers,stack={k:stats(v) for k,v in hist.items()},group_records=2*len(source),
        layer_intersection=[[i for i in range(28) if all(layers.get(f"{w}/{i}",{}).get("p95",[1]*3)[j]<0 for w in ("pg19","ruler"))] for j in range(3)])


def main():
    p=ArgumentParser()
    for key in ("repo","program","work","captures","out","receipts"):p.add_argument(key,type=Path)
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--summary-only",action="store_true")
    p.add_argument("--metadata-stride",type=int,default=896,choices=(784,896))
    p.add_argument("--physical-receipts",type=Path)
    params=p.parse_args()
    sys.path.insert(0,str(params.program))
    import rolling_replay as roll
    roll.modules(params.repo,params.work)
    params.out.mkdir(exist_ok=True)
    if not params.summary_only:
        from multiprocessing import get_context
        futures=[]
        with ProcessPoolExecutor(max_workers=params.jobs,mp_context=get_context("fork")) as pool:
            for case in sorted(params.captures.iterdir()):
                for layer in range(28):
                    if not (params.out/f"{case.name}-L{layer:02d}.json.gz").is_file():
                        futures.append(pool.submit(task,(case,layer,params.out)))
            for done in as_completed(futures):print(done.result(),flush=True)
    result=summary(params.out,params.receipts,params.metadata_stride,params.physical_receipts)
    suffix="" if params.metadata_stride==896 else f"-stride{params.metadata_stride}"
    (params.out/f"summary{suffix}.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ("layers","case_layer")}))


if __name__=="__main__":
    main()

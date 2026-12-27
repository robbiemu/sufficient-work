"""Fresh paired comparison of exact product formation. Single guarded CPU only."""
from time import perf_counter
START=perf_counter()
from hashlib import sha256
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import resource
import subprocess
import sys
import numpy as np

from night_guard import poll
poll()
import calibrate as old
from calibrate import nd
import centers as base
import repair as core
import test_repair

if not __debug__ or old.torch.get_num_threads()!=1 or sys.byteorder!="little":
    raise RuntimeError("Need assertions, one CPU thread and little-endian arithmetic")

FOLDER=Path("receipts/repair")
REPORT=FOLDER/"build.json"
BINARY=Path("bins/repair.so")
SRC=Path(__file__).with_name("repair.cpp")
FLAGS=["-std=c++17","-O3","-march=armv8.6-a+i8mm","-fno-math-errno","-ffp-contract=off","-fPIC","-shared"]
OUR=("repair_run.py","repair.py","test_repair.py","repair.cpp")


def build():
    poll(force=True)
    FOLDER.mkdir(exist_ok=True)
    assert not REPORT.exists() and not BINARY.exists() and not BINARY.is_symlink()
    t=perf_counter()
    tmp=BINARY.with_suffix(".part")
    assert not tmp.is_symlink()
    subprocess.run(["g++",*FLAGS,str(SRC),"-o",str(tmp)],timeout=30,check=True)
    tmp.rename(BINARY)
    t1=perf_counter()
    poll()
    test_repair.run(core.load(BINARY))
    out=dict(compiler=subprocess.check_output(["g++","-dumpfullversion"],text=True).strip(),
        code=old.provenance(OUR),binary=nd.digest(BINARY),flags=FLAGS,
        build=t1-t,tests=perf_counter()-t1,through=perf_counter()-START)
    with REPORT.open("xb") as f:
        f.write(old.encoded(out))
    print("checked",nd.digest(REPORT),out["through"],flush=True)


def measure(raw,inputs,lib,kernel,route,group,cache,baseline):
    start=perf_counter()
    new=group not in cache[0]
    if new:
        cache[0][group]=core.split(lib,inputs,127)
    x=cache[0][group]
    t1=perf_counter()
    w=core.split(lib,raw,7)
    t2=perf_counter()
    y,e,notes=core.product(lib,w,x,route)
    t3=perf_counter()
    dots=kernel.run(w.words,x.words,"dense")
    t4=perf_counter()
    table=core.costs(lib,y,e,dots,w,x)
    t5=perf_counter()
    packed=base.five(table,*raw.shape)
    assert packed["hashes"][0]==baseline
    t6=perf_counter()
    assert np.array_equal(base.dense_ref(w.words,x.words),dots)
    base.raw_check(raw,inputs,core.Sample(y),e)
    prod=sha256(dots.tobytes()).hexdigest()
    price=sha256(json.dumps(table,separators=(",",":")).encode()).hexdigest()
    end=perf_counter()
    check=dict(product=prod,table=price,x=x.report,w=w.report,unit=e,packets=packed)
    timers=dict(activation=t1-start,weight=t2-t1,original=t3-t2,kernel=t4-t3,losses=t5-t4,
                packets=t6-t5,direct_check=end-t6,through=t6-start,total=end-start)
    notes.update(weight_split=w.split_s,activation_split=x.split_s if new else 0.)
    rec=dict(method=route,actual=notes["used"],extra=notes,seconds=timers,cache_miss=new)
    return check,rec,table,y


def operation(w,x,lib,kernel,name,group,cache,baseline):
    start=perf_counter()
    try:
        return measure(w,x,lib,kernel,name,group,cache,baseline)
    except core.Fallback:
        stop=perf_counter()
    result,record,_,table,(y,e)=base.measure(w,x,kernel,"dense",group,cache[1],baseline,None)
    del result["arithmetic"]
    record.update(actual="fallback",method=name,extra=None)
    record["seconds"]["rejected"]=stop-start
    for field in ("total","through"):
        record["seconds"][field] += stop-start
    return result,record,table,y


def same(a,b):
    if a.shape==b.shape:
        return np.array_equal(a,b)
    if a.ndim==2:
        a,b=b,a
    return all(core.at(a[i,j])==b[i,j] for i,j in np.ndindex(b.shape))


def layer(j,handle,banks,lib,kernel,pins):
    start=perf_counter()
    path=old.FOLDER/f"layer-{j:02}.json.gz"
    payload=path.read_bytes()
    before=json.loads(gzip.decompress(payload))
    assert before["number"]==j
    check_pin=sha256(payload).hexdigest()
    weights,inputs,elapsed=old.load_layer(handle,banks,j)
    methods=["compact","repair"]
    rows={}
    for r in range(2):
        cache={label:({}, {}) for label in methods}
        for name in old.PROJECTION:
            poll()
            saved=before["rows"][name]
            pos=old.TASKS.index((j,name))
            assert saved["pos"]==pos
            group=saved["bank"]
            w,x=weights[name],inputs[group]
            prior={k:v for k,v in saved["check"].items() if k!="arithmetic"}
            row=rows.setdefault(name,dict(pos=pos,bank=group,shape=list(w.shape),passes=[]))
            measurements=[]
            previous=None
            for label in old.order(methods,pos,r):
                poll()
                check,record,table,y=operation(w,x,lib,kernel,label,group,cache[label],pins[pos])
                t=perf_counter()
                assert old.encoded(prior)==old.encoded(check) and table==saved["blocks"]
                if previous is not None:
                    assert same(previous,y)
                previous=y
                record["cross_check_s"]=perf_counter()-t
                measurements.append(record)
                del y
            del previous
            row["passes"].append(measurements)
            row["match"]=dict(product=prior["product"],table=prior["table"],packets=prior["packets"]["hashes"])
    return dict(number=j,clip=check_pin,rows=rows,through=perf_counter()-start,
                read=elapsed,peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("phase",choices=("build","development","comparison"))
    a=ap.parse_args()
    if a.phase=="build":
        build()
        return
    poll(force=True)
    assert REPORT.is_file()
    record=json.loads(REPORT.read_bytes())
    assert record["binary"]==nd.digest(BINARY)
    assert old.provenance(OUR)==record["code"]
    kernel=old.Kernels()
    lib=core.load(BINARY)
    kernel_check=json.loads(Path("receipts/kernel-build.json").read_bytes())
    assert kernel_check["source"]==nd.digest(SRC.with_name("tiles.cpp"))
    assert kernel_check["binary"]==nd.digest(Path("bins/tiles.so"))
    fmt=old.pins()
    capture=json.loads(Path("receipts/qwen-capture.json").read_bytes())
    assert nd.digest(old.BANKS)==capture["digest"] and fmt["validation"]==capture["banks"]
    code=old.provenance((*old.FILES,*OUR))
    code.update(build=nd.digest(REPORT),inputs=capture["digest"],tiles=kernel_check["binary"])
    root=old.check_weights()
    with (np.load(old.BANKS,allow_pickle=False) as banks,
          old.safe_open(str(root/"model.safetensors"),framework="pt",device="cpu") as handle):
        startup=perf_counter()-START
        for j in (old.ORDER[:2] if a.phase=="development" else old.ORDER[2:]):
            poll(force=True)
            path=FOLDER/f"measure-{j:02}.json.gz"
            if path.exists():
                data=json.loads(gzip.decompress(path.read_bytes()))
                assert data["number"]==j and data["code"]==code
                continue
            item=layer(j,handle,banks,lib,kernel,fmt["sketches"])
            item.update(setup=startup,code=code)
            t=perf_counter()
            data=gzip.compress(old.encoded(item),compresslevel=4,mtime=0)
            temp=path.with_suffix(".part")
            with temp.open("wb") as h:
                h.write(data)
            temp.rename(path)
            print("measured",j,nd.digest(path),round(item["through"],6),
                  round(perf_counter()-t,6),"seconds",flush=True)
            for route in ("compact","repair"):
                acts=[r for x in item["rows"].values() for p in x["passes"] for r in p if r["method"]==route]
                print(route,dict(Counter(z["actual"] for z in acts)),
                      sum(z["seconds"]["total"] for z in acts),flush=True)


if __name__=="__main__":
    main()

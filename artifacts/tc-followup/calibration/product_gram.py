"""Additional exact second moments of the same two products, with keyed source checks."""
from time import perf_counter
START = perf_counter()

from hashlib import sha256
import gzip
import argparse
import json
from pathlib import Path
import resource
import numpy as np


def exact(y):
    """(y.T @ y) in integer arithmetic via exact binary64 limb matrix multiplies."""
    m,n = y.shape
    b = (53-(m-1).bit_length())//2
    assert m*((1<<b)-1)**2<1<<53 and y.dtype==object
    z = abs(y)
    signs = np.sign(y).astype(np.float64)
    chunks = []
    while np.any(z):
        chunks.append((z & ((1<<b)-1)).astype(np.float64)*signs)
        z = z >> b
    s = np.zeros((n,n),dtype=object)
    for j,x in enumerate(chunks):
        for i in range(j+1):
            p = (x.T @ chunks[i]).astype(np.int64).astype(object)
            s += (p if i==j else p+p.T)*(1<<((i+j)*b))
    assert np.array_equal(s,s.T)
    return s,dict(width=b,limbs=len(chunks))


def validate(y,e,meta):
    m,n = y.shape
    assert n==64 and meta["exponent"]==2*e and m==meta["m"]
    a = (y*y).reshape(m,2,32)
    assert int(a.sum(axis=2).max())==meta["largest_row_sq"]
    assert int(a.sum(axis=0).max())==meta["largest_column_sq"]
    matrix,params = exact(y)
    d = matrix.diagonal()
    assert [sum(d[:32]),sum(d[32:])]==meta["frobenius_sq"]
    for i,j in ((0,63),(16,17),(31,32),(50,59),(27,27)):
        assert sum(a*b for a,b in zip(y[:,i],y[:,j],strict=True))==matrix[i,j]
    raw = matrix[np.triu_indices(64)]
    estimate = np.ldexp(raw.astype(float),2*e)
    old = np.asarray(meta["small_gram"])
    scale = max(np.abs(estimate))
    delta = float(np.max(np.abs(estimate-old))/scale)
    assert 0<=delta<1e-10
    return dict(params=params,powers=2*e,numerators=raw.tolist(),delta=delta)


def main():
    from night_guard import poll
    import calibrate as c
    import dyadic
    ap = argparse.ArgumentParser()
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    a = ap.parse_args()
    poll(force=True)
    stamps = c.provenance([*c.FILES,"product_gram.py"])
    dest = Path("receipts/lattice-gram")
    dest.mkdir(exist_ok=True)
    capture = json.loads(Path("receipts/qwen-capture.json").read_bytes())
    assert c.nd.digest(c.BANKS)==capture["digest"] and c.pins()["validation"]==capture["banks"]
    root = c.check_weights()
    with (np.load(c.BANKS,allow_pickle=False) as banks,
          c.safe_open(str(root/"model.safetensors"),framework="pt",device="cpu") as handle):
        setup = perf_counter()-START
        c.log(setup=setup,code=stamps)
        for j in c.ORDER[a.begin:a.end]:
            poll(force=True)
            prior = (c.FOLDER/f"layer-{j:02}.json.gz").read_bytes()
            old = json.loads(gzip.decompress(prior))
            assert all(old["code"][k]==v for k,v in stamps.items() if k!="product_gram.py")
            pin = sha256(prior).hexdigest()
            output = dest/f"gram-{j:02}.json.gz"
            if output.exists():
                z = json.loads(gzip.decompress(output.read_bytes()))
                assert z["code"]==stamps and z["pin"]==pin
                continue
            start = perf_counter()
            weights,activations,reading = c.load_layer(handle,banks,j)
            data = {}
            for key in c.PROJECTION:
                poll()
                rec = old["rows"][key]
                t = perf_counter()
                w = dyadic.checked(weights[key])
                x = dyadic.checked(activations[rec["bank"]])
                y,e,p = dyadic.exact_target(w,x)
                assert p==rec["check"]["arithmetic"] and e==rec["check"]["unit"]
                t1 = perf_counter()
                z = validate(y,e,rec["lattice"])
                data[key] = dict(**z, pos=rec["pos"], product=t1-t, gram=perf_counter()-t1)
            rec = dict(code=stamps, setup=setup, pin=pin, layer=j, data=data, read=reading,
                       seconds=perf_counter()-start, peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            buf = gzip.compress(c.encoded(rec),compresslevel=4,mtime=0)
            tmp = output.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(buf)
            tmp.rename(output)
            c.log(layer=j,path=output.name,digest=sha256(buf).hexdigest(),
                  elapsed=rec["seconds"],peak=rec["peak"])


if __name__=="__main__":
    assert __debug__
    main()

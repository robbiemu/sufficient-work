"""One-state sampled W4A8 messages with native Paley and Sylvester transforms."""
from time import perf_counter
START = perf_counter()
from functools import lru_cache
from hashlib import sha256
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import resource
import numpy as np

import native
from finite_sample import lattice,parts,residual,header

if not __debug__:
    raise RuntimeError("Assertions required")


@lru_cache(None)
def small(m):
    r,q = native.TABLE[m]
    h = np.array(native.paley(q) if q else [[1]],dtype=float)
    assert np.array_equal(h.T,h) and r*len(h)==m
    h.flags.writeable = False
    return r,h


def flat(a):
    """Public orthogonal map, symmetric for all three supplied matrices."""
    m,n = a.shape
    r,h = small(m)
    y = h@a.reshape(r,len(h),n)
    j = 1
    while j<r:
        g = y.reshape(-1,2,j,len(h),n)
        u,v = g[:,0].copy(),g[:,1].copy()
        g[:,0],g[:,1] = u+v,u-v
        j *= 2
    return y.reshape(m,n)/np.sqrt(m)


def encode_scalar(u,L,rng):
    y = u+(L-1)/2
    assert np.min(y)>=.5 and np.max(y)<=L-1.5
    j = np.floor(y+.5).astype(np.int32)
    f = y-j
    assert np.min(f)>=-.5 and np.max(f)<=.5
    draw = rng.random(f.shape)
    words = j-(draw<.5*(f-.5)**2)+(draw>=1-.5*(f+.5)**2)
    assert np.min(words)>=0 and np.max(words)<L
    return words.astype(np.uint8)


def encode(w,x,signs,word,i):
    m = len(w)
    assert m in native.TABLE and w.shape==(m,64) and x.shape==(64,64)
    assert signs.shape==(m,) and np.all(abs(signs)==1)
    step = float(header(word))
    a = encode_scalar(w,16,np.random.default_rng([20261226,i,11]))
    b = encode_scalar(x/step,256,np.random.default_rng([20261226,i,12]))
    v = a.ravel()
    msg = (word.to_bytes(2,"little")+np.packbits(signs>0,bitorder="little").tobytes()+
           (v[::2]+(v[1::2]<<4)).tobytes()+b.tobytes())
    return msg,a-7.5,(b-127.5)*step


def decode(m,msg):
    if m not in native.TABLE or len(msg)!=2+m//8+32*m+4096:
        raise ValueError("bad message length")
    i,j = 2+m//8,2+m//8+32*m
    d = float(header(int.from_bytes(msg[:2],"little")))
    signs = 2.*np.unpackbits(np.frombuffer(msg[2:i],np.uint8),bitorder="little")-1
    q = np.frombuffer(msg[i:j],np.uint8)
    w = np.stack((q&15,q>>4),axis=1).reshape(m,64)-7.5
    x = (np.frombuffer(msg[j:],np.uint8).reshape(64,64)-127.5)*d
    return signs[:,None]*flat(w@x),w,x


def example(C,A,B,case,i):
    assert case["states"]==1 and case["method"]=="cubic" and case["shift_bits"]==0
    if not case["available"]:
        return dict(valid=False,reason="missing header")
    m = len(C)
    d = float(header(case["word"]))
    p,q = m/4,8*d*d
    sigma = np.sqrt(p*q)
    assert float(F(case["sigma2"]))==p*q
    t = perf_counter()
    small(m)
    setup = perf_counter()-t
    U,s,V = np.linalg.svd(C,full_matrices=False)
    tau = s/np.sqrt(2.)
    z = np.maximum(0,tau/sigma-1)
    mu = np.sqrt(z)
    L = B@(V.T*np.divide(np.sqrt(p)*mu,s,where=mu>0,out=np.zeros_like(mu)))
    coeff = (mu/(np.sqrt(p)*(1+z)))[:,None]
    w0 = A@L
    x0 = (coeff*(U.T@A))@B
    tests = dict(left=residual(w0,np.sqrt(p)*U*mu),right=residual(x0,coeff*(U.T@C)))
    H = lattice.hadamard()
    fixed = [float(np.max(abs(flat(w0@H.T)))/7),float(np.max(abs(H@x0/d))/127)]
    inner,outer = [],[]
    rng = np.random.default_rng([20261226,i,9])
    for _ in range(32):
        h = H*rng.choice([-1,1],size=64)
        x = h@x0
        inner.append(float(np.max(abs(x/d))/127))
        if inner[-1]<=1:
            break
    pre = w0@h.T
    rng = np.random.default_rng([20261226,i,10])
    for _ in range(32):
        signs = rng.choice([-1,1],size=m)
        w = flat(signs[:,None]*pre)
        outer.append(float(np.max(abs(w))/7))
        if outer[-1]<=1:
            break
    record = dict(inner=inner,outer=outer,word=case["word"],tests=tests,
                  fixed=fixed,rank=int(sum(mu>0)),table=setup)
    if max(inner[-1],outer[-1])>1:
        return dict(record,valid=False,reason="attempts")
    tests["inverse"] = residual(signs[:,None]*flat(w),pre)
    y = signs[:,None]*flat(w@x)
    tests["product"] = residual(y,w0@x0)
    tests["balance"] = float(np.max(abs(np.sum(w*w,axis=0)-p*sum(z)/64))/max(1,p*sum(z)/64))
    bias = parts(y-C)
    losses = [float(v+p*k+q*np.sum(w*w)+64*p*q) for v,k in zip(bias,parts(x),strict=True)]
    support = 64*p*q+sum(np.where(tau<sigma,tau**2,2*sigma*tau-p*q))
    tests["support"] = float(abs(sum(losses)/2-support)/support)
    t0 = perf_counter()
    msg,a,b = encode(w,x,signs,case["word"],i)
    assert 8*len(msg)==case["payload"]
    t1 = perf_counter()
    out,r,s = decode(m,msg)
    t2 = perf_counter()
    errors = int(np.sum(a!=r)+np.sum(b!=s))
    tests["restore"] = residual(out,signs[:,None]*flat(a@b))
    return dict(record,valid=bool(errors==0 and all(0<=v<1e-8 for v in tests.values())),
                losses=losses,bias=bias,support=float(support),realized=parts(out-C),
                bits=8*len(msg),decode_errors=errors,assemble=t1-t0,decode=t2-t1)


def main():
    from night_guard import poll
    import calibrate as c
    import dyadic
    import product_gram
    poll(force=True)
    path = Path("receipts/native-sample.json")
    assert not path.exists()
    files = ["product_gram.py","rotation.py","exact_screen.py","rotate_sample.py",
             "finite_shifts.py","finite_sample.py","native.py","native_sample.py"]
    code = c.provenance([*c.FILES,*files])
    capture = json.loads(Path("receipts/qwen-capture.json").read_bytes())
    assert c.nd.digest(c.BANKS)==capture["digest"] and c.pins()["validation"]==capture["banks"]
    root = c.check_weights()
    rows,pins = {},{}
    with (np.load(c.BANKS,allow_pickle=False) as banks,
          c.safe_open(str(root/"model.safetensors"),framework="pt",device="cpu") as handle):
        setup = perf_counter()-START
        for j in (0,12,14,22):
            poll(force=True)
            a = (c.FOLDER/f"layer-{j:02}.json.gz").read_bytes()
            b = (Path("receipts/lattice-gram")/f"gram-{j:02}.json.gz").read_bytes()
            old,gram = (json.loads(gzip.decompress(v)) for v in (a,b))
            assert old["number"]==j==gram["layer"] and gram["pin"]==sha256(a).hexdigest()
            assert all(code[k]==v for k,v in gram["code"].items())
            weights,batches,read = c.load_layer(handle,banks,j)
            pins[j] = dict(clip=gram["pin"],gram=sha256(b).hexdigest(),read=read)
            for key in c.PROJECTION if j in (0,12) else ("o_proj",):
                poll()
                r = old["rows"][key]
                i = r["pos"]
                assert i not in rows
                t = perf_counter()
                w = dyadic.checked(weights[key])
                x = dyadic.checked(batches[r["bank"]])
                y,e,arith = dyadic.exact_target(w,x)
                meta = r["lattice"]
                assert e==r["check"]["unit"] and arith==r["check"]["arithmetic"]
                exact = product_gram.validate(y,e,meta)
                assert all(gram["data"][key][k]==v for k,v in exact.items())
                case = native.screen(meta,"cubic")
                C = np.ldexp(y.astype(float),e)
                t1 = perf_counter()
                record = example(C,w,x.T,case,i)
                rows[i] = dict(layer=j,key=key,result=record,proof_time=t1-t,
                               sample_time=perf_counter()-t1)
                c.log(pos=i,valid=record["valid"])
    assert sorted(rows)==[*range(14),101,157]
    data = dict(rows=rows,inputs=pins,code=code,setup=setup,seconds=perf_counter()-START,
                peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,numpy=np.__version__)
    path.write_bytes(c.encoded(data))
    c.log(digest=c.nd.digest(path),seconds=data["seconds"],valid=sum(a["result"]["valid"] for a in rows.values()))


if __name__=="__main__":
    main()

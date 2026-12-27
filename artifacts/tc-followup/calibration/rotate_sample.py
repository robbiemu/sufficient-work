"""Reconstruct equal-price shared factors, then encode and decode two example draws.

The continuous case uses simulated dither. The finite alternative also puts
the 128 independent 16-bit shift words into the packet. No packet is saved.
"""
from time import perf_counter
START = perf_counter()
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import numpy as np

import exact_screen
import lattice
import rotation

if not __debug__:
    raise RuntimeError("Assertions required")


def transform(x, signs, inverse=False):
    m, n = x.shape
    assert m == len(signs)
    phase = np.exp((-0.5j*np.pi/m)*np.arange(m))
    if inverse:
        q = np.zeros((m+1,n), complex)
        q[:m] = (np.sqrt(2*m)*phase.conj())[:,None]*x
        q[0] *= np.sqrt(2.)
        return signs[:,None]*np.fft.irfft(q,axis=0,n=2*m)[:m]
    a = x*signs[:,None]
    q = np.fft.rfft(np.concatenate((a,a[::-1])),axis=0)
    y = (q[:m]*phase[:,None]).real/np.sqrt(2*m)
    y[0] /= np.sqrt(2.)
    return y


def shifts(words):
    assert words.dtype == np.dtype("<u2") and words.shape == (2,64)
    v = (words.astype(float)+0.5)/65536-0.5
    return v[0][None,:],v[1][:,None]


def encode(w,x,signs,word,external,words=None):
    m = len(signs)
    assert m%8 == 0 and w.shape == (m,64) and x.shape == (64,64)
    assert np.all(np.abs(signs)==1)
    u,v = external if words is None else shifts(words)
    d = float(exact_screen.header(word))
    a = np.floor(w+u+0.5).astype(np.int64)
    b = np.floor(x/d+v+0.5).astype(np.int64)
    q = (a%16).astype(np.uint8).ravel()
    msg = (word.to_bytes(2,"little")+np.packbits(signs>0,bitorder="little").tobytes()
           +(q[::2]+(q[1::2]<<4)).tobytes()+(b%256).astype(np.uint8).tobytes())
    if words is not None:
        msg += words.tobytes()
    return msg,(a-u,(b-v)*d)


def decode(m,msg,external=None):
    """Public shape, packet, and for the first model only, shared dither."""
    base = 2+m//8+32*m+4096
    if m<=0 or m%8 or len(msg)!=base+(256 if external is None else 0):
        raise ValueError("incorrect packet size")
    d = float(exact_screen.header(int.from_bytes(msg[:2],"little")))
    i = 2+m//8
    j = i+32*m
    signs = 2.*np.unpackbits(np.frombuffer(msg[2:i],np.uint8),bitorder="little")-1
    q = np.frombuffer(msg[i:j],np.uint8)
    a = np.stack((q&15,q>>4),axis=1).reshape(m,64)
    b = np.frombuffer(msg[j:base],np.uint8).reshape(64,64)
    u,v = external if external is not None else shifts(np.frombuffer(msg[base:],"<u2").reshape(2,64))
    w = (a-u+8)%16-8
    x = ((b-v+128)%256-128)*d
    return transform(w@x,signs,True),w,x


def residual(p,q):
    return float(np.linalg.norm(p-q)/max(1.,np.linalg.norm(q)))


def parts(x):
    return [float(np.sum(u*u)) for u in np.hsplit(x,2)]


def draw(C,w,x,signs,case,i,finite):
    rng = np.random.default_rng([20261226,i,2+int(finite)])
    ticks = rng.integers(0,65536,size=(2,64),dtype="<u2") if finite else None
    source = None if finite else (rng.random(w.shape)-.5,rng.random(x.shape)-.5)
    packet,(a,b) = encode(w,x,signs,case["word"],source,ticks)
    out,wa,xb = decode(len(C),packet,source)
    assert 8*len(packet) == case["payload"]+2048*finite
    d = float(F(case["step"]))
    wraps = int(np.sum(abs(wa-a)>1e-10)+np.sum(abs(xb-b)>d*1e-10))
    return dict(bits=8*len(packet),wrap_errors=wraps,losses=parts(out-C),
                residual=residual(out,transform(a@b,signs,True)))


def witness(C,A,B,case,i):
    m,n = C.shape
    assert n==64 and case["width"]==64 and case["bits"]==4
    if not case["available"]:
        return dict(valid=False,reason="no header")
    d = float(F(case["step"]))
    p,q = m/12,32*d*d/12
    sigma = np.sqrt(p*q)
    U,s,V = np.linalg.svd(C,full_matrices=False)
    tau = s/np.sqrt(2.)
    z = np.maximum(0,tau/sigma-1)
    mu = np.sqrt(z)
    left = B@(V.T*np.divide(np.sqrt(p)*mu,s,where=mu>0,out=np.zeros_like(mu)))
    scale = (mu/(np.sqrt(p)*(1+z)))[:,None]
    right = scale*(U.T@A)
    a,b = A@left,right@B
    tests = dict(left=residual(a,np.sqrt(p)*U*mu),right=residual(b,scale*(U.T@C)))
    H = lattice.hadamard()
    al = 7.5
    bl = 127.5*d
    fixed = [float(np.max(abs(transform(a@H.T,np.ones(m))))/al),float(np.max(abs(H@b))/bl)]
    rng = np.random.default_rng([20261226,i,0])
    inner,outer = [],[]
    for _ in range(32):
        R = H*rng.choice([-1,1],size=64)
        x = R@b
        inner.append(float(np.max(abs(x))/bl))
        if inner[-1]<=1:
            break
    pre = a@R.T
    rng = np.random.default_rng([20261226,i,1])
    for _ in range(32):
        signs = rng.choice([-1,1],size=m)
        w = transform(pre,signs)
        outer.append(float(np.max(abs(w))/al))
        if outer[-1]<=1:
            break
    result = dict(valid=False,inner=inner,outer=outer,fixed=fixed,tests=tests,
                  rank=int(sum(mu>0)),word=case["word"])
    if max(inner[-1],outer[-1])>1:
        return dict(result,reason="attempts")
    tests["inverse"] = residual(transform(w,signs,True),pre)
    tests["product"] = residual(transform(w@x,signs,True),a@b)
    tests["balance"] = float(np.max(abs(np.sum(w*w,axis=0)-p*sum(z)/64))/max(1,p*sum(z)/64))
    bias = parts(transform(w@x,signs,True)-C)
    losses = [float(y+p*h+q*np.sum(w*w)+64*p*q) for y,h in zip(bias,parts(x),strict=True)]
    support = 64*p*q+sum(np.where(tau<sigma,tau*tau,2*sigma*tau-p*q))
    tests["support"] = float(abs(sum(losses)/2-support)/support)
    cont = draw(C,w,x,signs,case,i,False)
    fine = draw(C,w,x,signs,case,i,True)
    valid = (all(0<=v<1e-8 for v in tests.values()) and
             all(a["wrap_errors"]==0 and 0<=a["residual"]<1e-8 for a in (cont,fine)))
    return dict(result,valid=valid,losses=losses,bias=bias,support=float(support),
                continuous=cont,finite=fine)


def main():
    from night_guard import poll
    import calibrate as c
    import dyadic
    import product_gram
    poll(force=True)
    path = Path("receipts/rotation-sample.json")
    assert not path.exists()
    code = c.provenance([*c.FILES,"product_gram.py","rotation.py","exact_screen.py","rotate_sample.py"])
    capture = json.loads(Path("receipts/qwen-capture.json").read_bytes())
    assert c.nd.digest(c.BANKS)==capture["digest"] and c.pins()["validation"]==capture["banks"]
    root = c.check_weights()
    rows,pins = {},{}
    with (np.load(c.BANKS,allow_pickle=False) as banks,
          c.safe_open(str(root/"model.safetensors"),framework="pt",device="cpu") as handle):
        setup = perf_counter()-START
        for j in (0,12):
            poll(force=True)
            a = (c.FOLDER/f"layer-{j:02}.json.gz").read_bytes()
            b = (Path("receipts/lattice-gram")/f"gram-{j:02}.json.gz").read_bytes()
            old,gram = (json.loads(gzip.decompress(v)) for v in (a,b))
            assert old["number"]==j==gram["layer"] and gram["pin"]==sha256(a).hexdigest()
            assert all(code[k]==v for k,v in gram["code"].items())
            weights,batches,read = c.load_layer(handle,banks,j)
            pins[j] = dict(clip=gram["pin"],gram=sha256(b).hexdigest(),read=read)
            for key in c.PROJECTION:
                poll()
                r = old["rows"][key]
                i = r["pos"]
                assert i==len(rows)
                t = perf_counter()
                w = dyadic.checked(weights[key])
                x = dyadic.checked(batches[r["bank"]])
                y,e,arith = dyadic.exact_target(w,x)
                meta = r["lattice"]
                assert e==r["check"]["unit"] and arith==r["check"]["arithmetic"]
                exact = product_gram.validate(y,e,meta)
                assert all(gram["data"][key][k]==v for k,v in exact.items())
                case = rotation.screen(meta)
                C = np.ldexp(y.astype(float),e)
                t1 = perf_counter()
                record = witness(C,w,x.T,case,i)
                rows[i] = dict(layer=j,key=key,result=record,proof_time=t1-t,
                               sample_time=perf_counter()-t1)
                c.log(pos=i,valid=record["valid"])
    assert len(rows)==14
    data = dict(rows=rows,inputs=pins,code=code,setup=setup,seconds=perf_counter()-START,
                peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,numpy=np.__version__)
    path.write_bytes(c.encoded(data))
    c.log(digest=c.nd.digest(path),seconds=data["seconds"],valid=sum(a["result"]["valid"] for a in rows.values()))


if __name__=="__main__":
    main()

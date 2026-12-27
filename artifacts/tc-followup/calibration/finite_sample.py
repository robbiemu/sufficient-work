"""Numerical example packets for (24) to (27), N=4. No public random tape."""
from time import perf_counter
START = perf_counter()
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import numpy as np

from rotate_sample import parts, residual, transform, lattice
from finite_shifts import screen, header

if not __debug__:
    raise RuntimeError("Assertions required")


def table():
    """Index i by three base-four digits. The low dibit of a word is the intercept."""
    mul = np.array([[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]])
    state = np.arange(256)
    point = np.arange(64)
    h = np.broadcast_to((state&3)[:,None],(256,64)).copy()
    for j in range(3):
        h ^= mul[(state[:,None]>>(2*j+2))&3,(point>>(2*j))&3]
    return h


SHIFT = table()


def code(x,h,L,rng):
    M = (L-1)/2
    y = 4*(x+M)
    assert np.max(abs(x))<=M-1/8
    j = np.floor(y+.5).astype(np.int64)
    f = y-j
    assert np.all(abs(f)<=.5)
    lo,hi = .5*(f-.5)**2,.5*(f+.5)**2
    draw = rng.random(x.shape)
    K = j-(draw<lo)+(draw>=1-hi)
    assert np.min(K)>=0 and np.max(K)<=4*(L-1)
    labels = (K+3-h)//4
    assert np.min(labels)>=0 and np.max(labels)<L
    restored = -M+K/4+(((h-K)%4)-1.5)/4
    assert np.max(abs(restored-x))<=.75
    return labels.astype(np.uint8),restored


def encode(w,x,signs,word,i):
    m = len(w)
    assert m%8==0 and w.shape==(m,64) and x.shape==(64,64)
    assert signs.shape==(m,) and np.all(abs(signs)==1)
    seeds = np.random.default_rng([20261226,i,6]).integers(0,256,size=2,dtype=np.uint8)
    u,v = (SHIFT[k] for k in seeds)
    d = float(header(word))
    a,y = code(w,u[None,:],16,np.random.default_rng([20261226,i,7]))
    b,z = code(x/d,v[:,None],256,np.random.default_rng([20261226,i,8]))
    q = a.ravel()
    message = (word.to_bytes(2,"little")+seeds.tobytes()+
               np.packbits(signs>0,bitorder="little").tobytes()+
               (q[::2]+(q[1::2]<<4)).tobytes()+b.tobytes())
    return message,y,d*z


def decode(m,message):
    if m<=0 or m%8 or len(message)!=4+m//8+32*m+4096:
        raise ValueError("bad packet size")
    i,j = 4+m//8,4+m//8+32*m
    word = int.from_bytes(message[:2],"little")
    d = float(header(word))
    s,t = message[2:4]
    signs = 2.*np.unpackbits(np.frombuffer(message[4:i],np.uint8),bitorder="little")-1
    q = np.frombuffer(message[i:j],np.uint8)
    a = np.stack((q&15,q>>4),axis=1).reshape(m,64)
    b = np.frombuffer(message[j:],np.uint8).reshape(64,64)
    w = a-7.5+(SHIFT[s][None,:]-1.5)/4
    x = (b-127.5+(SHIFT[t][:,None]-1.5)/4)*d
    return transform(w@x,signs,True),w,x


def example(C,A,B,case,i):
    assert case["bits"]==4 and case["width"]==64 and case["states"]==4
    if not case["available"]:
        return dict(valid=False,reason="no step")
    m = len(C)
    W,V = float(F(case["W"])),float(F(case["V"]))
    d = float(header(case["word"]))
    p,q = 3*m/32,3*d*d
    sigma = np.sqrt(p*q)
    assert W==59/8 and V==1019/8 and p*q==float(F(case["sigma2"]))
    U,s,R = np.linalg.svd(C,full_matrices=False)
    tau = s/np.sqrt(2.)
    z = np.maximum(0,tau/sigma-1)
    mu = np.sqrt(z)
    left = B@(R.T*np.divide(np.sqrt(p)*mu,s,where=mu>0,out=np.zeros_like(mu)))
    coeff = (mu/(np.sqrt(p)*(1+z)))[:,None]
    a = A@left
    b = (coeff*(U.T@A))@B
    tests = dict(left=residual(a,np.sqrt(p)*U*mu),right=residual(b,coeff*(U.T@C)))
    inner,outer = [],[]
    H = lattice.hadamard()
    rng = np.random.default_rng([20261226,i,4])
    for _ in range(32):
        h = H*rng.choice([-1,1],size=64)
        x = h@b
        inner.append(float(np.max(abs(x/d))/V))
        if inner[-1]<=1:
            break
    rng = np.random.default_rng([20261226,i,5])
    pre = a@h.T
    for _ in range(32):
        signs = rng.choice([-1,1],size=m)
        w = transform(pre,signs)
        outer.append(float(np.max(abs(w))/W))
        if outer[-1]<=1:
            break
    record = dict(inner=inner,outer=outer,word=case["word"],tests=tests,rank=int(sum(mu>0)))
    if max(inner[-1],outer[-1])>1:
        return dict(record,valid=False,reason="attempts")
    tests["inverse"] = residual(transform(w,signs,True),pre)
    tests["product"] = residual(transform(w@x,signs,True),a@b)
    tests["balance"] = float(np.max(abs(np.sum(w*w,axis=0)-p*sum(z)/64))/max(1,p*sum(z)/64))
    bias = parts(transform(w@x,signs,True)-C)
    losses = [float(y+p*t+q*np.sum(w*w)+64*p*q) for y,t in zip(bias,parts(x),strict=True)]
    support = 64*p*q+sum(np.where(tau<sigma,tau*tau,2*sigma*tau-p*q))
    tests["support"] = float(abs(sum(losses)/2-support)/support)
    t = perf_counter()
    msg,y,v = encode(w,x,signs,case["word"],i)
    assert 8*len(msg)==case["payload"]
    t1 = perf_counter()
    out,r,s = decode(m,msg)
    t2 = perf_counter()
    errors = int(np.sum(y!=r)+np.sum(v!=s))
    tests["restore"] = residual(out,transform(y@v,signs,True))
    return dict(record,valid=bool(errors==0 and all(0<=z<1e-8 for z in tests.values())),
                losses=losses,bias=bias,support=float(support),realized=parts(out-C),
                bits=8*len(msg),decode_errors=errors,assemble=t1-t,decode=t2-t1)


def main():
    from night_guard import poll
    import calibrate as c
    import dyadic
    import product_gram
    poll(force=True)
    path = Path("receipts/finite-sample.json")
    assert not path.exists()
    files = ["product_gram.py","rotation.py","exact_screen.py","rotate_sample.py",
             "finite_shifts.py","finite_sample.py"]
    code = c.provenance([*c.FILES,*files])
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
                case = screen(meta)
                C = np.ldexp(y.astype(float),e)
                t1 = perf_counter()
                record = example(C,w,x.T,case,i)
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

"""Independent original-data, physical-codec and ledger checks."""
import base64
import gzip
import hashlib
import json
import math
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np

repo = Path.cwd()
scratch = Path(__file__).resolve().parent
base = repo / "artifacts/kv-cache-reuse"
proj = base / "rolling-pilots/projection"
sys.path[:0] = [str(base / "cross-layer-rolling/compact/program"), str(base / "rolling-generalization/index")]
import rolling_replay
rolling_replay.modules(repo,scratch)
import split_values
import replay_index as ref

digest = lambda x: hashlib.sha256(x).hexdigest()
def words(x):
    f = np.array(x, dtype="<f4")
    u = f.view("<u4")
    return ((u + 32767 + ((u >> 16) & 1)) >> 16).astype("<u2")

a=np.zeros((128,128))
a[:,0]=1
a[:,1]=1/4
tt=split_values.SplitValues(.049,compress=True)
tt.append(words(-400*a))
tt.append(words(a))
f = tt.decode(1,False)
assert np.array_equal(f, np.broadcast_to(f[0],f.shape))
assert not f[:,2:].any()
assert np.array_equal(rolling_replay.decode(words(a)),a)
assert np.array_equal(rolling_replay.decode(words(-400*a)),-400*a)
_, _, _, es, rs = tt.get_fields(1)
original = [F(x) for x in a[0]]
full = [F(x) for x in f[0]]
retained_sum = [399*z + t for z,t in zip(full,original)]
q = 400 * sum(z*z for z in original)
er = {}
for name,w in (("f32",np.asarray([float(z/400) for z in retained_sum],dtype="<f4")),
               ("bf16",rolling_replay.decode(words([float(z/400) for z in retained_sum])))):
    y = [F(float(z)) for z in w]
    sample_num = 399*F(float(rs[0])) + sum(abs(z-400*t) for z,t in zip(retained_sum,y))
    upper_sq = sample_num**2/(400*(399*F(float(es[0]))+sum(z*z for z in original)))
    actual_sq = sum(z*z for z in y)/q
    assert upper_sq < F(49,1000)**2 and actual_sq > F(1,20)**2
    er[name] = [math.sqrt(upper_sq),math.sqrt(actual_sq)]
print("Physical constant tiles, 128-D raw and decoded",er)

cap = Path(sys.argv[1])
with cap.open("rb") as src:
    h=hashlib.file_digest(src,"sha256").hexdigest()
projection = json.loads((proj/"projection-receipt.json").read_bytes())
priced = json.loads(gzip.decompress((base/"rolling-generalization/holdout/smollm3-pg19-65536-L17.json.gz").read_bytes()))
assert priced["capture_sha256"]==projection["raw_sha256"]==h
ab=(proj/"address-masks.json.gz").read_bytes()
assert digest(ab)==projection["address_masks_sha256"]
masks=json.loads(gzip.decompress(ab))
with np.load(cap,allow_pickle=False) as dat:
    vw,kw,queries,positions = dat["v"][:,0].copy(), dat["k"][:,0].copy(), dat["q"][:,:4].copy(),dat["query_positions"]
wire=next(item for item in priced["wire"] if item["group"]==0)
pages=len(wire["values"])
tape=split_values.SplitValues(.049,compress=True)
tape.append(vw[:pages*128])
assert np.array_equal([(tape.prefix_bytes(i),tape.suffix_bytes(i)) for i in range(pages)],np.array(wire["values"])[:,1:3])
assert digest(tape._metadata) == wire["certificate_sha256"]["spectral"]
print("Physical complete physical extents and spectral blob",pages,wire["certificate_sha256"]["spectral"])
v=rolling_replay.decode(vw)
v2=np.einsum("ij,ij->i",v,v)
k=rolling_replay.decode(kw)
for row in projection["queries"]:
    m,n,j=row["pool"],row["position"]+1,row["offset"]
    assert int(positions[j])==n-1
    marks=ref.ClockForest(ref.dyadic_roots(m),ref.seed_for(row["identity"],0)).complete(m)
    assert digest(marks.astype("<f8").tobytes())==row["shared_mark_sha256"]
    logits=np.einsum("hd,nd->hn",rolling_replay.decode(queries[j]),k[:n],optimize=False)/math.sqrt(128)
    w=np.exp(logits-np.max(logits,axis=1,keepdims=True))
    stops=[ref.stop_one(wh,v[:n],v2[:n],m,marks,row["common_published_V_norm"])["entry"] for wh in w]
    assert stops==row["stops"]
    head_mask = w[:,:m] >= marks * ref.GRID[stops,None]
    union = head_mask.any(axis=0)
    assert digest(union.astype("u1").tobytes())==row["transcript"]["union_sha256"]
    assert np.array_equal(np.unpackbits(np.frombuffer(base64.b64decode(masks[str(j)]["true_rows"]),dtype="u1"),bitorder="little")[:m],union)
    shape = union.reshape(-1,128)
    per_tile = shape.sum(axis=1)
    active = np.flatnonzero(per_tile)
    comp_raw = sum(2*128*sum(tile) for tile in shape)
    raw_v = (int(comp_raw)+256*(n-m))
    dir_lines = set(i//128 for i in range(32))
    cert_lines=set()
    v_pool=0
    hybrid_pool=0
    for i in active.tolist():
        dir_lines.update(a//128 for a in range(32+16*i,32+16*(i+2)))
        cert_lines.update(a//128 for a in range(784*i,784*(i+1)))
        plen=tape.prefix_bytes(i)
        v_pool+=plen
        hybrid_pool+=min(plen,256*int(per_tile[i]))
    joint=v_pool+256*(n-m)+128*(len(dir_lines)+len(cert_lines))
    assert raw_v==row["common_hit_and_tail_values_B"]
    assert (v_pool,joint,raw_v,int(comp_raw)-hybrid_pool)=={0:(1103616,1243008,148224,22016),383:(449792,518400,97536,22528)}[j]
    print("Call",j,"stops",stops,"head counts",head_mask.sum(axis=1).tolist(),"union",int(union.sum()),"seals",len(active),"prefix",v_pool,"directory lines",len(dir_lines),"cert lines",len(cert_lines),"V total",joint,"BF16 total",raw_v,"oracle saving",int(comp_raw)-hybrid_pool)

# Two transfer caveats at zero centered radius and on a shared mark across rows.
D=F(3,2)
assert (F(1)-1/D)**2/(1/D)==F(1,6)
print("Centered R=0 miss, squared normalized error",F(1,6))
print("One common uniform on sixteen rows, P(|Z|>=8)=1 vs advertised independent Bennett cap",2*math.exp(-4*(3*math.log(3)-2)))


from pathlib import Path
import hashlib
import importlib.util
import json
import math
import os
import time
import numpy as np

ROOT = Path(os.environ["K_BOUNDED_REPO"]).resolve()
HERE = Path(__file__).resolve().parent
PACKET = ROOT / "artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix"
GUARD = PACKET.with_name("directed-sampled-output")
RAW = Path(os.environ["K_BOUNDED_RAW"]).resolve()

def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result

def digest(path):
    with open(path, "rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()

def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True)+"\n")

def setup():
    os.chdir(ROOT)
    p = module("native_progressive", PACKET / "progressive_rows.py")
    import kv_cert_intervals as iv
    s = module("word_issuer", GUARD / "replay.py")
    g = module("word_gate", GUARD / "gate.py")
    assert digest(GUARD/"gate.py") == "a55ebdd8dc567d1a340be9722375a44e032b9dfa649977683e255bd4e11c4e4b"
    assert digest(GUARD/"replay.py") == "e19eb22e98d36443f24e72e77e08751867768f64eaa13a9fec0e88a8bd4416c7"
    assert digest(PACKET/"progressive_rows.py") == "d322db68eb111869dfc0369eb09d0c612ee8a5a41615834f31664e32484f991e"
    assert digest(PACKET/"row_reader.py") == "ae63856ad08cf724425941b81629b548bb69f1b11665423282cb2979851e3b4b"
    s.p, s.iv, s.gate = p, iv, g
    s.glo, s.ghi = g.exact_grid(p.GRID)
    return p,s

def load_raw(p):
    assert digest(RAW) == p.prior.TEST_SHA
    with np.load(RAW, allow_pickle=False) as z:
        return z["query_positions"], z["q"][[382,383],:4].copy(), z["k"][:,0].copy(), z["v"][:,0].copy()

def case(p, positions, i):
    off = (382,383)[i]
    n = int(positions[off])+1
    m = (n-64)//128*128
    seed = p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    return off,m,n,seed

def schedule(p, q, m, n, result, meta):
    clock, marks, path, _, _, words, loaded = meta
    final = [next((hits, hot) for head, j, hits, hot in path if head==h and j==result["stops"][h]) for h in range(4)]
    tail = np.arange(m,n)
    ids = np.unique(np.concatenate([tail] + [a for a,_ in final])).astype("<u4")
    assert len(ids) == result["bill"]["V_union_rows"] + n-m
    row_words = np.array([loaded[int(i)] for i in ids],dtype="<u2")
    exact = p.prior.decode(row_words)
    pivots = p.prior.decode(np.array([loaded[i] for i in result["pivot"]],dtype="<u2"))
    shifts = np.diag(q @ pivots.T) / math.sqrt(p.D)
    true_weights = np.exp(q @ exact.T / math.sqrt(p.D)-shifts[:,None])
    coeff = np.zeros((len(ids),4),dtype="<f8")
    for h,(hits, hot) in enumerate(final):
        pos = np.searchsorted(ids,hits)
        coeff[pos,h] = p.GRID[result["stops"][h]]
        known = np.searchsorted(ids,np.r_[hot,tail])
        coeff[known,h] = true_weights[h,known]
    return ids,coeff,final

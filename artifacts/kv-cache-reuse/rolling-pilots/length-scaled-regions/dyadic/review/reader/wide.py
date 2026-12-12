"""Verify every observed coarse-test decision, then rebuild both wide tapes."""
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np

import reconstruct as x
from audit_paid import checked_dots
from lifecycle import trajectory, grow, concise
from replay_paid import evaluate

packet, raw, nested, reports, mpfr, accumulator, out = map(Path, sys.argv[1:])
assert __debug__
CASES = [f"{name}-{n}" for name in ("pg19","ruler") for n in (16384,32768,65536)] + ["nested"]


def extrema(words, cumulative=False):
    """Magnitude bits are monotone for unsigned, finite BF16 words."""
    z = (words & 32767).reshape(len(words), -1)
    low = np.where(z == 0, 32767, z).min(axis=1)
    high = z.max(axis=1)
    assert np.all(low >= 128) and np.all(high < 0x7f80)
    if cumulative:
        low, high = np.minimum.accumulate(low), np.maximum.accumulate(high)
    return low, high


def peak(low, high):
    assert 0 < low <= high
    shift = max(0, 134 - (int(low) >> 7))
    m = (128 + (int(high) & 127)) << ((int(high) >> 7) + shift - 134)
    assert m < 1 << 50
    return m, shift


def integers(words, size, shift):
    scaled = np.ldexp(x.decode(words), shift)
    assert np.max(np.abs(scaled)) == size
    unpacked = scaled.astype("i8")
    assert np.array_equal(scaled, unpacked)
    return unpacked


def multiply(q, k):
    """Signed high and unsigned low limbs. Each 128-term subtotal fits int64."""
    parts = lambda z: (z & ((1<<24)-1), z >> 24)
    assert max(int(abs(z).max()) for z in (*parts(q),*parts(k))) <= (1<<26)
    return sum((a @ b.T).astype(object) << (24*(i+j))
               for i,a in enumerate(parts(q)) for j,b in enumerate(parts(k)))


def weights(difference, scale):
    a,b = x.enclosure(abs(difference),scale)
    if difference >= 0:
        return a,b
    return x.W*x.W//b, (x.W*x.W+a-1)//a


def verify(k, v, windows, i, j, case, control, qsize, qshift, ksize, kshift):
    nominal, queries, positions = windows[i]
    n = int(positions[j])+1
    qi = integers(queries[j],qsize,qshift)
    ki = integers(k[:n],ksize,kshift)
    maxima = list(map(int,np.max(np.abs(ki),axis=0)))
    bound = max(sum(abs(int(c))*p for c,p in zip(row,maxima,strict=True)) for row in qi)
    assert bound < (1<<62)
    exact = multiply(qi,ki)
    got,scale = checked_dots(queries[j],ki,kshift)
    assert np.array_equal(exact,got) and scale == -qshift-kshift
    entry = dict(case=case, nominal=nominal, offset=j, visible=n, coarse=qsize*ksize*128,
                 column_bound=bound, max_dot=int(np.max(np.abs(exact))), scale=scale,
                 sha256=x.digest(got.astype("<i8")))
    assert entry == control
    print(case,j,n*4,"independent dots match",flush=True)
    targets = tuple(int(pos[t]) for _,_,pos in windows for t in (0,127,255,383))
    writer = x.Writer(len(k),(packet/"prefill-bank.bin").read_bytes(),targets)
    for _,_,pos in windows[:i+1]:
        for t in pos:
            if int(t) < n:
                grow(writer,k,v,int(t)+1)
    assert writer.n == n and writer.width == 8
    cold = int(windows[0][2][0])+1
    rec = evaluate(writer,queries[j],cold,mpfr,case,j,quiet=True)
    cursor = i*384+j
    path = reports / f"{case}-{cursor}-{cursor+1}.jsonl"
    assert concise(rec,nominal) == json.loads(path.read_bytes())
    doc = rec["reader"]
    run,trace = x.staged_run(writer,x.decode(queries[j]),int(doc["phase"]),2026121117+n-65216,doc)
    ret = np.r_[0,writer.m:n]
    assert np.array_equal(ret,run.retained)
    tops = exact[:,ret].max(1)
    assert np.array_equal(tops << (266+scale),run.origins)
    delta = exact-tops[:,None]
    assert np.array_equal(delta,got-got[:,ret].max(1)[:,None])
    gap = -delta
    ticks = np.array([weights(int(g),scale) for g in gap.flat],dtype=object).reshape(4,n,2)
    L,U = ticks[:,:,0],ticks[:,:,1]
    lo = np.nextafter(np.ldexp(L.astype(float),-112), -np.inf)
    hi = np.nextafter(np.ldexp(U.astype(float),-112), np.inf)
    lo[L==x.W] = hi[L==x.W] = 1.
    assert np.all((lo[:,ret] >= run.rlo) & (hi[:,ret] <= run.rhi))
    tau = np.array([[float(Fraction(s)/d) for d in doc["grid"]["divisors"]]
                    for s in doc["grid"]["start_fraction"]])
    assert np.array_equal(tau,run.nom)
    marks,_ = x.independent_tape(run,rec,tau)
    assert np.all((marks>0)&(marks<1))
    print(case,j,"complete tape matches",flush=True)
    values = x.decode(v[:n])
    vi,e = x.lattice(values)
    result = x.compare_masks(run,trace,rec,lo,hi,marks,tau,values,vi,e,L,U)
    rms = x.actual_error(vi,e,L,U,run.output)
    assert max(abs(a-b) for a,b in zip(rms,rec["population"]["realized_rms_upper"])) < 1.e-8
    print(case,j,"masks, first entries, words, guard and residuals match",flush=True)
    return dict(**entry,**result,dot_count=4*n,receipt_sha256=x.sha(path),
                shifted_difference_sha256=x.digest(delta.astype("<i8")),tape_sha256=x.digest(marks),
                realized_rms_ceiling_e12=[round(a*1.e12) for a in rms])


def main():
    expected = json.loads(accumulator.read_bytes())
    checked, widest, wide, sources = 0, 0, [], {}
    for case in CASES:
        k,v,windows,sources[case] = trajectory(nested if case=="nested" else raw,case)
        kl,kh = extrema(k,cumulative=True)
        for i,(_,qs,pos) in enumerate(windows):
            ql,qh = extrema(qs)
            assert len(ql)==len(pos)==384
            for j,t in enumerate(pos):
                qsize,qshift = peak(ql[j],qh[j])
                ksize,kshift = peak(kl[t],kh[t])
                checked += 1
                widest = max(widest,qsize,ksize)
                if qsize*ksize*128 >= 1<<62:
                    wide.append(verify(k,v,windows,i,j,case,expected["wide"][len(wide)],
                                       qsize,qshift,ksize,kshift))
    assert checked==expected["checked"]==3456 and len(wide)==len(expected["wide"])==2
    prior = x.PILOTS/"length-scaled-regions/review/grants"
    files = (Path(__file__),Path(x.__file__),packet/"audit_paid.py",packet/"check_accumulator.py",
             packet/"aggregate.py",prior/"audit.py",prior/"weights.c")
    report = dict(checked_prefixes=checked, max_integer_magnitude=widest, wide=wide, archives=sources,
                  accumulator_sha256=x.sha(accumulator), sha256={f.name:x.sha(f) for f in files})
    out.write_text(json.dumps(report,sort_keys=True,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()

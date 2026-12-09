"""Rebuild the earned terminal event sets and emitted words from the raw BF16 operands."""
from common import *
from fractions import Fraction
from statistics import median

def bf(words):
    return (words.astype("<u4")<<16).view("<f4").astype("<f8")

def sha(a):
    return hashlib.sha256(a.tobytes(order="C")).hexdigest()

def main():
    p,s=setup()
    pos,qwords,k,v=load_raw(p)
    records=json.loads((HERE/"deferred.json").read_text())
    earlier=json.loads((HERE/"paid.json").read_text())
    components=json.loads((HERE/"component.json").read_text())
    corrected=(HERE/"deferred.py").read_text()
    measured=(HERE/"deferred-measured.py").read_text()
    assert corrected==measured.replace("order=orderings[t]","order=orderings[t % len(orderings)]")
    checks=[]
    for i in range(2):
        off,m,n,seed=case(p,pos,i)
        obs=records[i]["trials"]
        stops=np.array(obs[0]["deferred"]["stops"])
        q=bf(qwords[i])
        scores=q @ bf(k[:n]).T / math.sqrt(128)
        weights=np.exp(scores-scores.max(axis=1)[:,None])
        marks=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        first=np.searchsorted(-p.GRID,-weights[:,:m]/marks[None,:])
        first=np.where(first<=stops[:,None],first,p.END)
        heavy=(weights[:,:m]>=p.GRID[stops,None])&(first<p.END)
        union=(first<p.END).any(0)
        transcript=dict(first_entry_sha256=sha(first.astype("<u2")),
                        heavy_sha256=sha(heavy),union_sha256=sha(union))
        values=bf(v[:n])
        words=np.empty((4,128),dtype="<f4")
        for h in range(4):
            hot=np.flatnonzero(heavy[h])
            light=np.flatnonzero((first[h]<p.END)&~heavy[h])
            exact=np.r_[np.arange(m,n),hot]
            w=weights[h,exact]
            numerator=w @ values[exact]+p.GRID[stops[h]]*values[light].sum(axis=0)
            denominator=w.sum()+len(light)*p.GRID[stops[h]]
            words[h]=numerator/denominator
        measured_hash=sha(words)
        with np.load(HERE/f"control-{off}.npz") as archive:
            assert np.array_equal(archive["cpu"].view("u4"),words.view("u4"))
            assert np.array_equal(archive["ids"],np.r_[np.flatnonzero(union),np.arange(m,n)])
        matched=0
        for row in [b["sampled"] for b in earlier[i]["timed"]]+[o[k] for o in obs for k in ("eager_trim","deferred")]:
            assert row["word_sha256"]==measured_hash and row["transcript"]==transcript
            assert row["stops"]==stops.tolist()
            assert np.all(np.array(row["bounds"])<=.05)
            matched+=1
        assert components[i]["issued_sha256"]["sampled"]==measured_hash
        assert len({tuple(o["order"]) for o in obs})==6
        for o in obs:
            dm,em=(o[k]["metrics"] for k in ("deferred","eager_trim"))
            assert dm["skipped_by_radius"]+dm["submissions"]==em["submissions"]
            assert dm["submissions"]==4 and em["submissions"]==int(sum(stops+1))
            assert dm["distinct_V_B"]==int((union.sum()+n-m)*256)
            assert o["eager_trim"]["bounds"]==o["deferred"]["bounds"]
            assert o["deferred"]["wall_us"]<o["eager_trim"]["wall_us"] and o["complete"]["wall_us"]<o["deferred"]["wall_us"]
            assert all(Fraction(x)<=Fraction(1,20) for x in o["complete"]["bounds"])
        delta=median((o["deferred"]["wall_us"]-o["eager_trim"]["wall_us"])*.001 for o in obs)
        checks.append(dict(offset=off, raw_sample_rows=int(union.sum()), raw_tail_rows=int(n-m),
            direct_word_sha256=measured_hash, transcript=transcript, complete_mark_sha256=sha(marks.astype("<f8")),
            reproduced_words=512, paid_candidate_outputs_matched=matched, six_balanced_orders=True,
            paired_deferred_minus_eager_ms=delta, empirical_dense_RMS=components[i]["observed_weighted_RMS"]["sampled"]))
    save(HERE/"checks.json",checks)
    names=("bench.py","paid.py","prepare.py","device.py","driver.m","reduce.metal","common.py","driver-sampled.m",
           "deferred-measured.py","deferred.py","control-382.npz","control-383.npz","controls.json","component.json",
           "paid.json","profile.json","deferred.json","checks.json","check_receipts.py")
    save(HERE/"pins.json",dict(checkout="2e303809e9fbe9b1aa55c6bdba654558aacabc8d",fixture=str(RAW),
         fixture_sha256=digest(RAW),guarded_path=str(GUARD),
         upstream_sha256={str(x):digest(x) for x in (GUARD/"gate.py",GUARD/"replay.py",PACKET/"progressive_rows.py",
             PACKET/"row_reader.py",PACKET.parent/"native-buckets/replay.py",ROOT/"scripts/kv_cert_intervals.py",
             PACKET/"progressive-cadence.jsonl")},
         evidence_sha256={name:digest(HERE/name) for name in names}))
    for c in checks:
        print(c["offset"],c["raw_sample_rows"],c["direct_word_sha256"],c["paid_candidate_outputs_matched"],flush=True)

if __name__=="__main__":
    main()

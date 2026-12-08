from common import *

def main():
    p,s = setup()
    positions, query_words, k, v = load_raw(p)
    w = p.Writer(p.load_producer(PACKET / "row_reader.py"))
    cad = {r["offset"]:r for r in map(json.loads,(PACKET/"progressive-cadence.jsonl").read_text().splitlines())}
    rows=[]
    for i in range(2):
        off,m,n,seed = case(p,positions,i)
        q = p.prior.decode(query_words[i])
        t = time.perf_counter()
        publish = w.advance(k,v,m)
        publish_ms = (time.perf_counter()-t)*1000
        t = time.perf_counter()
        result, meta = s.paid_query(w,q,k[m:n],v[:n],s.TapeOracle(m,seed))
        elapsed = (time.perf_counter()-t)*1000
        assert result["stops"] == cad[off]["stops"] and result["transcript"] == cad[off]["transcript"]
        assert result["bill"]["paid_K_B"] == cad[off]["paid_K_B"] and result["bill"]["V_B"] == cad[off]["common_V_B"]
        ids,coeff,final = schedule(p,q,m,n,result,meta)
        arr=dict(ids=ids, coeff=coeff, cpu=meta[5], query_words=query_words[i])
        for h,(hits,hot) in enumerate(final):
            arr["hits"+str(h)],arr["hot"+str(h)] = hits,hot
        np.savez(HERE/f"control-{off}.npz",**arr)
        row = dict(offset=off, pool=m, n=n, unique_read_B=result["bill"], cpu_query_ms=elapsed,
             publication_ms=publish_ms, publication=publish, output_sha256=result["output_sha256"],
             stop=result["stops"], transcript=result["transcript"], anchors=result["anchors"], sample_plus_tail=len(ids),
             issuer_upper=[max(z["ratio_upper"] for z in a[-1]["endpoints"]) for a in result["head_checks"]])
        rows.append(row)
        save(HERE/"controls.json",rows)
        print(off, "reader_ms",round(elapsed,2),"schedule",len(ids),"stop",row["stop"],flush=True)

if __name__=="__main__":
    main()

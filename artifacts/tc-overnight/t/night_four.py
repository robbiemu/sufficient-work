"""Charge two fresh queries and a complete secondary replay of retained candidates."""
import argparse
import json
from pathlib import Path
import resource
from time import perf_counter
import warnings

import four_stream as stream
import night_chunks as chunks
import night_current as current
import night_keep as keep
import night_panel as primary
from night_data import SCRIPTS, prepare, load_model, encode, describe, digest, dump
from night_guard import poll

ADD = ("night_current.py","night_chunks.py","night_keep.py","four_logic.py","four_stream.py","night_four.py")


def read_candidates(rows,panel):
    saved = panel["chunks"]
    assert saved["source"]==chunks.DRIVER and saved["current"]==current.DRIVER
    assert panel["retention"]["kept"] and panel["retention"]["source"]==keep.DRIVER
    assert (chunks.FOLDER/("chunks-"+saved["key"])).is_dir()
    journal = current.Current(rows,panel["first"])
    assert journal.key==saved["key"]
    def missing(_):
        raise RuntimeError("original candidate factor batch is missing")
    segments = []
    for i in range(16):
        name = f"full-{i:02d}"
        assert (journal.root/name).is_file()
        info,path = journal.piece(name,missing)
        assert journal.portions[name]["digest"]==saved["parts"][name]["digest"]
        assert info["sample"]["scored"]==list(range(i*4,i*4+4))
        assert info["rows"]==panel["full"]["rows"][i*4:i*4+4]
        assert info["folded"]==[r[2] for r in panel["head"]["rows"][i*4:i*4+4]]
        segments.append((info,path))
    return segments


def trial(model,rows,panel,pin,code):
    assert panel["run"]["source"]==primary.source()
    bank = rows[:1]+rows[4:]
    assert describe(bank)["token_sha256"]==panel["inputs"]["token_sha256"]
    assert [r[1] for r in bank]==panel["labels"] and len(rows)==68
    book = chunks.Journal(dict(inputs=rows,panel=pin,code=code),"supplement")
    queries = []
    for n in (1,4):
        z,path = book.piece(f"query-{n}",lambda p:stream.question(p,model,rows[:n]))
        assert z["gradient"]["count"]==n
        queries.append((z,path))
    start = perf_counter()
    segments = read_candidates(bank,panel)
    checking = perf_counter()-start
    labels = [r[1] for r in rows[:4]]
    result = stream.replay(model,book,queries,segments,panel,labels)
    record = book.record()
    assert len(record["parts"])==50
    result.update(queries=[z for z,_ in queries],query_labels=labels,verify_candidates_s=checking,
                  journal=record,query_inputs=describe(rows[:4]))
    return result


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    warnings.filterwarnings("error",message="mkldnn_matmul failed.*")
    ap = argparse.ArgumentParser()
    ap.add_argument("--first",type=int,required=True)
    ap.add_argument("--count",type=int,default=1)
    ap.add_argument("--output",type=Path,default=Path("receipt"))
    a = ap.parse_args()
    start = perf_counter()
    through = a.first+a.count
    assert 0<=a.first<through<=26
    assert chunks.FOLDER.resolve()==chunks.FOLDER and not chunks.FOLDER.stat().st_mode & 0o077
    root,data,draws,code,meta = prepare("data/panels.json",SCRIPTS/"draws.json")
    model = load_model(root,meta)
    src = dict(**primary.source(),**{k:digest(SCRIPTS/k) for k in ADD})
    meta.update(first=a.first,through=through,source=src,batch=4,setup_s=perf_counter()-start)
    for i in range(a.first,through):
        poll(force=True)
        task = draws["final"][i]
        out = a.output/f"four-{i:02d}.json"
        assert not out.exists()
        start = perf_counter()
        p = a.output/f"final-{i:02d}.json"
        panel = json.loads(p.read_bytes())
        assert panel["subject"]==task and panel["stage"]=="final" and panel["idx"]==i
        assert all(panel["run"][k]==meta[k] for k in ("revision","checkpoint","panels_sha256","draw_sha256"))
        pin = digest(p)
        rows = encode(data["panels"][task],code,meta["label_ids"])
        elapsed = perf_counter()-start
        result = trial(model,rows,panel,pin,src)
        result.update(subject=task,idx=i,canonical=pin,run=meta,load_and_encode_s=elapsed,
                      peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,wall_s=perf_counter()-start)
        dump(out,result)
        print(out.name,task,round(result["wall_s"],3),result["peak_kib"],digest(out),flush=True)


if __name__=="__main__":
    main()

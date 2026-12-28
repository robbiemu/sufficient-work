"""Development-only size and equality probes, capped to three 4-row batches."""
import argparse
import gc
import json
from pathlib import Path
import tempfile
import warnings

from night_data import prepare,load_model,digest,encode,dump,SCRIPTS
from night_guard import poll
import night_chunks as c


def sizes():
    values = {}
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.split(":")[0] in {"VmSize","VmPeak","VmRSS","VmHWM","RssAnon","RssFile","Threads"}:
            values[line.split(":")[0]] = int(line.split()[1])
    return values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode",choices=["journal","collect","memory"])
    mode = ap.parse_args().mode
    dest = Path("receipt")/("probe-"+mode+".json")
    assert not dest.exists()
    canonical = Path("receipt/development-01.json")
    ref = json.loads(canonical.read_bytes())
    root,data,draws,code,meta = prepare("data/panels.json",SCRIPTS/"draws.json")
    model = load_model(root,meta)
    raw = data["panels"][draws["development"][1]]
    enc = encode(raw[:1]+raw[4:],code,meta["label_ids"])
    meta.update(mode=mode,driver=digest(__file__),chunks=c.DRIVER,source=c.engine.source(),
                ref=digest(canonical),memory={},scores=[],calls=0)
    def note(name):
        mem = sizes()
        meta["memory"][name] = mem
        print(name,mem["VmSize"],mem["VmRSS"],mem["VmPeak"],flush=True)
    def observe(mod,args):
        meta["calls"] += len(args[0])
        note("linear-"+str(meta["calls"]))
    hook = model.get_output_embeddings().register_forward_pre_hook(observe)
    note("ready")
    try:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as folder:
            c.FOLDER = Path(folder)
            book = c.Journal(enc,"full")
            if mode=="memory":
                q,norm,_ = c.engine.query(model,enc,True)
            else:
                q,norm,_ = c.fetch_query(book,model,enc,True)
            assert norm.item() == ref["full"]["query"]["norm2"]
            note("query-end")
            for j in range(3):
                poll()
                group = list(range(4*j,4*j+4))
                if mode=="collect":
                    gc.collect()
                note(f"before-{j}")
                info,_ = book.piece(f"full-{j:02d}",lambda d:c.score_batch(model,enc,True,q,norm,group,d))
                note(f"after-{j}")
                assert info["rows"]==ref["full"]["rows"][4*j:4*j+4]
                meta["scores"].extend(info["rows"])
    except (UserWarning,RuntimeError) as exc:
        msg = str(exc)
        if "mkldnn_matmul failed" not in msg and "not enough memory" not in msg:
            raise
        meta["failed"] = msg.splitlines()[0][:190]
        print(meta["failed"],flush=True)
    finally:
        hook.remove()
    note("end")
    dump(dest,meta)
    if "failed" in meta:
        raise SystemExit(74)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    warnings.filterwarnings("error",message="mkldnn_matmul failed.*")
    main()

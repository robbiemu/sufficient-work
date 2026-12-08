"""Run or resume the frozen winner on complete captures as they become available."""
from argparse import ArgumentParser
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import gzip
import json
import multiprocessing
from pathlib import Path
from time import sleep
import replay


def main():
    cli=ArgumentParser(description=__doc__)
    for name in ("repo","capture","output","freeze"):
        cli.add_argument(name,type=Path)
    cli.add_argument("--jobs",type=int,default=6)
    cli.add_argument("--wait-for-captures",action="store_true")
    args=cli.parse_args()
    repo,capture,output,freeze=(p.resolve() for p in (args.repo,args.capture,args.output,args.freeze))
    plan=json.loads(freeze.read_bytes())
    assert replay.file_hash(Path(replay.__file__))==plan["reader_sha256"]
    assert replay.file_hash(capture/"inputs/manifest.json")==plan["inputs_manifest_sha256"]
    assert all(replay.file_hash(repo/path)==digest for path,digest in plan["dependencies"].items())
    output.mkdir(exist_ok=True,parents=True)
    work=output/"working"
    work.mkdir(exist_ok=True)
    unresolved={x["id"]:x for x in plan["cells"]}
    tasks={}
    completed={}
    policy=plan["policy"]
    geometries={"qwen2":(28,2,6),"smollm3":(36,4,4),"qwen3":(28,8,2)}
    with ProcessPoolExecutor(max_workers=args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        while unresolved or tasks:
            for case in list(unresolved):
                model,workload,context=case.split("-")
                manifest=capture/"raw"/model/f"{workload}-{context}"/"manifest.json"
                if not manifest.exists():
                    continue
                m=json.loads(manifest.read_bytes())
                cell=unresolved.pop(case)
                assert m["id"]==case and m["prefill_sha256_le_u32"]==cell["prefill_sha256_le_u32"]
                assert m["frozen_inputs_sha256"]==plan["inputs_manifest_sha256"]
                assert m["query_positions"]==list(range(cell["initial_query_position"],cell["last_query_position"]+1))
                assert replay.offsets_for(replay.np.asarray(m["query_positions"]))==cell["offsets"]
                layers,groups,share=geometries[model]
                assert (m["layers"],m["kv_heads"],m["query_heads"],m["dim"])==(layers,groups,share*groups,128)
                indices=sorted(map(int,m["operand_sha256_le_u16"]))
                assert indices==list(range(layers))
                completed[case]=0
                for layer in indices:
                    path=output/f"{case}-L{layer:02d}.json.gz"
                    if path.exists():
                        receipt=json.loads(gzip.decompress(path.read_bytes()))
                        assert receipt["source_sha256"]==plan["reader_sha256"] and receipt["arms"]==[policy]
                        assert receipt["manifest_sha256"]==replay.file_hash(manifest)
                        assert receipt["capture_sha256"]==m["layer_file_sha256"][f"layer_{layer:02d}.npz"]
                        assert receipt["offsets"]==cell["offsets"] and receipt["sharing_heads"]==share
                        completed[case]+=1
                    else:
                        f=pool.submit(replay.trial,repo,work,manifest.parent,layer,output,[policy],None)
                        tasks[f]=(case,layer,layers)
                print("READY",case,"layers",layers,"already completed",completed[case],flush=True)
            if tasks:
                done,_=wait(tasks,timeout=6,return_when=FIRST_COMPLETED)
                for f in done:
                    case,layer,layers=tasks.pop(f)
                    f.result()
                    completed[case]+=1
                    if completed[case] in (1,layers) or completed[case]%8==0:
                        print("PROGRESS",case,completed[case],"/",layers,flush=True)
            elif unresolved:
                if not args.wait_for_captures:
                    raise SystemExit(f"Missing completed captures: {sorted(unresolved)}")
                sleep(5)
    print("FINISHED",sum(completed.values()),"layer receipts",flush=True)


if __name__=="__main__":
    main()

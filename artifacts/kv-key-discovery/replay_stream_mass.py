"""Apply the unmodified progressive ordinary-mass reader to the seventh capture."""
import argparse
import json
from pathlib import Path

import numpy as np
import replay_kv_progressive_key_mass as packed
from replay_join import read_operands, sha, stats, write_gzip


def replay(captures, manifest, prompts):
    panel = json.loads(manifest.read_bytes())
    packed.test()
    rows = []
    for p in panel["prompts"]:
        if prompts and p["id"] not in prompts:
            continue
        for file, digest in p["layer_file_sha256"].items():
            layer = int(Path(file).stem.rsplit("_", 1)[1])
            qq, kk, _ = read_operands(captures, p, file, digest)
            for g in range(2):
                cache = packed.Cache()
                for j in panel["primary_offsets"]:
                    pos = p["query_positions"][j]
                    cache.append(kk[cache.n:pos, g])
                    q = np.ascontiguousarray(packed.decode(qq[j, g*6:g*6+6]).T)
                    mask, cert, row = packed.online(cache, kk[pos,g], q, one_in=40)
                    raw = [i for i, entry in enumerate(cache.entries) if entry & 65535 == 65535]
                    row.update(packed.audit(kk[:pos+1,g],q,mask,cert,one_in=40,raw_pages=raw))
                    # Historical cache plus the local query-position key, as in the sampled reader.
                    row["read_bytes_including_current"] = row["read_bytes"] + 256
                    row["packed_bytes_including_current"] = row["exact_bytes"] + 256
                    row.update(prompt=p["id"],workload=p["workload"],layer=layer,group=g,
                               offset=j,position=pos,n=pos+1)
                    rows.append(row)
            print(p["id"],layer,flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("captures","manifest","output"):
        ap.add_argument(key,type=Path)
    ap.add_argument("--prompt",nargs="+")
    a=ap.parse_args()
    rows=replay(a.captures,a.manifest,a.prompt)
    summary={}
    for work in sorted({r["workload"] for r in rows}):
        panel=[r for r in rows if r["workload"]==work]
        summary[work]=dict(
            calls=len(panel), complete=sum(r["omitted_rows"]==0 for r in panel),
            dense_ratio=stats(r["read_bytes_including_current"]/(256*r["n"]) for r in panel),
            packed_ratio=stats(r["read_bytes_including_current"]/r["packed_bytes_including_current"] for r in panel),
            full_packed_ratio=stats(r["packed_bytes_including_current"]/(256*r["n"]) for r in panel),
            bound=stats(r["max_bound"] for r in panel), truth=stats(r["max_observed"] for r in panel),
        )
    write_gzip(a.output,dict(denominator=40,sha256=dict(manifest=sha(a.manifest),
        source=sha(Path(__file__)),reader=sha(Path(packed.__file__)),dictionary=sha(packed.DICTFILE)),
        numpy=np.__version__,summary=summary,rows=rows))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    main()

"""Grant every earlier head partition and exact current within-band maxima."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from bucket_frontier import (KEY_BYTES, SIGNED_METHOD, decode, digest, grouped_extreme,
                             index_groups, labels_for, probability, rank, read_json)


def run(repo, captures):
    area = repo/"artifacts"
    manifest_file = area/"rekv-engineering/panel/pins/manifest.json"
    signed_file = area/"kv-key-discovery/signed-panel.json.gz"
    stops_file = area/"kv-bridge/stops_first_entry.json.gz"
    signed = read_json(signed_file)
    stops = read_json(stops_file)
    assert digest(manifest_file) == stops["manifest_sha256"] == signed["sha256"]["manifest"]
    archive = read_json(manifest_file)
    signed, stops = index_groups(signed["rows"]), index_groups(stops["rows"])
    result = []
    for case in archive["prompts"]:
        for name, pinned in case["layer_file_sha256"].items():
            file = captures / case["id"] / name
            assert digest(file) == pinned
            layer = int(Path(name).stem[6:])
            with np.load(file) as capture:
                arrays = decode(capture["q"]), decode(capture["k"])
                positions = capture["query_positions"].tolist()
                assert positions == case["query_positions"]
            queries, keys = arrays
            for group in range(2):
                local_q = queries[:,group*6:group*6+6]
                local_k = keys[:,group]
                score_fields = local_q @ local_k.T / math.sqrt(local_k.shape[1])
                partition_cache = {}
                for offset in archive["primary_offsets"][1:]:
                    identity = case["id"], layer, group, positions[offset]
                    control = signed[identity]
                    frozen = stops[identity]["methods"]["first_entry"]
                    n, pool = control["n"], control["pool"]
                    assert n == positions[offset] + 1 and frozen["levels"] == control["levels"]
                    query_scores = score_fields[offset]
                    log_tau = query_scores[:,:n].max(axis=1) - math.log(2)*np.array(frozen["levels"])/4
                    best = np.full((6,pool),np.inf)
                    for h in range(6):
                        for old in range(offset):
                            key = (pool, h, old)
                            if key not in partition_cache:
                                codes, bins = labels_for(score_fields[old,h,:pool],.5)
                                partition_cache[key] = (len(codes),bins.astype(np.int32))
                            size, bins = partition_cache[key]
                            bound = grouped_extreme(query_scores[h,:pool],bins,size,np.maximum,-np.inf)
                            np.minimum(best[h], bound[bins], out=best[h])
                    assert np.all(best >= query_scores[:,:pool])
                    chance = probability(best-log_tau[:,None])
                    ideal = chance.max(axis=0)
                    charged = np.where(ideal >= .5,1.,ideal)
                    signed_B = control["methods"][SIGNED_METHOD]["paid_key_bytes"]
                    result.append(dict(prompt=case["id"],workload=case["workload"],layer=layer,group=group,
                                       offset=offset,n=n,pool=pool,archive_signed_B=signed_B,
                                       free_union_probable_B=KEY_BYTES*(n-pool+float(ideal.sum())),
                                       free_union_overlay_B=KEY_BYTES*(n-pool+float(charged.sum()))))
    return result, {p.name:digest(p) for p in (manifest_file,signed_file,stops_file)}


def summarize(rows):
    cells = defaultdict(list)
    for row in rows:
        cells["all"].append(row)
        cells[f'{row["workload"]}/{row["layer"]}'].append(row)
    result = {}
    for cell, values in cells.items():
        record = {}
        for cost in ("free_union_probable_B","free_union_overlay_B"):
            margins = [(r["archive_signed_B"]-r[cost])/r["pool"] for r in values]
            record[cost] = dict(wins=sum(x>0 for x in margins), calls=len(values),
                                margin_p05_B_per_pool=rank(margins,5),
                                BF16_key_fraction_p95=rank([r[cost]/(KEY_BYTES*r["n"]) for r in values],95))
        result[cell] = record
    return result


def main():
    cli = ArgumentParser(description=__doc__)
    for name in ("repo","captures","output"):
        cli.add_argument(name,type=Path)
    args=cli.parse_args()
    rows,pins = run(args.repo,args.captures)
    report = dict(calls=rows, input_sha256=pins, source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  summary=summarize(rows))
    args.output.write_text(json.dumps(report,sort_keys=True,separators=(",",":"))+"\n")
    print(json.dumps(report["summary"],indent=2))


if __name__ == "__main__":
    main()

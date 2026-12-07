"""Check all epoch masks and exact post-prefill append sets from literal native operands."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


def main(args):
    sys.path.insert(0, str(args.packet))
    from screen import input_case, setup
    _, growth = setup(args.repo)
    result = {}
    for label in ("pg", "ruler", "archive"):
        published = json.loads((args.packet / f"screen-{label}.json").read_text())
        job = input_case(args.repo, args.inputs, args.archives, published["case"], growth)
        tokens, pre, post, values, schedule, prefill, q, hashes = job
        assert hashes == published["source_sha256"]
        for width in (16384, 4096):
            reported = published["cases"][str(width)]
            checkpoints = {row["visible"]: row for row in reported["seals"]}
            runs = {row["visible"]: row for row in reported["epochs"]}
            dictionary = {}
            store = growth.Store(width)
            largest = np.zeros(64)
            earlier_mask = set()
            spills = current_spills = 0
            seals = []
            phase_counts = dict(prefill=0, decode=0)
            for start, end, phase in schedule:
                for i in range(start, end):
                    refs = store.append(int(tokens[i]),pre[i],post[i],values[i])
                    if refs is None:
                        continue
                    n = i+1
                    pool = (n-64)//128*128
                    begin = pool-128
                    count_before = len(dictionary)
                    new_rows = []
                    new_ids = []
                    epoch_digest = sha256()
                    for pos, actual in enumerate(refs, begin):
                        key = pre[pos].tobytes()
                        val = values[pos].tobytes()
                        identity = (int(tokens[pos]), key, val)
                        if identity not in dictionary and len(dictionary) < width//2:
                            assigned = len(dictionary)
                            dictionary[identity] = assigned
                            new_rows.append(pos)
                            new_ids.append(assigned)
                            raw = key + val
                            assert store.bank[assigned*1024:(assigned+1)*1024] == raw
                            epoch_digest.update(raw)
                            vec = (pre[pos,1].astype("u4") << 16).view("f4").astype("f8")
                            largest = np.maximum(largest, vec[:64]**2 + vec[64:]**2)
                        assert actual == dictionary.get(identity, 65535)
                        spills += int(actual == 65535)
                    c = checkpoints[n]
                    expected_mask = set(np.argsort(-largest, kind="stable")[:24].tolist())
                    assert c["new"] == len(new_rows) and c["pool"] == pool
                    assert c["classes"] == len(dictionary) and c["phase"] == phase
                    assert set(c["mask"]) == expected_mask
                    assert set(c["changed"]) == (expected_mask ^ earlier_mask if earlier_mask else set())
                    assert c["new_spill"] == spills-current_spills
                    phase_counts[phase] += int(bool(c["changed"]))
                    if phase == "decode":
                        assert runs[n]["new"] == len(new_rows) and runs[n]["spill"] == spills
                        assert new_ids == list(range(count_before, len(dictionary)))
                        seals.append(dict(visible=n, positions=new_rows, class_ids=new_ids,
                                          from_decode=sum(p >= prefill for p in new_rows),
                                          bank_sha256=epoch_digest.hexdigest()))
                    earlier_mask = expected_mask
                    current_spills = spills
                store.publish()
            result[f"{label}-{width}"] = dict(
                final_classes=len(dictionary), spills=spills, mask_changes=phase_counts, decode_seals=seals)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "packet", "inputs", "archives"):
        cli.add_argument(name, type=Path)
    main(cli.parse_args())

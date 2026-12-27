"""Verify the in-session memory amendment on the interrupted 7B capture."""
from hashlib import sha256
import json
from pathlib import Path

from cohort import key


def digest(data):
    return sha256(data).hexdigest()


def fingerprint(obj):
    return digest(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode())


def check(partial, full, small, legacy):
    state = partial["state"]
    assert partial["sha256"] == fingerprint(state)
    record = json.loads(full)
    assert record["model"] == "qwen7" and record["cohort"] == "prior" and record["attempt"] == 3
    assert len(record["banks"]) == 112 and record["prior_stream_receipt"] == digest(small)
    assert state["done"] == 27
    expected = {key(i,g) for g in ("qkv","o","gate_up","down") for i in range(27)}
    assert set(state["banks"]) == expected
    assert all(record["banks"][k] == state["banks"][k] for k in expected)
    current, earlier = json.loads(small), json.loads(legacy)
    assert current["banks"] == earlier["banks"] and len(current["banks"]) == 96
    assert current["verified_prior_banks"] == earlier["verified_prior_banks"] == 96
    assert record["scripts"] == current["scripts"]
    # Recover the interrupted job's identity using its original 0.5B check.
    prior = {k: record[k] for k in ("model","cohort","torch","transformers","numpy",
             "hf_source","checkpoint_pins","revision","inputs","forward_dtypes","stored_dtypes")}
    prior.update(attempt=2, scripts=earlier["scripts"], prior_stream_receipt=digest(legacy))
    assert state["job"] == fingerprint(prior)
    return dict(verified=len(expected), previous=partial, complete=digest(full),
                validation=digest(small), former_validation=digest(legacy))


def main():
    from night_guard import poll
    from stream_capture import write_json
    poll(force=True)
    partial = json.loads(Path("inputs/.qwen7-prior-2.stream/progress.json").read_bytes())
    result = check(partial, *(Path("receipts", name+".json").read_bytes()
                              for name in ("qwen7-prior-3","qwen-prior-93","qwen-prior-92")))
    poll(force=True)
    write_json(Path("receipts/overlap.json"), result)
    print("reproduced", result["verified"], "of 108 prior banks")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

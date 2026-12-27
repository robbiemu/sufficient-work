"""Gate the separate 16 GiB comparison. The original overlap stays a failure."""
from pathlib import Path
import json

from cohort import PAIRS, key
from overlap import digest, fingerprint


def check(root):
    pins = {}

    def get(name):
        raw = (root/(name+".json")).read_bytes()
        pins[name] = digest(raw)
        return json.loads(raw)

    legacy = get("qwen-prior-92")
    small = get("qwen-prior-93")
    fixed = get("qwen-prior-94")
    original = get("qwen-prior-1")
    for record in (legacy, small, fixed):
        assert record["verified_prior_banks"] == len(record["banks"]) == 96
        assert record["banks"] == original["banks"] and record["file"] == original["file"]
    assert small["scripts"] == fixed["scripts"]
    old = get("qwen7-prior-3")
    change = get("differences23")
    prev = change["previous"]
    state = prev["state"]
    assert prev["sha256"] == fingerprint(state)
    assert change["receipt"] == pins["qwen7-prior-3"]
    before = {k: old[k] for k in ("model","cohort","torch","transformers","numpy",
              "hf_source","checkpoint_pins","revision","inputs","forward_dtypes","stored_dtypes")}
    before.update(attempt=2, scripts=legacy["scripts"], prior_stream_receipt=pins["qwen-prior-92"])
    assert state["done"] == 27 and fingerprint(before) == state["job"]
    groups = ("qkv","o","gate_up","down")
    expected = {key(i,g) for i in range(27) for g in groups}
    assert expected == set(state["banks"]) == set(change["rows"])
    changed = {k for k in expected if state["banks"][k] != old["banks"][k]}
    assert changed == {k for k,v in change["rows"].items() if v["different"]}
    assert len(changed) == 107 and expected-changed == {key(0,"qkv")}
    for attempt in (4,6,7):
        diag = get(f"differences{attempt}3")
        assert diag["receipt"] == pins["qwen7-prior-3"]
        partial = diag["previous"]
        assert partial["sha256"] == fingerprint(partial["state"])
        target = state if attempt == 7 else old
        assert partial["state"]["banks"] == {key(0,g): target["banks"][key(0,g)] for g in groups}
        if attempt != 4:
            info = get(f"diagnostic-{attempt}")
            assert info["gib"] == (8 if attempt == 7 else 16) and info["cpu"] == 6
            assert info["omp"] == info["interop"] == 1 and info["precision"] == "highest"
    admitted = {}
    fields = ("model","cohort","torch","numpy","transformers","hf_source","scripts","inputs",
              "checkpoint_pins","revision","forward_dtypes","stored_dtypes","banks","file","bytes",
              "unique_bytes")
    for split in PAIRS:
        source = get(f"qwen-{split}-1")
        a, b = (get(f"qwen7-{split}-{j}") for j in (8,9))
        assert a["model"] == "qwen7" and a["cohort"] == split and (a["attempt"],b["attempt"]) == (8,9)
        assert a["scripts"] == fixed["scripts"] and a["inputs"] == source["inputs"]
        assert source["checkpoint_pins"]["tokenizer.json"] == a["checkpoint_pins"]["tokenizer.json"]
        assert a["unique_bytes"] == 106430464 and len(a["banks"]) == 112
        assert set(a["banks"]) == {key(i,g) for g in groups for i in range(28)}
        for row in [a,b] + ([old] if split == "prior" else []):
            assert row["prior_stream_receipt"] in {pins["qwen-prior-93"],pins["qwen-prior-94"]}
            assert all(row[k] == a[k] for k in fields)
        admitted[split] = pins[f"qwen7-{split}-8"]
    return dict(captures=admitted, records=pins, verified=224, original_matched=1,
                original_mismatched=107, admitted_attempt=8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from night_guard import poll
    from stream_capture import write_json
    poll(force=True)
    root = Path("receipts")
    admission = check(root)
    admission.update(sources={name:digest((Path("scripts")/name).read_bytes())
                              for name in ("admission.py","overlap.py","fixed-inputs.md","diagnose.py",
                                           "compare_stream.py","stream_capture.py","one_cpu16.sh")})
    poll(force=True)
    write_json(root/"admission.json",admission)
    print("original 1/108, pinned 224/224, all 112 prior also agree with attempt 3")

"""Replay actual SDPA operands and causal masking independently of the rotary/v_proj producer."""
from collections import Counter
import argparse
from importlib.metadata import version
from pathlib import Path
import platform

import numpy as np
import torch
from torch.nn import functional as F
from transformers import AutoTokenizer, AutoModelForCausalLM
from transformers.integrations import sdpa_attention
from transformers.models.qwen3 import modeling_qwen3

from sources import CAP, D, HERE, LAYERS, OLD, POSITIONS, REV, ROWS, arrays, file_hash, manifest, read, sha, write


def require_words(tensor, archived):
    assert tensor.dtype == torch.bfloat16 and tensor.device.type == "cpu"
    words = tensor.contiguous().view(torch.uint16).numpy()
    assert words.dtype.str == "<u2" and np.array_equal(words, archived)
    return sha(words.tobytes())


def corpus(tokenizer, data):
    files = [f"Lib/{p}" for p in ("ast.py", "asyncio/base_events.py")]
    raw = b"".join(f"# Source: CPython v3.12.0/{f}\n\n".encode() +
                   (OLD / "sources" / f).read_bytes() + b"\n\n" for f in files)
    assert raw == (OLD / "cpython-v3.12.0.txt").read_bytes() and len(raw) == 140294
    assert sha(raw) == data["text_sha256"] and file_hash(OLD / "text-sources.json") == data["text_sources_sha256"]
    ids = tokenizer.encode(raw.decode(), add_special_tokens=False, verbose=False)
    used = np.asarray(ids[:ROWS], dtype="<u4")
    saved = np.load(CAP / "input-ids.npy",allow_pickle=False)
    old_ids = np.load(OLD / "input-ids.npy",allow_pickle=False)
    assert file_hash(CAP / "input-ids.npy") == data["input_ids_sha256"]
    assert old_ids.dtype == saved.dtype == used.dtype and old_ids.shape == (16386,)
    assert np.array_equal(used,saved) and np.array_equal(used[:16386],old_ids)
    assert not set(used.tolist()).intersection(tokenizer.all_special_ids)
    consumed = tokenizer.decode(ids[:ROWS], clean_up_tokenization_spaces=False).encode()
    assert raw.startswith(consumed)
    return used, {"composed_text_B": len(raw), "text_sha256":sha(raw), "total_tokenization":len(ids),
                  "used":len(used), "decoded_prefix_B":len(consumed),"decoded_prefix_sha256":sha(consumed),
                  "overlap_verified_token_ids":len(old_ids), "input_ids_sha256":data["input_ids_sha256"]}


def run(snapshot, digest):
    data = manifest(digest)
    assert snapshot.name == REV
    files = {p.name:file_hash(p) for p in snapshot.iterdir() if p.is_file()}
    assert files == data["model_files"] and len(files) == 9
    assert file_hash(modeling_qwen3.__file__) == data["rotary_source_sha256"]
    assert platform.python_version() == data["python"] and platform.platform() == data["platform"]
    assert torch.backends.cpu.get_cpu_capability() == data["torch_cpu_capability"]
    assert {k:version(k) for k in data["versions"]} == data["versions"]
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    assert torch.get_num_threads() == data["threads"] == 4 and torch.get_num_interop_threads() == 1
    tok = AutoTokenizer.from_pretrained(snapshot,local_files_only=True,trust_remote_code=False)
    assert tok.is_fast
    ids, source = corpus(tok,data)
    old_data = read(OLD/"manifest.json")
    archive = {i:arrays(data,i) for i in LAYERS}
    original_prefixes = []
    for layer in LAYERS:
        before = arrays(old_data,layer,old=True)
        current = archive[layer]
        for j,pos in enumerate(POSITIONS[:4]):
            line = {"layer":layer,"position":pos}
            for key in ("query_words","key_words","value_words"):
                a = before[key][j] if key=="query_words" else before[key][:pos+1]
                b = current[key][j] if key=="query_words" else current[key][:pos+1]
                assert np.array_equal(a,b)
                line[key] = {"words":a.size,"word_sha256":sha(a.tobytes())}
            original_prefixes.append(line)
    model = AutoModelForCausalLM.from_pretrained(snapshot,torch_dtype=torch.bfloat16,
        attn_implementation="sdpa",local_files_only=True,trust_remote_code=False).eval()
    assert all(p.dtype == torch.bfloat16 and p.device.type == "cpu" for p in model.parameters())
    assert all(not m.training for m in model.modules()) and model.config._attn_implementation == "sdpa"
    assert (model.config.num_attention_heads,model.config.num_key_value_heads,model.config.head_dim) == (16,8,D)
    blocks = model.model.layers
    assert len(blocks) == 28
    # The two short singletons split the otherwise 1,024-token prefill; then all 16 long calls are singletons.
    ends = [1024,2048,3072,4096,4097,4098,*range(5122,16384,1024),16384,*range(16385,16401)]
    assert [(e,e-s) for s,e in zip([0]+ends,ends)] == [(c["position_after"],c["step_length"]) for c in data["steps"]]
    selected = []
    steps = []
    kinds = Counter()
    active = None
    def enter(module,args):
        nonlocal active
        assert active is None and module.layer_idx == len(calls)
        active = module.layer_idx
    original = F.scaled_dot_product_attention
    def wrapper(q,k,v,**opts):
        nonlocal active
        assert active is not None
        assert q.shape == (1,16,end-start,D) and k.shape == v.shape == (1,16,end,D)
        assert all(t.device.type == "cpu" and t.dtype == torch.bfloat16 for t in (q,k,v))
        assert opts["scale"] == D**-0.5 and opts["dropout_p"] == 0
        mask,causal = opts["attn_mask"],opts["is_causal"]
        if start == 0:
            assert causal and mask is None
            mode = "initial_causal_flag"
        elif end-start == 1:
            assert not causal and mask is None
            mode = "single_query_has_only_causal_keys"
        else:
            assert not causal and mask.dtype == torch.bfloat16 and mask.shape==(1,1,end-start,end)
            assert torch.equal(mask[0,0],reference)
            mode = "full_bf16_additive_mask"
        kinds[mode] += 1
        if start in POSITIONS and active in LAYERS:
            arr = archive[active]
            assert end == start+1
            # A wordwise equality test distinguishes +0 and -0.
            assert torch.equal(k[0,0].contiguous().view(torch.uint16),k[0,1].contiguous().view(torch.uint16))
            assert torch.equal(v[0,0].contiguous().view(torch.uint16),v[0,1].contiguous().view(torch.uint16))
            attn[active] = {"layer":active,"position":start,"rows":end,
                "query_heads_sha256":[require_words(q[0,h,0],arr["query_words"][POSITIONS.index(start),h]) for h in (0,1)],
                "key_prefix_sha256":require_words(k[0,0],arr["key_words"][:end]),
                "value_prefix_sha256":require_words(v[0,0],arr["value_words"][:end])}
        calls.append(active)
        active = None
        return original(q,k,v,**opts)
    hooks = [b.self_attn.register_forward_pre_hook(enter) for b in blocks]
    F.scaled_dot_product_attention = wrapper
    past = None
    start = 0
    try:
        with torch.inference_mode():
            for end in ends:
                calls,attn = [],{}
                if start and end-start>1:
                    rows = torch.arange(start,end)[:,None]
                    cols = torch.arange(end)[None,:]
                    reference = torch.zeros((end-start,end),dtype=torch.bfloat16)
                    reference.masked_fill_(cols>rows,torch.finfo(torch.bfloat16).min)
                tokens = torch.tensor(ids[start:end],dtype=torch.long)[None,:]
                result = model.model(input_ids=tokens,past_key_values=past,use_cache=True,return_dict=True)
                past = result.past_key_values
                assert active is None and calls == list(range(28)) and past.get_seq_length() == end
                if start in POSITIONS:
                    assert sorted(attn) == list(LAYERS)
                    for layer in LAYERS:
                        k,v = past[layer]
                        assert k.shape == v.shape == (1,8,end,D)
                        item = attn[layer]
                        a = archive[layer]
                        assert require_words(k[0,0],a["key_words"][:end]) == item["key_prefix_sha256"]
                        assert require_words(v[0,0],a["value_words"][:end]) == item["value_prefix_sha256"]
                        selected.append(item)
                steps.append({"start":start,"end":end,"layers":len(calls),"registered_singleton":start in POSITIONS})
                print(f"SDPA checked through row {end}",flush=True)
                start = end
                del result
    finally:
        F.scaled_dot_product_attention = original
        for h in hooks:
            h.remove()
    assert len(selected) == 54 and sum(kinds.values()) == len(ends)*28 == 952
    assert kinds == {"initial_causal_flag":28,"single_query_has_only_causal_keys":504,"full_bf16_additive_mask":420}
    return {"manifest_sha256":digest,"revision":REV,"snapshot_files":files,"input":source,
            "versions":data["versions"],"tokenizers_version":version("tokenizers"),
            "platform":data["platform"],"python":data["python"],"cpu":data["torch_cpu_capability"],
            "modeling_file_sha256":file_hash(modeling_qwen3.__file__),"sdpa_adapter_sha256":file_hash(sdpa_attention.__file__),
            "original_prefixes":original_prefixes,"steps":steps,"SDPA_calls_by_mask":dict(kinds),
            "total_SDPA_calls":sum(kinds.values()),"reproduced_query_vectors":108,"reproduced_K_V_prefix_pairs":54,
            "at_SDPA_and_returned_cache":selected}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot",type=Path)
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path,default=HERE/"native.json")
    a=p.parse_args()
    write(a.output,run(a.snapshot,a.manifest_sha256))

"""Verify every downloaded public checkpoint object against the pinned Hugging Face Git tree."""
import argparse
from hashlib import file_digest, sha1, sha256
import json
from pathlib import Path

MODELS = {"qwen2": ("Qwen/Qwen2.5-1.5B-Instruct","989aa7980e4cf806f80c7fef2b1adb7bc71aa306"),
          "qwen3": ("Qwen/Qwen3-0.6B","c1899de289a04d12100db370d81485cdf75e47ca"),
          "smollm3": ("HuggingFaceTB/SmolLM3-3B","a07cc9a04f16550a088caea529712d1d335b0ac1")}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    args=ap.parse_args()
    for key,(model,revision) in MODELS.items():
        folder=args.root/"models"/key
        records={r["path"]:r for r in json.loads((folder/"upstream-files.json").read_text())}
        expected={"config.json","generation_config.json","tokenizer.json","tokenizer_config.json"}
        expected.update(name for name in records if name.endswith((".safetensors",".safetensors.index.json")))
        selected=[folder/name for name in sorted(expected)]
        digests={}
        for p in selected:
            with p.open("rb") as stream:
                actual=file_digest(stream,"sha256").hexdigest()
            rec=records[p.name]
            assert p.stat().st_size==rec["size"],p
            if "lfs" in rec:
                assert rec["lfs"]["oid"]==actual,p
            else:
                data=p.read_bytes()
                assert sha1(f"blob {len(data)}\0".encode()+data).hexdigest()==rec["oid"],p
            digests[p.name]=actual
        config=json.loads((folder/"config.json").read_text())
        dtype=config.get("torch_dtype")
        assert dtype=="bfloat16" and config.get("use_sliding_window") is False
        assert any(k.endswith(".safetensors") for k in digests)
        result=dict(model=model,revision=revision,checkpoint_sha256=digests,
                    upstream_url=f"https://huggingface.co/{model}/tree/{revision}",
                    query_heads=config["num_attention_heads"],kv_heads=config["num_key_value_heads"],
                    dim=config.get("head_dim",config["hidden_size"]//config["num_attention_heads"]),
                    layers=config["num_hidden_layers"],config_max_position_embeddings=config["max_position_embeddings"],
                    generation_stop_token_ids=json.loads((folder/"generation_config.json").read_text())["eos_token_id"])
        data=(json.dumps(result,indent=2,sort_keys=True)+"\n").encode()
        target=folder/"pinned.json"
        assert not target.exists() or target.read_bytes()==data
        target.write_bytes(data)
        print(key,sha256(data).hexdigest(),flush=True)

if __name__=="__main__":
    main()


"""Prepare the three-model held-out panel from the original public PG-19/RULER sources."""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import tokenizers
from tokenizers import Tokenizer
import yaml


CONTEXTS = (16384, 32768, 65536)
BOOKS = (45313, 55871, 37702)
SEEDS = (191, 192, 193)
MODELS = ("qwen2", "smollm3", "qwen3")
STEPS = 384
SLACK = 64

def sha(data):
    return hashlib.sha256(data).hexdigest()

def freeze_json(path, obj):
    data = (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode()
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f"Existing frozen input differs: {path}")
    path.write_bytes(data)


def ruler(args, nominal, seed, original):
    source = args.assets / f"RULER-{original.RULER_REVISION}"
    essays = args.assets / f"needle-in-a-haystack-{original.ESSAY_REVISION}" / "needlehaystack/PaulGrahamEssays"
    punkt = args.assets / "nltk_data"
    work = args.root / "ruler-generator"
    words = original.build_ruler_inputs(source, essays, punkt, work)
    sys.path.insert(0, str(work / "scripts/data/synthetic"))
    from constants import TASKS
    task = yaml.safe_load((work / "scripts/synthetic.yaml").read_text())[original.RULER_TASK]
    spec = TASKS[task["task"]]
    output = args.root / "inputs" / f"ruler-seed-{seed}"
    output.mkdir(exist_ok=True)
    # Generate one common English source per context. All checkpoints tokenize this same
    # upstream text independently, then take exactly p0 tokens without special tokens.
    source_limit = (nominal * 9) // 8
    command = [sys.executable, str(work / "scripts/data/synthetic/niah.py"),
               "--tokenizer_path", str(args.root / "models/qwen2"), "--tokenizer_type", "hf",
               "--max_seq_length", str(source_limit), "--tokens_to_generate", str(spec["tokens_to_generate"]),
               "--num_samples", "1", "--template", spec["template"] + spec["answer_prefix"],
               "--save_name", original.RULER_TASK, "--subset", "test",
               "--random_seed", str(seed), "--save_dir", str(output)]
    for key,value in task["args"].items():
        command.extend(("--" + key, str(value)))
    generated = output / original.RULER_TASK / "test.jsonl"
    log = output / "generation.log"
    if not generated.exists():
        with log.open("w") as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True,
                           env={**os.environ, "NLTK_DATA": str(punkt), "HF_HUB_OFFLINE":"1"})
    text_log = log.read_text()
    tested = [int(n) for n in re.findall(r"Testing haystack size: (\d+)", text_log)]
    assert tested and max(tested) < words, (max(tested), words)
    raw = generated.read_bytes()
    row, = [json.loads(line) for line in raw.splitlines()]
    text = row["input"] + row["answer_prefix"]
    return text, dict(generator_seed=seed, generator_revision=original.RULER_REVISION,
                      generator_task=original.RULER_TASK, generator_files=original.RULER_FILES,
                      essay_revision=original.ESSAY_REVISION, essay_prefix_sha256=original.ESSAY_PREFIX_SHA256,
                      essay_prefix_words=words, max_tested_haystack_words=max(tested),
                      generator_source_limit=source_limit, generator_jsonl_sha256=sha(raw),
                      generator_tokenizer="Qwen/Qwen2.5-1.5B-Instruct",
                      generator_source_tokens=row["length"]-spec["tokens_to_generate"],
                      source_utf8_sha256=sha(text.encode()),
                      source_url="https://github.com/NVIDIA/RULER/tree/"+original.RULER_REVISION)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root",type=Path)
    ap.add_argument("repo",type=Path)
    ap.add_argument("assets",type=Path)
    ap.add_argument("--workload",choices=("pg19","ruler","all"),default="all")
    args=ap.parse_args()
    sys.path.insert(0,str(args.repo/"scripts"))
    import prepare_kv_decoder_prompts as original
    listing={item["name"]:item for item in json.loads((args.root/"pg19_index.json").read_text())["items"]}
    encoders={model:Tokenizer.from_file(str(args.root/"models"/model/"tokenizer.json")) for model in MODELS}
    output = args.root/"inputs"
    for nominal,book,seed in zip(CONTEXTS,BOOKS,SEEDS):
        for workload in ("pg19","ruler"):
            if args.workload not in ("all",workload):
                continue
            if workload=="pg19":
                obj=listing[f"test/{book}.txt"]
                raw=(output/f"{book}.txt").read_bytes()
                md5=base64.b64encode(hashlib.md5(raw,usedforsecurity=False).digest()).decode()
                assert md5==obj["md5Hash"] and len(raw)==int(obj["size"])
                text=raw.decode()
                source=dict(book_id=book,source_utf8_sha256=sha(raw),source_md5_base64=md5,
                            source_url=original.PG19_BUCKET+obj["name"]+"?generation="+obj["generation"])
            else:
                text, source=ruler(args,nominal,seed,original)
            for model,encoder in encoders.items():
                ids=np.asarray(encoder.encode(text,add_special_tokens=False).ids,dtype="<u4")
                n=nominal-STEPS-SLACK
                assert len(ids)>=n,(model,nominal,len(ids))
                ctx=output/model/f"{workload}-{nominal}"
                ctx.mkdir(parents=True,exist_ok=True)
                tokens=ctx/"prefill.npy"
                if tokens.exists():
                    assert np.array_equal(np.load(tokens,allow_pickle=False),ids[:n])
                else:
                    np.save(tokens,ids[:n],allow_pickle=False)
                spec=dict(id=f"{model}-{workload}-{nominal}",workload=workload,model_key=model,nominal_context=nominal,
                          prefill_length=n,requested_generated=STEPS,final_visible=n+STEPS,
                          tokenizers=tokenizers.__version__,source_length=len(ids),
                          prefill_sha256_le_u32=sha(ids[:n].tobytes()),prefill_npy_sha256=sha(tokens.read_bytes()),
                          source_ids_sha256_le_u32=sha(ids.tobytes()),
                          tokenizer_json_sha256=sha((args.root/"models"/model/"tokenizer.json").read_bytes()),
                          tokenization="First p0 token IDs of shared full text, no BOS, EOS, chat template, padding or truncation by tokenizer.",
                          **source)
                freeze_json(ctx/"input.json",spec)
                print(spec["id"],n,spec["prefill_sha256_le_u32"],flush=True)
    inputs=sorted(output.glob("*/*/input.json"))
    if len(inputs)==len(CONTEXTS)*len(MODELS)*2:
        freeze_json(output/"manifest.json",dict(cases=[json.loads(p.read_text()) for p in inputs],
                   slug_order=list(MODELS),contexts=list(CONTEXTS),books=list(BOOKS),ruler_seeds=list(SEEDS),
                   decode="Unmodified greedy argmax, 384 consecutive consumed predictions; first generation stop token and number of strictly preceding positions reported for each history.",
                   generator_script_sha256=sha(Path(__file__).read_bytes())))
        print("Input manifest",sha((output/"manifest.json").read_bytes()),flush=True)

if __name__=="__main__":
    main()


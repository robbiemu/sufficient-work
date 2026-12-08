#!/usr/bin/env python3
"""Construct the preregistered disjoint SmolLM3 PG-19 prefill."""
import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
from tokenizers import Tokenizer


SOURCE = "37702"
SOURCE_START = 100_000
CASE = "pg19-65536-later"
SECTION = 65088
MODEL = "smollm3"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("freeze",type=Path)
    args=parser.parse_args()
    previous = args.previous.resolve()
    original = json.loads((previous/"inputs"/MODEL/"pg19-65536"/"input.json").read_bytes())
    model = previous/"models"/MODEL
    tokenizer = model/"tokenizer.json"
    assert sha(tokenizer.read_bytes())==original["tokenizer_json_sha256"]
    text=(previous/"inputs"/f"{SOURCE}.txt").read_bytes()
    assert sha(text)==original["source_utf8_sha256"] and original["book_id"]==int(SOURCE)
    ids=np.asarray(Tokenizer.from_file(str(tokenizer)).encode(
        text.decode("utf-8"),add_special_tokens=False).ids,dtype="<u4")
    assert len(ids)==original["source_length"] and sha(ids.tobytes())==original["source_ids_sha256_le_u32"]
    assert sha(ids[:SECTION].tobytes())==original["prefill_sha256_le_u32"]
    prefill=ids[SOURCE_START:SOURCE_START+SECTION]
    assert SOURCE_START>SECTION and len(prefill)==SECTION
    output = args.output.resolve()
    inputs=output/"inputs"/MODEL/CASE
    inputs.mkdir(parents=True)
    (output/"models").mkdir()
    os.symlink(model,output/"models"/MODEL,target_is_directory=True)
    file=inputs/"prefill.npy"
    with file.open("wb") as f:
        np.save(f,prefill,allow_pickle=False)
    spec=dict(original,id=f"{MODEL}-{CASE}",capture_label=CASE,
             source_token_start=SOURCE_START,source_token_stop=SOURCE_START+SECTION,
             tokenization="Disjoint later token window from the exact source tokenizer.",
             prefill_sha256_le_u32=sha(prefill.tobytes()),prefill_npy_sha256=sha(file.read_bytes()),
             freeze_sha256=sha(args.freeze.read_bytes()))
    (inputs/"input.json").write_text(json.dumps(spec,indent=2,sort_keys=True)+"\n")
    (output/"inputs"/"manifest.json").write_text(json.dumps(
        {"cases":[spec],"context":"held-out later window","prefill_length":SECTION},
        indent=2,sort_keys=True)+"\n")
    print(spec["id"],spec["prefill_sha256_le_u32"],flush=True)


if __name__=="__main__":
    main()

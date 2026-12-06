"""Recreate the independent layer-gated Qwen2.5 decoder traces from public inputs."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path[:0] = [str(ROOT / "scripts"), str(HERE.parents[1] / "validation")]

import reproduce_terminal as capture


TOKEN_SHA = "70bbc6b4f4de048f5da7cca9a5c91de26422100de2b3a6817232830dabdea124"
CAPTURE_SHA = "98e5c3a4e81a296df446f825d8449bbb63304e258b08700bd2648a806b835a8c"
CONTEXT = 32768


def prepare(args, token_pin):
    from tokenizers import Tokenizer
    from capture_kv_context_ladder import TOKENIZER_SHA256, ruler_inputs, verify_files

    verify_files(args.checkpoint, TOKENIZER_SHA256)
    tokenizer = Tokenizer.from_file(str(args.checkpoint/"tokenizer.json"))
    manifest = json.loads(token_pin)
    cases = manifest["prompts"]
    requested = [("new", {**row, "id":row["id"].rsplit("-",1)[0]})
                 for row in cases if row["workload"]=="ruler"]
    with TemporaryDirectory(dir=args.output.parent) as directory:
        output = Path(directory)/"panel"
        output.mkdir()
        ruler = ruler_inputs(tokenizer,args.checkpoint,args.sources,output,requested,(CONTEXT,))
        for row in cases:
            if row["workload"]=="pg19":
                raw = (args.sources/"pg19"/f"{row['book_id']}.txt").read_bytes()
                if sha256(raw).hexdigest()!=row["source_sha256"]:
                    raise ValueError(f"wrong PG-19 book for {row['id']}")
                ids = tokenizer.encode(raw.decode("utf-8"),add_special_tokens=False).ids[:CONTEXT]
            else:
                ids, provenance = ruler[(CONTEXT,row["id"].rsplit("-",1)[0])]
                if any(row[key]!=value for key,value in provenance.items()):
                    raise ValueError(f"RULER provenance mismatch for {row['id']}")
            folder = output/row["id"]
            folder.mkdir()
            np.save(folder/"token_ids.npy",np.asarray(ids,dtype="<u4"),allow_pickle=False)
        capture.verify_tokens(output,manifest)
        (output/"prepared.json").write_bytes(token_pin)
        output.rename(args.output)
    print("Verified independent panel token arrays",flush=True)


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("stage",choices=("prepare","capture","verify"))
    ap.add_argument("--checkpoint",type=Path)
    ap.add_argument("--sources",type=Path)
    ap.add_argument("--tokens",type=Path)
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    token_pin = capture.pinned(HERE/"token-pin.json",TOKEN_SHA)
    raw_manifest = capture.pinned(HERE/"capture-pin.json",CAPTURE_SHA)
    capture_manifest = json.loads(raw_manifest)
    if args.stage=="verify":
        capture.pinned(args.output/"manifest.json",CAPTURE_SHA)
        capture.verify_capture(args.output,capture_manifest)
        print("Verified independent panel BF16 archives and token arrays")
        return
    if args.output.exists():
        raise FileExistsError(args.output)
    if args.stage=="prepare":
        if args.checkpoint is None or args.sources is None:
            ap.error("prepare requires --checkpoint and --sources")
        prepare(args,token_pin)
    else:
        if args.checkpoint is None or args.tokens is None:
            ap.error("capture requires --checkpoint and --tokens")
        # Reuse the same pinned model and BF16 capture/verify implementation.
        capture.TOKEN_SHA = TOKEN_SHA
        capture.CAPTURE_SHA = CAPTURE_SHA
        capture.CAPTURE_PIN = HERE/"capture-pin.json"
        capture.PRIMARY_OFFSETS = tuple(capture_manifest["primary_offsets"])
        capture.capture(args)


if __name__=="__main__":
    main()

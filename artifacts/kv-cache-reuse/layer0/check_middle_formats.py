"""Re-encode each sealed middle-panel key group with the canonical exact codec."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from check_mass_formats import verified_layouts


def main(args):
    manifest = json.loads(args.manifest.read_bytes())
    result = json.loads(args.receipt.read_bytes())
    assert sha256(args.manifest.read_bytes()).hexdigest() == result["manifest_sha256"]
    for item in manifest["prompts"]:
        prompt = item["id"]
        case = result["traces"][prompt]
        pool = (item["query_positions"][0] + 1 - 64) // 128 * 128
        source = args.capture / prompt / "layer_00.npz"
        assert sha256(source.read_bytes()).hexdigest() == item["layer_file_sha256"]["layer_00.npz"]
        with np.load(source) as archive:
            key = archive["k"]
        codecs = [verified_layouts(key[:pool,g]) for g in (0,1)]
        representations = {name:sum(r[name]["packed"] for r in codecs)
                           for name in ("original","first_seal","deflate")}
        for t in case["calls"]:
            assert t["full_packed_key_bytes"] == {name: cost + (t["n"] - pool) * 512
                                                  for name,cost in representations.items()}
        print(prompt, pool, representations, flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("manifest","capture","receipt"):
        p.add_argument(arg,type=Path)
    main(p.parse_args())

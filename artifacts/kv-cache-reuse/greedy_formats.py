"""Round-trip the same sealed exact packed keys for every greedy workload."""
import argparse
import json
from pathlib import Path

import numpy as np
from check_mass_formats import codec_tests, verified_layouts
from replay_join import read_operands, sha, write_gzip


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    codec_tests()
    pin = json.loads(args.manifest.read_bytes())
    layouts = []
    for prompt in pin["prompts"]:
        pools = sorted({(p + 1 - 64) // 128 * 128 for p in prompt["query_positions"]})
        for name, checksum in prompt["layer_file_sha256"].items():
            _, keys, _ = read_operands(args.captures, prompt, name, checksum)
            layer = int(Path(name).stem.rsplit("_", 1)[1])
            for group in range(2):
                for pool in pools:
                    layouts.append(dict(prompt=prompt["id"], layer=layer, pool=pool, group=group,
                                        layouts=verified_layouts(keys[:pool, group])))
            print(prompt["id"], layer, flush=True)
    write_gzip(args.output, dict(source_sha256=sha(Path(__file__)), manifest_sha256=sha(args.manifest),
                                numpy=np.__version__, layouts=layouts))


if __name__ == "__main__":
    main()

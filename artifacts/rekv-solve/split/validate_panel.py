"""Run either frozen split planner on a digest-pinned multilayer capture."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--planner", choices=("bounded", "broad", "compact"), required=True)
    parser.add_argument("--manifest-sha256", required=True)
    args, replay_args = parser.parse_known_args()
    if args.planner == "compact":
        import compact_state as replay
    elif args.planner == "bounded":
        import small as replay
    else:
        import split as replay

    def serve(path, holdout):
        raw = (Path(path) / "manifest.json").read_bytes()
        if sha256(raw).hexdigest() != args.manifest_sha256:
            raise ValueError("validator did not receive the selected operand panel")
        data = json.loads(raw)
        for meta in data["prompts"]:
            for layer in data["layers"]:
                yield Path(path) / meta["id"], dict(
                    meta, length=meta["rows"],
                    operand_sha256_le_u16=meta["operand_sha256_le_u16"][str(layer)]
                ), layer, range(4)

    replay.J.serve = serve
    sys.argv[1:] = replay_args + ["--holdout", "4"]
    replay.main()


if __name__ == "__main__":
    main()

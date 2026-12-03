"""Run via lake env python3 from the repository's prepared Lean project."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check():
    bridge = Path(__file__).resolve().parent
    print(subprocess.check_output(["lean", "--version"], text=True).strip(), flush=True)
    with tempfile.TemporaryDirectory(prefix="k-fixed-histogram-") as compiled:
        environment = dict(os.environ, LEAN_PATH=compiled + os.pathsep + os.environ["LEAN_PATH"])
        files = (bridge / "KFeatureBridge.lean", bridge / "KFixedMetadata.lean",
                 bridge / "FixedHistogram.lean", bridge / "AttentionMinimax.lean")
        for source in files:
            print(source.name, hashlib.sha256(source.read_bytes()).hexdigest(), flush=True)
            subprocess.run(
                ["lean", "-DwarningAsError=true", "-R", source.parent, "-o",
                 Path(compiled) / (source.stem + ".olean"), source], env=environment, check=True,
            )

    replay = subprocess.check_output([sys.executable, bridge / "k-fixed-metadata.py"])
    if replay != (bridge / "k-fixed-metadata.json").read_bytes():
        raise RuntimeError("The four-row fixture differs from the prior receipt")
    print("Four-row fixture reproduced", hashlib.sha256(replay).hexdigest())


if __name__ == "__main__":
    check()

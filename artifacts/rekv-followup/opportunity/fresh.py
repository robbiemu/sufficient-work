"""Select and capture the disjoint public extension using the fifth-panel pipeline."""

from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FIFTH = HERE.parents[1] / "rekv-solve" / "directional" / "resident" / "fifth"
FREEZE = HERE / "freeze.json"
sys.path.insert(0, str(FIFTH))

import panel
import sources


def settings():
    freeze = json.loads(FREEZE.read_bytes())
    seeds = tuple(freeze["fresh_ruler_seeds"])
    sources.SEEDS = panel.SEEDS = seeds
    sources.RULE = panel.RULE = (
        "Traverse the complete pinned official PG-19 test split in lexicographic filename order. "
        "Skip books named in the prior manifests, including the fifth panel. Select the first four "
        "whole books reaching 32768 pinned Qwen tokens and use each first 32768-token prefix. "
        f"Use consecutive unused RULER seeds {seeds[0]} through {seeds[-1]}. "
        "Selection uses source IDs and token lengths only."
    )
    prefix = "artifacts/rekv-solve/directional/resident/fifth/"
    sources.PRIOR += tuple(prefix + name for name in (
        "sources/receipt.json", "pins/prepared.json", "pins/manifest.json"))
    write_json = panel.write_json

    def write(path, payload):
        payload = dict(payload)
        payload["kind"] = payload["kind"].replace("fifth", "follow-up")
        payload["opportunity_freeze_sha256"] = sha256(FREEZE.read_bytes()).hexdigest()
        write_json(path, payload)

    panel.write_json = write


def main():
    settings()
    if sys.argv[1:2] == ["scan"]:
        del sys.argv[1]
        sources.main()
    else:
        panel.main()


if __name__ == "__main__":
    main()

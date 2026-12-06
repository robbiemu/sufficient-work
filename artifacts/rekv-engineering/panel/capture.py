"""Capture the next independent near-32K PG-19 and RULER panel."""

from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[3]
FIFTH = REPO / "artifacts/rekv-solve/directional/resident/fifth"
sys.path.insert(0, str(FIFTH))

import panel
import sources

SEEDS = (36, 37, 38, 39)
PRIOR_PINS = (
    "artifacts/rekv-solve/directional/resident/fifth/sources/receipt.json",
    "artifacts/rekv-solve/directional/resident/fifth/pins/prepared.json",
    "artifacts/rekv-solve/directional/resident/fifth/pins/manifest.json",
    "artifacts/rekv-followup/opportunity/pins/source-receipt.json",
    "artifacts/rekv-followup/opportunity/pins/prepared.json",
    "artifacts/rekv-followup/opportunity/pins/manifest.json",
)
RULE = (
    "Traverse the complete pinned PG-19 test split in lexicographic filename order. "
    "Skip books listed in any prior panel. Select the first four whole books reaching "
    "32768 pinned Qwen tokens and take their first 32768 tokens. Use RULER seeds 36 "
    "through 39. Selection uses source IDs and token lengths only."
)


def main():
    sources.SEEDS = panel.SEEDS = SEEDS
    sources.RULE = panel.RULE = RULE
    sources.PRIOR += PRIOR_PINS
    write_json = panel.write_json

    def write_manifest(path, value):
        result = dict(value, kind=value["kind"].replace("fifth", "seventh"))
        write_json(path, result)

    panel.write_json = write_manifest
    if sys.argv[1:2] == ["scan"]:
        del sys.argv[1]
        sources.main()
    else:
        panel.main()


if __name__ == "__main__":
    main()

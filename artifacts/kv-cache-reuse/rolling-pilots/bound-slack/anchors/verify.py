"""Cross-check the chronological anchor path, terminal model and boundary."""
import argparse
import json
import math
from pathlib import Path


def load(path):
    return json.loads(path.read_bytes())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("packet", type=Path)
    args = parser.parse_args()
    packet = args.packet
    read = load(packet/"paid_anchor.json")
    screen = load(packet/"screen.json")
    ordinary = load(packet/"ordinary_and_blend.json")
    base = Path("artifacts/kv-cache-reuse/rolling-pilots")
    split = {r["offset"]: r for r in load(base/"split-prefix/actual_22.json")}
    directed = {r["offset"]: r for r in load(base/"directed-sampled-output/receipt.json")["queries"]}
    for r, b, o in zip(read, screen, ordinary, strict=True):
        replay = r["chronological_replay"]
        offset = replay["offset"]
        assert offset == b["offset"] == o["offset"]
        terminal = b["models"]["frozen32_nearest"]["sound_caps"]["fully_charged_terminal_from_granted_stops"]
        for name in ("raw_K_B", "signed_addresses_K_B", "paid_pool_sha256", "pivot_rows", "paid_pool_rows",
                     "directory_B", "anchor_caps_B"):
            assert terminal[name] == replay[name], (offset, name)
        assert terminal["proposed_rows"] == replay["proposal_rows"]
        assert terminal["summary_B"] == replay["geometry_B"]
        assert replay["ties"] == 0
        assert replay["split_K_B"] == split[offset]["paid_K_B"]
        assert replay["signed_K_B"] == split[offset]["signed_K_B"]
        for name in ("stops", "transcript", "output_sha256"):
            assert replay[name] == directed[offset][name], (offset, name)
        assert replay["raw_K_B"] > replay["signed_addresses_K_B"] > replay["signed_K_B"] > replay["split_K_B"]
        print(offset, "matches the archived transcript and both address payments")
    # Unit-logit two-row example: score anchor is (1,-1), residual is (-1,1).
    # Both cached maxima equal 1 but the live maximum equals zero.
    assert max(1, -1) + max(-1, 1) == 2
    assert max(1-1, -1+1) == 0
    assert abs((math.exp(1) + math.exp(-1))*math.exp(1) / 2 - (math.exp(2) + 1)/2) < 1e-14


if __name__ == "__main__":
    main()

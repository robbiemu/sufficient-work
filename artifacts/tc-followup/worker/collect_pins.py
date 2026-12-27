"""Compute the public Qwen reproduction pins from the archived metadata."""
from hashlib import sha256
import json
from pathlib import Path


def base():
    return Path(__file__).resolve().parents[2]/"tc-overnight"


def load(p):
    return json.loads((base()/p).read_bytes())


def main():
    draws = load("plans/draws.json")
    draws_digest = sha256((base()/"plans/draws.json").read_bytes()).hexdigest()
    assert draws_digest == "b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec"
    pins = dict(draw_sha256=draws_digest, subjects=draws["final"], training=[], four=[],
                sketches=[], validation=load("shared/tables/capture.json")["banks"])
    for j, task in enumerate(draws["final"]):
        single = load(f"t/panels/final-{j:02d}.json")
        four = load(f"t/four/four-{j:02d}.json")
        assert single["subject"] == four["subject"] == task
        pins["training"].append(single["inputs"]["token_sha256"])
        pins["four"].append(four["query_inputs"]["token_sha256"])
    for i in range(168):
        data = (base()/f"shared/sketches/projection-{i:03d}.q4").read_bytes()
        pins["sketches"].append(sha256(data).hexdigest())
    print(json.dumps(pins, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    assert __debug__
    main()

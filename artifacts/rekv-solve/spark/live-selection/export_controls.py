#!/usr/bin/env python3
"""Write independently verified synthetic controls for the native CUDA runner."""
import argparse
from pathlib import Path
import struct

from live_terminal import HEADS, PAD, WORDS, fixture_suite, validate_fixture


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fixtures = tuple(fixture_suite())
    with args.output.open("wb") as f:
        f.write(b"REKVLT01" + struct.pack("<I", len(fixtures)))
        for fixture in fixtures:
            actions, _ = validate_fixture(fixture)
            pool = len(fixture.tape) // (4 * WORDS)
            name = fixture.name.encode("ascii")
            observations = fixture.observations or ((0.,) * HEADS,)
            f.write(struct.pack("<4I", len(name), pool, 2 if fixture.centered else 1, len(observations)))
            f.write(name)
            f.write(fixture.image)
            f.write(fixture.tape)
            f.write(struct.pack("<2d", *fixture.caps))
            for row in observations:
                f.write(struct.pack("<6d", *row))
            for row in actions + (PAD,) * (pool - len(actions)):
                f.write(struct.pack("<3i", *row))


if __name__ == "__main__":
    main()

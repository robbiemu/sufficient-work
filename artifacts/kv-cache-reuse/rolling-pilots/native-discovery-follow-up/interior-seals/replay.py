"""Replace the two public calibration positions before writing an interior-seal control."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
from shutil import copy2
import subprocess
import sys


PINS = {
    "native_input.py": "a2c2f6300d6c7726ded6c9c2cacf240edba45b3c0995ce9b1b3e6cbaae60053d",
    "finite_root.py": "d8722bb2c663d06edcd731b90b866371b1d657ad194bdbd91760bafe507d9888",
    "serve_root.py": "9f503844b32b55164a27a19d571d4f6080128616c772ba164f30626c9eac3c41",
    "seed.c": "1927de887cb5e63f80bc9d641e5fcefabba23bba916954c2d7d1b9e171198047",
}
OFFSETS = (127, 255)


def main():
    spec = ArgumentParser(description=__doc__)
    spec.add_argument("packet", type=Path)
    spec.add_argument("output", type=Path)
    spec.add_argument("--length", default=65536, type=int)
    spec.add_argument("--cal", choices=("all", "ruler"), default="ruler")
    args = spec.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    source = args.output / "source"
    source.mkdir()
    for name, digest in PINS.items():
        original = args.packet / name
        assert sha256(original.read_bytes()).hexdigest() == digest
        copy2(original, source / name)
    p = source / "native_input.py"
    text = p.read_text()
    previous = "POSITIONS=(NOMINAL-448,NOMINAL-65)"
    assert text.count(previous) == 1
    p.write_text(text.replace(previous, "POSITIONS=(NOMINAL-448+127,NOMINAL-448+255)"))
    env = dict(os.environ, K_ROOT_OUTPUT=str(args.output), K_ROOT_LENGTH=str(args.length),
               K_ROOT_CAL=args.cal)
    subprocess.run(["rtk", "proxy", "clang", "-O3", "-march=armv8-a+crypto", "-shared",
                    str(source / "seed.c"), "-o", str(args.output / "seed.dylib")], check=True, env=env)

    def run(name, *values):
        subprocess.run(["rtk", "proxy", sys.executable, "-B", "-u", str(source / name), *values],
                       cwd=env["K_ROOT_REPO"], env=env, check=True)

    run("serve_root.py", "--publish-norms")
    for phase, offset in enumerate(OFFSETS):
        run("finite_root.py", "--phase", str(phase))
        run("serve_root.py", "--phase", str(phase), "--offset", str(offset), "--counts",
            *["65536"] * 4, "--out", str(args.output / f"paid-{offset}.json"))


if __name__ == "__main__":
    main()

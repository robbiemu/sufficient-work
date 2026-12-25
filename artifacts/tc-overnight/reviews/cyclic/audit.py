"""Replay CyclicCover on direct covering decisions and check lifted cells."""

from functools import cache
from hashlib import sha256
from itertools import product
from json import loads
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


MANIFEST = "b707a700cc2cb7d8a94dc2f62ed87f35e8a37fc10954571b7adde92c0615c95f"


def search(d, a, b):
    """Enumerate placements through one uncovered cell. Repeats allow padding."""
    tiles = set()
    for u, v in product(range(d), repeat=2):
        tile = 0
        for x, y in product(range(u, u + a), range(v, v + b)):
            tile |= 1 << ((x % d) * d + y % d)
        tiles.add(tile)
    area = min(a, d) * min(b, d)
    full = (1 << (d * d)) - 1

    @cache
    def possible(uncovered, slots):
        if not uncovered:
            return True
        if uncovered.bit_count() > slots * area:
            return False
        first = uncovered & -uncovered
        return any(possible(uncovered & ~mask, slots - 1)
                   for mask in tiles if mask & first)

    return {m: possible(full, m) for m in range(7)}


def lean(source, cases):
    manifest = (source / "SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError("Wrong CyclicCover revision")
    with TemporaryDirectory(prefix="cyclic-audit-") as folder:
        root = Path(folder)
        for line in manifest.decode().splitlines():
            digest, name = line.split()
            data = (source / name).read_bytes()
            if sha256(data).hexdigest() != digest:
                raise ValueError(name)
            (root / name).parent.mkdir(parents=True, exist_ok=True)
            (root / name).write_bytes(data)
        shutil.copyfile(Path(__file__).with_name("Extras.lean"), root / "Extras.lean")

        def run(*cmd, data=None):
            env = dict(os.environ, LEAN_NUM_THREADS="1", LEAN_PATH=folder)
            return subprocess.check_output(cmd, env=env, text=True, cwd=root, input=data)

        if run("lean", "-g").strip() != "611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9":
            raise RuntimeError("Use pinned Lean 4.36.0")
        run("lake", "--no-cache", "--wfail", "build", "CyclicCover")
        check = ("lake", "env", "lean", "-j1", "-M512", "-DwarningAsError=true",
                 "-DautoImplicit=false")
        report = run(*check, "-o", "Extras.olean", "Extras.lean").strip()
        replay = run("lake", "env", "leanchecker", "--verbose", "Extras").strip()
        if "replaying Extras" not in replay.splitlines():
            raise RuntimeError(replay)
        print(report)
        print(replay)
        data = "".join(f"{d} {m} {a} {b}\n" for d, m, a, b in cases)
        header, *lines = run(*check, "--run", "Extras.lean", data=data).splitlines()
        if header != report:
            raise ValueError(header)
        return lines


def lifted(start, width, cell, d):
    # A whole closed cell must fit in one lift of the selected arc.
    return any(start <= x and x + 1 <= start + width for x in (cell, cell + d))


def main(source):
    small = {(d, m, a, b): answer for d in range(5, 9)
             for a, b in product(range(d + 2), repeat=2)
             for m, answer in search(d, a, b).items()}
    n = 2**127 + 1
    large = {(n, 4, n // 2 + 1, n // 2 + 1): True,
             (n, 4, n // 2, n // 2 + 1): False,
             (8 * n + 1, 8, 3 * n + 1, 3 * n + 1): True,
             (8 * n + 1, 8, 3 * n, 3 * n + 1): False,
             (n, n * n, 1, 1): True, (n, n * n - 1, 1, 1): False,
             (n, n, 1, n * n): True, (n, n - 1, 1, n * n): False,
             (n, n, n * n, 1): True, (n, n - 1, n * n, 1): False}
    cases = {**small, **large}
    hits = accepted = 0
    for (key, expected), line in zip(cases.items(), lean(source, cases), strict=True):
        d, m, a, b = key
        answers = loads(line)
        if bool(answers) != expected:
            raise ValueError((key, expected))
        if expected:
            accepted += 1
            cells = range(d) if d <= 8 else (0, 1, d // 2, d - 2, d - 1)
            for (x, y), (i, u, v) in zip(product(cells, repeat=2), answers, strict=True):
                if not (0 <= i < m and 0 <= u < d and 0 <= v < d and
                        lifted(u, a, x, d) and lifted(v, b, y, d)):
                    raise ValueError((key, x, y, i, u, v))
                hits += 1
    print(f"Agreed on {len(small)} direct searches and {len(large)} large inputs.")
    print(f"Checked {hits} lifted cell pairs across {accepted} feasible cases.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

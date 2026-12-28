"""Build private CPU kernels with warnings and assertions enabled."""
from time import perf_counter_ns as now
START = now()
from hashlib import sha256
from pathlib import Path
import json
import subprocess

from night_guard import poll

SHARED = ["-std=c++17", "-O3", "-march=armv8.6-a+i8mm", "-fPIC", "-shared"]
SOURCES = {"tiles": ["-funroll-loops"], "products": ["-fno-math-errno", "-ffp-contract=off"]}


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def main():
    poll(force=True)
    info = dict(compiler=subprocess.check_output(["g++", "-dumpfullversion"], text=True).strip(),
                sources={}, commands={}, binaries={}, build_ns={})
    for name, extra in SOURCES.items():
        src = f"scripts/{name}.cpp"
        dest = f"bins/{name}.so"
        assert not Path(dest).exists() and not Path(dest).is_symlink()
        t = now()
        cmd = ["g++", *SHARED, *extra, src, "-o", dest]
        subprocess.run(cmd, check=True, timeout=20)
        info["build_ns"][name] = now()-t
        info["commands"][name] = cmd
        info["binaries"][name] = digest(dest)
    for f in ["build.py","products.cpp","repair.cpp","tiles.cpp","test_products.py","products.py"]:
        info["sources"][f] = digest("scripts/"+f)
    t = now()
    from int_products import Kernels
    import test_products
    info["checked"] = test_products.run("bins/products.so", Kernels())
    info["check_ns"] = now()-t
    poll(force=True)
    info["total_ns"] = now()-START
    with open("receipts/build.json", "x") as f:
        print(json.dumps(info, sort_keys=True), file=f)
    print("checked", info["checked"], info["total_ns"]/1e9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()

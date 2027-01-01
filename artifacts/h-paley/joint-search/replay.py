"""Local CPU checks. Opt in to large enumerations and the full control sweep."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from separated import check
from whole import phi3_zero, parametrization

HERE = Path(__file__).resolve().parent
FLAGS = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic"]


def run_python(name, *args, data=None):
    print("Checking", name, *args, flush=True)
    out = subprocess.check_output([sys.executable, "-B", HERE / (name+".py"), *args],
                                  input=data)
    print(out.decode(), end="")
    return out


def compile_cpp(folder, name):
    target = Path(folder) / name
    subprocess.run(["c++", *FLAGS, HERE / (name+".cpp"), "-o", target], check=True)
    return target


def census(exe, args, expected):
    print("Counting", exe.name, *args, flush=True)
    output = subprocess.check_output([exe, *map(str, args)])
    digest = sha256(output).hexdigest()
    check(digest == expected, f"{exe.name} {args} digest {digest}")
    return output


def analyze(fibers, sweep=False):
    args = ("--sweep",) if sweep else ()
    a = run_python("separated", *args, data=fibers)
    run_python("frames", *args, data=fibers)
    b = run_python("whole", *args, data=fibers)
    reverse = run_python("reverse", "4" if sweep else "3", data=fibers)
    check(b"'reverse': 0" in reverse, "reverse support")
    degrees = run_python("degrees", *args, data=fibers)
    if sweep:
        check(b"degrees 2580 4 [(4, 30), (5, 7), (6, 3), (7, 1), (8, 1)] 0" in degrees,
              "degree sweep")
        for line in degrees.decode().splitlines():
            if line.startswith("history "):
                _, p, values = line.split(" ", 2)
                q = int(p)
                check(q % 32 == 31 and values == str([((q-7)//8,)*4 + (-1,)]),
                      "balanced history")
        check(b"total 4 2580 19 49999" in reverse and b"'stars': 288" in reverse,
              "control support")
        check(b"whole 49367 4 [(70, 1)] 24/1 0/0 0/0" in b, "last survivor")
    if b"summary 16447 " in fibers:
        check(b"witness 16447 4707 (787, 1069, 8821, 9027)" in a, "control at 16447")
        check(b"whole 16447 4 [(68, 1)] 0/0 0/0 0/0" in b, "68 slots")
        check(b"whole 34231 4 [(70, 1)] 24/3 0/0 0/0" in b, "70 slots")
    if b"summary 524287 " in fibers:
        check(b"degrees 7 3 [(3, 1)] 0" in degrees, "main degree test")
        check(b"count 524287 4 96 0 0 0 0" in a, "signed four-sets")
        check(b"whole 524287 3 [(35, 3)] 72/1 72/1 72/1" in b, "signed triples")


def main(folder, large, sweep):
    run_python("witness")
    run_python("tournament")
    run_python("stable")
    check(phi3_zero(19, 7, 18) and
          all(set(parametrization(19, t)) != {7, 18} for t in range(1, 19)),
          "non-rational parameter")
    run_python("verify_ties")
    run_python("packed")
    run_python("certificate", *(["--large"] if large else []))

    aligned = compile_cpp(folder, "aligned3")
    panels = compile_cpp(folder, "panels")
    rho = compile_cpp(folder, "rho")
    joint = compile_cpp(folder, "joint2")
    ties = compile_cpp(folder, "ties")
    fibers = compile_cpp(folder, "fibers")
    central = run_python("central", data=census(fibers, ["--central", 19, 50000],
                         "93295d2ad1495b3f30ec9e4462a04aa793d127f7e05d2625b0aa0041cb822ab0"))
    lines = central.splitlines()
    check(b"core 26111 552 [312, 312, 276, 276, 276, 276, 276, 132] [312, 264]" in lines
          and lines[-5:] == [b"eligible [(15, 327), (31, 314)]", b"nonempty [(31, 86)]",
                             b"unsigned [(1, 86), (2, 86), (3, 74), (4, 30), (5, 7), (6, 3), (7, 1), (8, 1)]",
                             b"signed [(1, 86), (2, 28)]", b"incidences 10164"],
          "central degree test")
    census(aligned, [], "f65745f3e5170a3985c916f8021ea4bd021b0abd20c6a2f779c3bbeadc73e095")
    census(panels, [], "027a5bbfd96f7a2922bb82b1849f3fc3b6aa87d224d1b8feaaa16f6c9220fdb4")
    census(rho, [], "fd4767d3383ebe4ef8bd41c0ae83fbffe63f90f0bae081811eb79c9e2db52454")
    sizes = [31, 127, 463, 2039, 4091, 8191]
    census(joint, sizes, "45f29b687863386287075affa3a33d04b3236a2a321f5e7e205e212e2df5c64d")
    for name, mode, cutoff in (("collisions", "", 8191), ("controls", "controls", 8179)):
        expected = (HERE / (name+".txt")).read_bytes()
        args = ([] if not mode else [mode]) if not large else [
            "524287" if not mode else "131063"]
        actual = subprocess.check_output([ties, *args])
        check(actual == expected if large else
              expected.startswith(actual) and actual.splitlines()[-1].startswith(f"q {cutoff} ".encode()),
              name)
    analyze(census(fibers, [31, 127, 463, 8191, 16447, 34231],
                   "433acc4c4e1ceb41bf7d32923ffcc9bdbe10cc13349c96c0146d09976b2b3000"))
    if large:
        census(aligned, [131071], "67ac0a275d4aefe03c8cc08163ebfad2cb03304d2a4000d819dbf758c42170f7")
        census(panels, [131071], "30374cbc23d98532ba7f7065e210f353640379b7e8897eda75fa4e5b7dd65ffd")
        census(joint, sizes+[131071],
               "974664050de9d783ffa26ee790cfecaa56d37a1516c61aab578a5692bc0144c3")
        for q, digest in (
            (131063, "5683937e2277f78be89368212a40944f90c17b4083431e8c05137eb250cd7435"),
            (131071, "cc5874510f8d2799007c8b4943186568ca2974d3e87b52ccfbe280e7fd2d492c"),
            (524287, "7918ff0bc3ad0dd01aed6da9e93d1b5e0cb63f8b5d2d9963b868dfae582bc73e")):
            census(rho, [q], digest)
        analyze(census(fibers, [31, 127, 463, 8191, 131071, 524287, 131063],
                       "fc1776ea51b5e5eebe2e5c6810b4836fc1d7c27ab04520f5f1a5f33e655f4bc5"))
    if sweep:
        analyze(census(fibers, ["--sweep", 19, 50000],
                       "05d8937ff6b3009db0d9390c9ba47a2be38bad03fb30352a9c2b52418f291bb0"), True)
    print("All requested joint-search checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true", help="repeat the large exact censuses")
    parser.add_argument("--sweep", action="store_true", help="repeat the matched control range")
    options = parser.parse_args()
    with TemporaryDirectory() as tmp:
        main(tmp, options.large, options.sweep)

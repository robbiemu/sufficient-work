"""Check the Paley proof fixtures. Large local CPU searches are opt-in."""
import argparse
from ast import literal_eval
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import certificate
from certificate import HERE, require


DIGEST = {name: h for h, name in
          (s.split() for s in (HERE / "digests.txt").read_text().splitlines())}


def verify(data, key):
    h = sha256(data).hexdigest()
    require(h == DIGEST[key], (key, h))
    print("matched", key, h[:12], flush=True)
    return data


def run(args, data=None, digest=None):
    print("running", *args, flush=True)
    out = subprocess.check_output(list(map(str, args)), input=data, cwd=HERE)
    return out if digest is None else verify(out, digest)


def python(name, *args, **kwargs):
    return run([sys.executable, "-B", name + ".py", *args], **kwargs)


def build(directory, name):
    target = directory / name
    run(["c++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic",
         name + ".cpp", "-o", target])
    return target


def proofs(full):
    require(__debug__, "replay needs assertions enabled")
    if full:
        python("parity", "--full", digest="parity-long.txt")
    else:
        python("parity", digest="parity-short.txt")
    require(python("orbits/orbit_check").endswith(b"16 1120 712\n"), "orbit")
    require(python("orbits/orbit_refine").endswith(b"896 60\n"), "triple")
    require(python("orbits/check_single_core").splitlines() ==
            [b"magnitude, cases, possible 1 4096 0",
             b"magnitude, cases, possible 4 4096 0"], "single core")
    python("orbits/boundary")
    python("orbits/klein")
    require(python("orbits/small_types").splitlines() ==
            [b"LL6 0", b"444 0", b"2LL6 0", b"LL44 0", b"LL46 2",
             b"LL55 2", b"L445 1", b"4444 0", b"22LL6 0", b"2LLL5 0"], "orbit types")
    require(python("orbits/formal_cases").count(b"target hits 0") == 3, "small orbits")
    require(b"599 critical sources 22350 hits 3" in python("orbits/physical"),
            "critical sources")
    require(b"physical keys 24 physical target hits 0" in python("orbits/single_moving_check"),
            "formal two-orbit obstruction")
    require(python("orbits/ten_four").endswith(b"total 82\n"), "ten-cycle systems")
    require(b"1312 [(1, 1008), (2, 288), (3, 16)]" in python("orbits/incidence"),
            "integer exponent check")
    require(b"edges, exact keys, mod 32 48 30" in python("orbits/cube_check"),
            "four-square example")
    require(dict(literal_eval(python("orbits/unicycle").decode()))["graphs"] == 64982,
            "orbit graphs")
    maps = dict(literal_eval(python("orbits/two_orbits").decode()))
    require((maps["pairs"], maps["matchings"], maps["disjoint selections"])
            == (408, 2388, 280), "two orbits")
    python("five")
    require(b"transitive 189003 cycle between singletons 212322\n" in python("five-panels"),
            "five-row counts")
    python("higher")
    require(python("transitive").splitlines() ==
            [b"6 10 6 4", b"7 120 16 9", b"joint words 14520"], "transitive")
    python("sixlaw_check")
    python("six-panels", 307 if full else 211)
    python("anyz_check")
    python("sevenlaw_check")
    python("levels")
    python("ratio-levels")
    python("orbit-size")
    counts = {int(s): literal_eval(v) for s, v in
              (line.split(maxsplit=1) for line in python("classify").decode().splitlines())}
    require(counts == {
        6: {"pairs": 1}, 7: {"pairs": 1}, 8: {"pairs": 5},
        9: {"pairs": 6, "systems": 10, "nine": 10},
        10: {"pairs": 20, "systems": 673, "subgroup 5": 5, "coincident": 599,
             "subgroup 7": 28, "subgroup 3": 29, "nonsquare": 1, "subgroup 9": 10,
             "one orbit": 1}}, "all five projections")
    require(b"quartic tests 78 exact 1\n" in python("check_examples"), "quartic")


SLICES = [("twin", 19, 100000, "twin100"), ("opposite", 19, 100000, "opposite100"),
          ("three", 19, 100000, "three100"), ("near", 19, 200000, "near200"),
          ("near", 200000, 250000, "near250"), ("nearest", 19, 200000, "endpoints200"),
          ("nearest", 200000, 250000, "endpoints250")]


def surveys(directory, survey, full):
    project = build(directory, "project")
    slices = build(directory, "slices")
    python("projections", project)
    out = run([project, "--details", 4663, 31667, 41023])
    rows = b"".join(line for line in out.splitlines(keepends=True)
                    if line.startswith(b"kept ") and line.split()[2] == b"3")
    python("projections", "--cycles", data=rows)
    for mode in ("twin", "opposite", "near", "nearest", "three"):
        args = [mode, 3, 19, 500]
        # The reader reconstructs every list, including missing lists, below 500.
        python("slices", *args, data=run([slices, *args]))
    ratios = build(directory, "ratios")
    small = run([ratios, "--match", "--details", 1031])
    require(b"hall 1031 0 1 30 27 3\n" in small, "Hall obstruction")
    detail = directory / "match-huge"
    detail.write_bytes(run([ratios, "--match", "--details",
                            31, 127, 191, 4091, 8191, 131071, 524287],
                           digest="match-huge"))
    python("classes", detail)
    moments = build(directory, "moments")
    raw = directory / "raw"
    raw.write_bytes(run([moments, 31, 127, 191, 1031, 4091, 8191, 131071, 524287],
                        digest="raw"))
    python("moments", raw)
    python("cyclic", *(["--large"] if full else []))
    faces = build(directory, "faces")
    run([faces, 31, 127, 191, 659, 1031, 4091, 8191, 131071, 524287], digest="faces-targets")
    python("faces")
    roots = build(directory, "roots")
    python("roots", 250000, data=run([roots, 250000], digest="r250"))
    support = build(directory, "support")
    census = build(directory, "supported")
    selected = directory / "support"
    selected.write_bytes(run([support, 31, 0, 127, 8, 191, 0, 1031, 0, 4091, 60, 4091, -60,
                              8191, -8, 131071, 40, 524287, 232], digest="support"))
    table = verify((HERE / "supported.txt").read_bytes(), "supported-all")
    require(table.startswith(run([census], digest="supported-small")), "small census")
    python("supported", selected, raw)
    python("tails", *(["--large"] if full else []), digest="tails-big" if full else "tails-small")
    if survey:
        run([census, "--large"], digest="supported-all")
        python("roots", 10000000, data=run([roots, 10000000], digest="roots-10m"))
        lower = run([faces, "--sweep", 7, 100000], digest="faces-100")
        upper = run([faces, "--sweep", 100000, 200000], digest="faces-200")
        python("faces", "--survey", data=lower+upper)
        run([ratios, "--match", "--sweep", 7, 50000], digest="match-small")
        run([project, "--sweep", 7, 5000], digest="proj5000")
        run([project, "--sweep", 5000, 50000], digest="proj50k")
        run([project, 8191, 26111, 131071, 524287], digest="projbig")
        for mode, lo, hi, name in SLICES:
            args = [mode, 3, lo, hi]
            data = run([slices, *args], digest=name)
            python("slices", *args, data=data, digest=name + ".report")


def panels(directory, identification):
    certificate.examples()
    certificate.compare()
    verify((HERE / "buckets.txt").read_bytes(), "check524")
    aligned, seven, check = [build(directory, name) for name in ("aligned", "seven", "check")]
    run([aligned], digest="aligned.small")
    small = run([seven], digest="seven.small")
    alt = run([check], digest="checksmall")
    require([x for x in small.splitlines() if not x.startswith(b"seven ")] == alt.splitlines(),
            "different small controls")
    if identification:
        run([aligned, 131071], digest="align131")
        run([aligned, 524287], digest="align524")
        for exe in (seven, check):
            run([exe, 131071], digest="check131")
        paths = []
        for lo, hi, name in ((0, 65536, "panels-a"), (65536, 524287, "panels-b")):
            path = directory / name
            path.write_bytes(run([seven, lo, hi], digest=name))
            paths.append(path)
        certificate.compare(paths)
        run([check, 524287], digest="check524")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="all parity fields below 600")
    parser.add_argument("--survey", action="store_true", help="large signed and unsigned surveys")
    parser.add_argument("--identification", action="store_true", help="repeat both large searches")
    options = parser.parse_args()
    proofs(options.full)
    with TemporaryDirectory() as tmp:
        surveys(Path(tmp), options.survey, options.full)
        panels(Path(tmp), options.identification)
    print("Requested Paley parity and identification checks passed.")

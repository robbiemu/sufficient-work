"""CPU-only replays. Use --full to repeat the large exhaustions."""
import argparse
import json
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

from rigidity import check
from timing import EXPECTED, SOURCE, sha

HERE = Path(__file__).resolve().parent
FLAGS = ["-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic"]
DIGEST = {
    **EXPECTED,
    "31 distance": "e8ea13322e10e39877ad06e5133b7aa142989e5bb83032eafba6612234cf0ffd",
    "127 distance": "5a34a03e4c691782035a74028f7adea748eec0cc837c79e4359ef61851aaedc8",
    "127 seven": "4e7116ac9f6f19aacef3a9b5b066809e5a8061285b5a8a39059c29ad344419b0",
}


def verify_receipt():
    check(sha((HERE/"singletons.cpp").read_bytes()) == SOURCE, "timed source")
    receipt = json.loads((HERE/"timing.json").read_bytes())
    for host, value in [("local", 1345001917), ("spark", 2268315481)]:
        entry = receipt[host]
        runs = entry["measured_ns"]
        check(entry["source"] == SOURCE and entry["output"] == EXPECTED, "timed inputs")
        check(entry["flags"] == FLAGS and len(runs) == 3, "compiler flags or repeats")
        check(median(runs) == entry["median_ns"] == value, "median")
    guards = receipt["spark"]["spark_guards"]
    check(len(guards) == 7, "guard coverage")
    for free, load, ram, cpu, idle, _, busy0, _, busy1 in guards:
        check(free >= 24*1024**2 and load < 2 and ram == cpu == 0 and
              idle >= 0.9 and busy0 == busy1 == 0, "recorded guard")


def python(name, data=None, *args):
    print("Checking", name, flush=True)
    subprocess.run([sys.executable, "-B", HERE/(name+".py"), *args], input=data, check=True)


def build(directory, name):
    target = Path(directory)/name
    subprocess.run(["c++", *FLAGS, HERE/(name+".cpp"), "-o", target], check=True)
    return target


def singleton(exe, args):
    print("Counting singleton columns", args, flush=True)
    out = subprocess.check_output([exe, *args.split()])
    check(sha(out) == DIGEST[args], args+" digest")
    return out.partition(b"q ")[0]


def replay(full):
    verify_receipt()
    for name in ("rigidity", "eighth", "profiles", "completion", "decode", "probes",
                 "reflections", "batch", "other_cores", "mersenne"):
        python(name)
    with TemporaryDirectory() as directory:
        single = build(directory, "singletons")
        centered = build(directory, "centered")
        for args in EXPECTED:
            singleton(single, args)
        subprocess.check_output([centered, "127", "6"])
        workloads = [("31", "8", "distance")]
        if full:
            workloads += [("127", "7", "seven"), ("127", "8", "distance")]
        for q, k, mode in workloads:
            frequencies = singleton(single, q+" "+mode)
            other = subprocess.check_output([centered, q, k])
            check(frequencies == other, "centered frequency table")

        subprocess.run([build(directory, "local_counts")], check=True)
        joint = build(directory, "joint")
        triples = build(directory, "triples")
        cliques = build(directory, "cliques")
        if full:
            python("inversion")
            out = subprocess.check_output([joint, "8191", "six"])
            python("six", out)
            out = subprocess.check_output([triples, "8191", "seven"])
            python("seven", out)
            python("aligned", subprocess.check_output([cliques, "131071"]), "131071")
        else:
            for exe in (joint, triples):
                subprocess.run([exe], check=True)
            python("aligned", subprocess.check_output([cliques]))
    print("Paley replay passed", "(full)" if full else "(quick)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    replay(parser.parse_args().full)

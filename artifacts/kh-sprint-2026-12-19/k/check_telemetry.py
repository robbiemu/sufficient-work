"""Run the frozen portable checker and exercise both checked driver paths.

From the checkout root, optionally add --numpy to replay the original unpack
and compare it with the successor. Neither mode needs captures or a GPU.
"""
import argparse
from base64 import b64decode, b64encode
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy
import struct
import sys

HERE = Path(__file__).resolve().parent


def rejects(reason, fn, *args):
    try:
        fn(*args)
    except ValueError as error:
        if str(error) != reason:
            raise
    else:
        raise AssertionError(f"{fn.__name__} accepted invalid {reason}")


def regression(walk, audit, check_case, driver, numpy):
    row = json.loads(walk)
    keys = ("prompt", "layer", "first", "stop", "capture_sha256")
    case = {key: row[key] for key in keys}
    first = case["first"]
    payload = b64decode(row["payload_b64"]["compact"], validate=True)
    # PG-19 28988, layer 0, length 32,718, group 0. Tile slot 1 holds 159.
    # Head 0 failed its provisional check and completed densely.
    step = 32718 - first - 1
    offset = driver.OUTPUT_BYTES + 2 * step * driver.GROUP.size
    t = driver.GROUP.unpack_from(payload, offset)
    if (t[13], t[6], t[0]) != (159, 1, 1/128):
        raise AssertionError("unexpected regression fixture")
    # PASS is the largest binary32 below 0.05. Its successor requires fallback.
    bits = struct.unpack("<I", struct.pack("<f", driver.PASS))[0]
    above = struct.unpack("<f", struct.pack("<I", bits + 1))[0]
    if not driver.PASS < 0.05 < above:
        raise AssertionError("guard boundary")
    edge = bytearray(payload)
    struct.pack_into("<f", edge, offset + 24*4, above)
    driver.check_telemetry(edge, first)
    struct.pack_into("<f", edge, offset + 24*4, driver.PASS)
    rejects("completion", driver.check_telemetry, edge, first)
    struct.pack_into("<f", edge, offset, driver.PASS)
    struct.pack_into("<f", edge, offset + 6*4, 0.)
    for g in range(2):
        struct.pack_into("<f", edge, offset + g*driver.GROUP.size + 30*4, t[30] - 1)
    driver.check_telemetry(edge, first)  # At equality accept the compact answer.
    if numpy:
        driver.unpack(bytes(edge), first, "compact")
    struct.pack_into("<f", edge, offset + 24*4, above)
    rejects("completion", driver.check_telemetry, edge, first)
    for slot, value, reason in ((13, 159.5, "tile IDs"), (0, 0.04, "completion"),
                                (24, -1., "provisional pressure"), (24, float("nan"), "provisional pressure"),
                                (None, None, "missing repair")):
        changed = bytearray(payload)
        if slot is None:
            # Only this group opened tiles at this step. Erase that wave
            # and update both copies of the across-group repair count.
            if t[31] != 8:
                raise AssertionError("expected a single wave")
            struct.pack_into("<9f", changed, offset + 12*4, *([-1.] * 8), 1.)
            for g in range(2):
                struct.pack_into("<f", changed, offset + g*driver.GROUP.size + 31*4, 0.)
        else:
            struct.pack_into("<f", changed, offset + 4 * slot, value)
        changed = bytes(changed)
        # Keep every link and the corresponding audit entry consistent with
        # the altered FP32 word so only the decision rule catches the error.
        row, record = json.loads(walk), json.loads(audit)
        row["payload_b64"]["compact"] = b64encode(changed).decode()
        digest = sha256(changed).hexdigest()
        for sample in row["samples"]:
            if sample["arm"] == "compact":
                sample["sha256"] = digest
        line = json.dumps(row).encode() + b"\n"
        record["row_sha256"] = sha256(line).hexdigest()
        fields = driver.GROUP.unpack_from(changed, offset)
        record["selected"][step][0] = list(fields[12:20])
        record["checks"][step][0] = fields[20]
        record["pressure"][step][0] = fields[0]
        if numpy:
            import paired_gqa
            paired_gqa.unpack(changed, first, "compact")  # Reproduce the old acceptance.
        rejects(reason, driver.unpack, changed, first, "compact")
        rejects(reason, driver.verify, case, None, None, None, row, 0, 8)
        args = 0, tuple(case.values()), line, json.dumps(record)
        if slot in (13, 0):
            rejects(reason, check_case, *args)
        else:
            check_case(*args)  # The archived checker had no rule for these.
        if slot is None:
            # A rejected query may have no wave and a +inf sentinel.
            sentinel = bytearray(changed)
            struct.pack_into("<f", sentinel, offset + 24*4, float("inf"))
            driver.check_telemetry(sentinel, first)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numpy", action="store_true")
    args = parser.parse_args()
    sys.path.insert(0, str(HERE.parents[1] / "rekv-engineering" / "serving"))
    import checked_gqa as driver

    # check_pairs.py is pinned and runs the full saved audit when loaded.
    portable = runpy.run_path(str(HERE / "check_pairs.py"))
    if driver.PASS != portable["limit"]:
        raise AssertionError("different completion thresholds")
    with gzip.open(HERE / "walks.jsonl.gz") as walks, gzip.open(HERE / "audit.jsonl.gz") as audits:
        run = json.loads(next(walks))["run"]
        next(audits)
        pins = driver.sources(run["sources"])
        if pins != run["sources"] | {"checked_gqa.py": sha256(Path(driver.__file__).read_bytes()).hexdigest()}:
            raise AssertionError("successor source pin")
        rejects("unexpected measured sources", driver.sources, pins)
        if args.numpy:
            import paired_gqa
            if driver.sources(paired_gqa.sources()) != pins or paired_gqa.PASS != driver.PASS:
                raise AssertionError("driver sources or guard")
        for index, line in enumerate(walks):
            row = json.loads(line)
            payload = b64decode(row["payload_b64"]["compact"], validate=True)
            driver.check_telemetry(payload, row["first"])
            if args.numpy:
                for arm in ("raw_split", "compact"):
                    data = b64decode(row["payload_b64"][arm], validate=True)
                    words, trace = driver.unpack(data, row["first"], arm)
                    if words.tobytes() + (b"" if trace is None else trace.tobytes()) != data:
                        raise AssertionError("payload changed")
            if index == 0:
                regression(line, next(audits), portable["check_case"], driver, args.numpy)
    print("Checked compact traces and rejected altered tiles, completions, pressures and missing repair")


if __name__ == "__main__":
    main()

"""Exercise the public length switch through actual calls on both sides of 16K."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from packed import Alias, packed_query, PackedRun
from short_walk import Compiler, matched
from report import E, OLD, lines
from deferred_replay import Encode, Record, Forward, DeferredRun, same
from calibrate import BANK, OFFSETS
from dyadic_index import Writer
from inputs import decode
from lifecycle import grow, trajectory
from replay_paid import phase_for, seed_for


def run(raw, case):
    k, v, windows, _ = trajectory(raw, case)
    targets = tuple(int(ps[i]) for _, _, ps in windows for i in OFFSETS)
    writer = Writer(len(k), BANK.read_bytes(), targets)
    alias = Alias()
    for z, (nominal, qs, pos) in enumerate(windows):
        original = lines(OLD/f"source/{case}-source-{384*z}-{384*(z+1)}.jsonl.gz")
        for t in OFFSETS:
            n = int(pos[t])+1
            old = writer.m
            grow(writer, k, v, n)
            if old != writer.m and n < 16384:
                alias.publish(writer)
            q, phase = decode(qs[t]), phase_for(n-1, targets)
            ref = Record(writer, q, phase, seed_for(n))
            if n < 16384:
                import gzip
                data = json.loads(gzip.decompress((E/f"packed/{case}.json.gz").read_bytes()))
                expected = data["live"][t]
                wire = Compiler(writer, q, phase, ref.tape.complete(writer.m)).enc.finish()
                billed = expected["priced"]
            else:
                expected = original[t]
                wire = Encode(ref, writer, phase).pack.finish()
                billed = expected["deferred_joint_B"]
            source = Forward(wire)
            result = packed_query(writer, alias, q, phase, bit_source=source)
            log = result.log
            assert source.pos == len(wire) and log["joint_plus_source_B"] == billed
            if n < 16384:
                assert isinstance(result, PackedRun)
                matched(ref, result)
                assert sha256(wire).hexdigest() == expected["wire"]
                assert log["traffic"]["K_terms_B"] == expected["k"]
            else:
                assert isinstance(result, DeferredRun)
                same(ref, result)
                assert sha256(wire).hexdigest() == expected["wire_sha256"]
                assert log["traffic"]["address_sha256"] == expected["address_sha256"]
                assert log["output_sha256"] == expected["output_sha256"]
                assert len(alias.parts) == (4 if case == "nested" else 0)
            touched = {i//writer.width for i in result.access.prefix_rows[0]}
            touched.update(int(i)//writer.width for i in result.access.key_rows if i < writer.m)
            skipped = writer.m//writer.width-len(touched)
            if n < 16384:
                assert skipped == 0
            elif case == "pg19-65536" and t in (127, 255):
                assert skipped == {127: 1882, 255: 561}[t]
            print(case, nominal, t, n, type(result).__name__, billed, skipped, flush=True)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("--nested", type=Path)
    a = ap.parse_args()
    run(a.raw, "pg19-65536")
    if a.nested:
        run(a.nested, "nested")

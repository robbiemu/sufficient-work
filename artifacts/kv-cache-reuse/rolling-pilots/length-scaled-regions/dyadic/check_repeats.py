"""Post hoc mark sensitivity on the two interiors. The policy and fitted bank stay fixed."""
from argparse import ArgumentParser
import hashlib
import json
from pathlib import Path

CASE = "pg19-65536"
SEALS = (127, 255)
DRAWS = 32
DEPOSIT = Path(__file__).with_name("evidence")/"replicates"


def trial(w, query, cold, mpfr, offset, j):
    from audit_paid import audit_run
    from issue import Run
    from replay_paid import phase_for, seed_for

    # Choose a distinct deterministic stream outside all primary pilot seeds.
    draw = seed_for(w.n) + (j << 20)
    phase = phase_for(w.n-1, w.targets)
    r = Run(w, query, phase, draw)
    obs, split = audit_run(r, w, cold, mpfr)
    log = r.log
    paid = log["traffic"]
    skipped = 0
    if log["issued"]:
        occupied = {int(i)//w.width for i in r.access.key_rows if i < w.m}
        occupied.update(i//w.width for i in r.access.prefix_rows[0])
        skipped = w.m//w.width-len(occupied)
    assert obs["mpfr_bits"] == 192 and obs["verified_output_words"] == 512
    assert max(log["rms_upper"]) <= .05
    trace = hashlib.sha256(json.dumps(log["attempts"], sort_keys=True).encode()).hexdigest()
    return dict(offset=offset, replicate=j, seed=draw, phase=phase, visible=w.n, issued=log["issued"],
                dense=log["dense_reason"], stops=r.stops, guard=max(log["rms_upper"]),
                observed=max(obs["realized_rms_upper"]), checks=obs["reached_head_levels"],
                joint=paid["joint_B"], eager=log["joint_plus_source_B"], split=split["joint_B"],
                skips=skipped, hit_trace=trace,
                tape=obs["complete_mark_sha256"], output=log["output_sha256"])


def run(raw, mpfr, folder, offsets):
    from calibrate import BANK, OFFSETS
    from dyadic_index import Writer
    from inputs import checksum, decode, history

    q, k, v, pos = history(raw, CASE)
    assert checksum(BANK) == json.loads(BANK.with_name("calibration.json").read_bytes())["bank_sha256"]
    w = Writer(len(k), BANK.read_bytes(), tuple(int(pos[t]) for t in OFFSETS))
    cold = int(pos[0])+1
    folder.mkdir(parents=True, exist_ok=True)
    for t in range(max(offsets)+1):
        n = int(pos[t])+1
        w.append(k[w.n:n], v[w.n:n])
        if t in offsets:
            with (folder/f"extra-{t}-1-{DRAWS}.jsonl").open("x") as out:
                for j in range(1, DRAWS+1):
                    item = trial(w, decode(q[t]), cold, mpfr, t, j)
                    print(json.dumps(item, sort_keys=True, allow_nan=False), file=out, flush=True)
                    print(t, j, item["issued"], item["split"]-item["joint"],
                          item["split"]-item["eager"], item["observed"], flush=True)


def check(folder, offsets):
    seen = set()
    for t in offsets:
        name = f"extra-{t}-1-{DRAWS}.jsonl"
        data = (folder/name).read_bytes()
        if folder != DEPOSIT:
            assert data == (DEPOSIT/name).read_bytes(), name
        rows = [json.loads(line) for line in data.splitlines()]
        assert len(rows) == DRAWS
        for j, r in enumerate(rows, start=1):
            assert (r["offset"], r["replicate"], r["visible"], r["phase"]) == (t, j, 65089+t, 65088+t)
            assert r["seed"] == 2026121117+t-127+j*(1 << 20)
            assert 4 <= r["checks"] <= 20 and 0 <= r["guard"] <= .05 and r["observed"] >= 0
            assert all(len(bytes.fromhex(r[k])) == 32 for k in ("tape", "output", "hit_trace"))
            assert r["tape"] not in seen
            seen.add(r["tape"])
            assert r["issued"] == (r["dense"] is None) and len(r["stops"]) == 4
            if r["issued"]:
                assert all(0 <= stop < 5 for stop in r["stops"])
                assert r["checks"] == sum(stop+1 for stop in r["stops"])
            else:
                assert r["skips"] == 0
            assert 0 <= r["skips"] < (r["visible"]-64)//128*16
            assert 0 < r["joint"] <= r["eager"] and r["split"] > 0
            assert all(r[k] % 128 == 0 for k in ("joint", "eager", "split"))
        joint = [r["split"]-r["joint"] for r in rows]
        priced = [r["split"]-r["eager"] for r in rows]
        totals = (sum(r["checks"] for r in rows), min(priced), max(priced), min(r["skips"] for r in rows))
        expected = {127: (376, 583424, 610432, 1855), 255: (425, 36224, 143360, 480)}
        assert totals == expected[t] and all(r["issued"] for r in rows)
        print("offset", t, "issued", sum(r["issued"] for r in rows), "of", DRAWS,
              "joint savings", min(joint), max(joint), "with source", min(priced), max(priced),
              "max observed", max(r["observed"] for r in rows), "min skipped", min(r["skips"] for r in rows))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, help="verified/raw/smollm3")
    p.add_argument("--mpfr", type=Path)
    p.add_argument("--out", type=Path, help="fresh output directory for a numerical replay")
    p.add_argument("--offsets", type=int, nargs="+", choices=SEALS, default=SEALS)
    args = p.parse_args()
    if not __debug__:
        p.error("use assertions")
    if any((args.raw, args.mpfr, args.out)):
        if not all((args.raw, args.mpfr, args.out)):
            p.error("supply --raw, --mpfr and --out together")
        run(args.raw, args.mpfr, args.out, args.offsets)
    check(args.out or DEPOSIT, args.offsets)

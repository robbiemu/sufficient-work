"""Price the archived static arm over whole histories, explicitly disabling cold publication."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import replay
from summarize import traffic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "receipt", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    captures, manifest, path, out = (p.resolve() for p in (args.captures, args.manifest, args.receipt, args.output))
    primary = json.load(gzip.open(path, "rt"))
    assert primary["manifest_sha256"] == replay.digest(manifest)
    man = json.loads(manifest.read_bytes())
    records, cold = [], []
    with TemporaryDirectory() as name:
        root = Path(name)
        hybrid = root / "hybrid_engine.py"
        subprocess.run(["patch", "-s", "-o", str(hybrid), str(replay.PACKET / "projection/cert_projection.py"),
                        str(replay.PACKET / "hybrid-options.patch")], check=True)
        assert primary["engine_sha256"] == replay.digest(hybrid)
        replay.setup(root)
        import coded_projection as cp
        from replay_join import read_operands

        e = cp.engine
        c = replay.PLAN["candidate"]
        e.RESIDUAL_BITS, e.RESIDUAL_MARGIN = c["residual_bits"], c["residual_margin"]
        e.TAIL_PRIORITY, e.COMPRESS_SPOOL = c["tail_priority"], c["compress_spool"]
        eta = c["budget"]
        e.TARGET = e.ci.down(e.ci.down(.05 - eta) / e.ci.up(1. + eta))
        for spec, case in zip(man["prompts"], primary["cases"]):
            assert spec["id"] == case["prompt"]
            by_key = {(r["group"], r["offset"]): r for r in case["static"]}
            filename = "layer_13.npz"
            q, k, v = read_operands(captures, spec, filename, spec["layer_file_sha256"][filename])
            for original in case["rows"]:
                g, off = original["group"], original["offset"]
                assert not original["fallback"] and not original["retry"]
                if off:
                    static = by_key[g, off]
                    assert not static["fallback"]
                    total = static["total"]
                else:
                    pool, n = original["pool"], original["n"]
                    values = e.decode(v[:n, g])
                    bits, recovered = cp.encode(values[:pool], eta)
                    values[:pool] = recovered
                    fields, cap = e.seal(recovered)
                    row, snapshot = e.execute(e.decode(q[0, 6*g:6*g+6]), e.decode(k[:n, g]), values,
                                              pool, fields, cap, [], False)
                    assert snapshot is None and not row["fallback"]
                    assert row["output_sha"] == original["output_sha256"] and row["mask_sha"] == original["mask_sha256"]
                    assert row["cut"] == original["cutoff"]
                    bill = original["bill"]
                    mask = row["mask"].reshape(-1, 128)
                    sizes = row["compressed_spool"]
                    assert bill["spool_write"] == sizes.sum() and bill["spool_read"] == sizes[mask.any(1)].sum()
                    assert bill["sparse_value"] == cp.bytes_for_mask(bits, mask.ravel()) + 256*(n-pool)
                    assert bill["snapshot_read"] == 0
                    total = original["candidate"] - bill["snapshot_write"] - bill["feature_staging"]
                    cold.append(dict(history=spec["id"], group=g, candidate=original["candidate"], static=total,
                                     publication=bill["snapshot_write"], staging=bill["feature_staging"],
                                     mask_sha256=row["mask_sha"], output_sha256=row["output_sha"]))
                records.append(dict(workload=spec["workload"], context=spec["nominal_context"], n=original["n"],
                                    shared=original["candidate"], full=original["full_coded"], static=total))
    assert len(cold) == 24 and len(records) == 264
    summary = {w: {k: traffic([r for r in records if r["workload"] == w], *arms) for k, arms in
                   (("static_vs_full", ("static", "full")), ("shared_vs_static", ("shared", "static")))}
               for w in ("pg19", "ruler")}
    out.write_text(json.dumps(dict(receipt_sha256=replay.digest(path), source_sha256=replay.digest(Path(__file__)),
                                   cold=cold, workloads=summary), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

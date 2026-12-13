"""Independent check of paired source prices and hashes.

Use after audit.py. The optional BF16 reconstruction in native.py computes lanes.json
from eager draws alone, with no deferred reader or source replay inputs.
"""
import argparse
import gzip
import json
from pathlib import Path

from audit import ROOT, CASES, OFFSETS, DETAIL, SIZES, load, sha, same


def read(folder, stem):
    plain = folder / (stem+".jsonl")
    return plain.read_bytes() if plain.is_file() else gzip.decompress(plain.with_suffix(".jsonl.gz").read_bytes())


def checked_rows(reader, source, name, raw, main, lanes, summary, detail):
    data = read(source, name)
    assert sha(data) == summary["jsonl_sha256"][name]
    rows = [json.loads(x) for x in data.splitlines()]
    assert len(rows) == len(main) == 384
    serial = []
    case = name.partition("-source")[0]
    for j, (r, a) in enumerate(zip(rows, main)):
        assert r["issued"] is bool(a["issued"]) and r["offset"] == j
        same({k: a[k] for k in ("nominal", "visible", "proposals", "output_sha256")}, r)
        assert r["seed"] == 2026121117 + a["visible"] - 65216
        eager = a["random_bits"]
        full, partial, gap = r["full"], r["partial"], r["gap_bits"]
        assert min(full, partial, gap) >= 0 and full+partial == a["proposals"]
        tail = r["mark_bits"] - 8*partial - 64*full
        assert tail >= 0 and tail%32 == 0 and gap%64 == 0
        bits = 64*(-(-(gap+r["mark_bits"])//64))
        assert bits == r["deferred_bits"] <= r["eager_bits"] == eager
        assert gap + a["proposals"]*64 <= eager
        price = 128*(-(-bits//1024))
        assert a["joint_B"]+price == r["deferred_joint_B"] <= a["with_source_B"]
        if j in OFFSETS:
            tag = f"{case}-{a['nominal']}-{j}-source.json"
            original = load(source/tag)
            detail[tag] = sha((source/tag).read_bytes())
            assert original["row"] == r and original["source"] == raw["source"]
            assert original["bank"] == sha((reader/"prefill-bank.bin").read_bytes())
            bill = original["receipt"]
            same(dict(source="external-getrandbits", entropy_calls=bits//64, random_bits=bits,
                      unused_reservoir_bits=bits-r["mark_bits"]-gap, requires_dense=False,
                      entropy_failures=0, precision_exits=0, gap_retries=0, mark_interval_calls=full+partial,
                      mark_bits=r["mark_bits"], gap_bits=gap, proposals=full+partial), bill)
        trace = r.pop("trace_sha256")
        assert len(bytes.fromhex(trace)) == 32
        if case != "nested" and j in OFFSETS+DETAIL.get(case, []):
            ref = load(reader/"evidence"/f"{case}-{j}.json")["reader"]
            assert r["address_sha256"] == ref["traffic"]["address_sha256"]
            assert trace == sha(json.dumps(ref["attempts"], sort_keys=True).encode())
        serial.append(json.dumps(r, sort_keys=True, separators=(",", ":"))+"\n")
        r.update(joint_B=a["joint_B"], eager_B=a["with_source_B"], source_lines_B=price,
                 split_B=a["split_joint_B"])
    receipt = lanes[name]
    assert receipt["calls"] == len(rows) and receipt["rows_sha256"] == sha("".join(serial).encode()), name
    for k in receipt.keys()-{"calls", "rows_sha256"}:
        assert receipt[k] == sum(r[k] for r in rows)
    return rows


def measures(rows, report):
    total = {key: sum(r[key] for r in rows) for key in report["total"]}
    p = {key: sorted((r[key] for r in rows), reverse=True)[len(rows)//20] for key in total}
    same(dict(calls=len(rows), less_source=sum(r["eager_bits"]>r["deferred_bits"] for r in rows),
              dense=sum(not r["issued"] for r in rows), cheaper_than_split=sum(
                  r["split_B"]>r["deferred_joint_B"] for r in rows),
              unchanged_bill=sum(r["source_lines_B"]+r["joint_B"]==r["eager_B"] for r in rows),
              p95=p, total=total), report)
    return dict(**report, saving_B=total["split_B"]-total["deferred_joint_B"],
                deferred_roundup_bits=total["deferred_bits"]-total["gap_bits"]-total["mark_bits"],
                extra_bits_over_one_word=total["mark_bits"]-8*total["partial"]-64*total["full"],
                eager_source_B=total["eager_B"]-total["joint_B"],
                dense_source_B=sum(r["source_lines_B"] for r in rows if not r["issued"]))


def accounting(rows, prior, metrics):
    b = prior["lifecycle"]
    assert len(rows) == prior["query"]["calls"] == metrics["calls"]
    assert b["query_incl_norm_B"] == metrics["total"]["joint_B"] + len(rows)*128
    assert b["split_query_incl_norm_B"] == metrics["total"]["split_B"] + len(rows)*128
    assert b["source_lines_B"] == metrics["eager_source_B"]
    after = b["fused_B"]+metrics["total"]["source_lines_B"]
    return dict(fused_B=b["fused_B"], eager_B=b["fused_with_source_B"],
                deferred_B=after, split_B=b["split_fused_B"])


def check(reader, folder, primary, native, lanes_path, prior):
    checked = load(prior)
    raw, lanes = load(native), load(lanes_path)
    assert sha(native.read_bytes()) == checked["native_sha256"]
    assert sha((primary/"summary.json").read_bytes()) == checked["summary_sha256"]
    summary = load(folder/"summary.json")
    assert lanes.keys() == summary["jsonl_sha256"].keys() and len(lanes) == 9
    out = dict(cases={}, nested_windows={}, detail_sha256={},
               summary_sha256=sha((folder/"summary.json").read_bytes()),
               independent_sha256=sha(lanes_path.read_bytes()), main_receipt_sha256=sha(prior.read_bytes()))
    separate = []
    for case in [*CASES, "nested", "six_separate"]:
        if case == "six_separate":
            rows = separate
            result = measures(rows, summary[case])
            b = accounting(rows, checked[case], result)
        else:
            end = 1152 if case=="nested" else 384
            data = read(primary, f"{case}-0-{end}")
            assert sha(data) == raw[case]["jsonl_sha256"]
            main = [json.loads(line) for line in data.splitlines()]
            rows = []
            for j in range(0, end, 384):
                name = f"{case}-source-{j}-{j+384}"
                run = checked_rows(reader, folder, name, raw[case], main[j:j+384], lanes, summary,
                                   out["detail_sha256"])
                rows.extend(run)
                if case == "nested":
                    n = str(SIZES[j//384])
                    out["nested_windows"][n] = measures(run, summary["nested_windows"][n])
                else:
                    separate.extend(run)
            result = measures(rows, summary["histories"][case])
            b = accounting(rows, checked["cases"][case], result)
            assert b == summary["lifecycle"][case]
        out["cases"][case] = dict(query=result, lifecycle=b, fused_saving_B=b["split_B"]-b["deferred_B"])
    assert len(separate) == 2304 and len(out["detail_sha256"]) == 36
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reader", type=Path, default=ROOT.parent.parent)
    parser.add_argument("--walk", type=Path)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--native", type=Path, default=ROOT/"native.json")
    parser.add_argument("--lanes", type=Path, default=ROOT/"lanes.json")
    parser.add_argument("--prior", type=Path, default=ROOT/"receipt.json")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    verified = check(args.reader, args.source or args.reader/"evidence/source",
                     args.walk or args.reader/"evidence/walk", args.native, args.lanes, args.prior)
    if args.out:
        args.out.write_text(json.dumps(verified, indent=2, sort_keys=True, allow_nan=False)+"\n")
    else:
        assert verified == load(ROOT/"source.json")
    for case, record in verified["cases"].items():
        stats = record["query"]
        print(case, stats["calls"], stats["total"]["source_lines_B"], stats["p95"]["deferred_joint_B"],
              stats["cheaper_than_split"], record["fused_saving_B"])


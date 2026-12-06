"""Isolate live selection by giving both readers the same fixed fallbacks."""

from argparse import ArgumentParser
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))

from report_access import read


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("ledger",type=Path)
    args = cli.parse_args()
    data = json.loads(args.ledger.read_text())
    paths = [*args.ledger.parent.glob("checked-0-0.jsonl"),
             *args.ledger.parent.glob("checked-0-0.jsonl.gz")]
    if len(paths)!=1:
        cli.error("the ledger directory must contain one active-profile receipt")
    active = read(paths[0])
    result = {}
    for scope in ("pg19","ruler","all"):
        rows = [row for row in active if scope=="all" or row["id"][0].startswith(scope)]
        result[scope] = {}
        decisions = sum(row["live_decisions"]["A_batch8"] for row in rows)
        for key in ("resident","equal_commands","comparator_commands_free","wide_spills"):
            report = data[scope][key]
            sliced = [cell for name,cell in report["cells"].items() if name.split("/")[1:]==["0","0"]]
            own = sum(cell["reader"] for cell in sliced)
            matched = sum(cell["fixed"] for cell in sliced)
            wider = sum(cell["best_aperture_bytes"] for cell in sliced)
            assert own>0 and matched>0 and wider>0
            # Use each fixed comparator's best chosen fallback in both arms.
            # The common bill can be large but cancels in the paired difference.
            other = sum(cell["best_aperture_bytes"] for name,cell in report["cells"].items()
                        if name.split("/")[1:]!=["0","0"])
            result[scope][key] = {
                "active_rows":len(rows), "live_decisions":decisions,
                "active_reader_bytes":own, "active_matched_fixed_bytes":matched,
                "active_widest_fixed_portfolio_bytes":wider,
                "shared_fallback_reader_bytes":own+other,
                "shared_fallback_fixed_bytes":wider+other,
                "saving_with_shared_fallback":wider-own,
                "saving_with_extra_256_bytes_per_decision":wider-own-decisions*256,
            }
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    main()

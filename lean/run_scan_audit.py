"""Run the pinned scan audit with the later Hadamard research modules loaded."""

from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parent


def main():
    # The scan edition pins its audit and original import graph by SHA-256.
    # Add imports in memory so its directory checks and axiom audit cover both.
    source = (ROOT / "CheckScanAxioms.lean").read_text(encoding="utf-8")
    header, body = source.split("\n", 1)
    if header != "module":
        raise SystemExit("Expected the pinned scan audit to begin with 'module'")
    manifest = (ROOT / "SCAN-SHA256SUMS").read_text(encoding="utf-8")
    pinned = {line.split(maxsplit=1)[1] for line in manifest.splitlines()}
    extra = [
        ".".join(path.relative_to(ROOT).with_suffix("").parts)
        for path in sorted((ROOT / "WalshSigns/Research").rglob("*.lean"))
        if path.relative_to(ROOT.parent).as_posix() not in pinned
    ]
    imports = "".join(f"import all {name}\n" for name in extra)
    subprocess.run(["lake", "--wfail", "build", "WalshSigns.Scan.Product",
                    "WalshSigns.Scan.Replay", "WalshSigns.Scan.Packing.Replay",
                    "WalshSigns.Research.RectangularTrades", "KVReads.AxiomAudit",
                    *extra], cwd=ROOT, check=True)
    subprocess.run(["lake", "env", "lean", "-DwarningAsError=true", "--stdin"],
                   input=header + "\n" + imports + body, encoding="utf-8", cwd=ROOT, check=True)


if __name__ == "__main__":
    main()

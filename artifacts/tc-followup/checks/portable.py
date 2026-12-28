"""Self-contained mathematical checks for the small reading copy."""
from pathlib import Path
import sys

import verify as v

CHECKS = (
    "probes/known-order", "reviews/known-order", "reviews/known-lower",
    "probes/rank-policy", "reviews/rank-policy", "reviews/probes", "reviews/front-page",
    "interfaces/thresholds", "reviews/gap-count", "reviews/vector",
    "../tc-overnight/c4/independent",
    "reviews/bit", "axes/weighted-global", "reviews/weighted-global",
    "reviews/dependence-article", "fixed-menu", "address-bit",
)


def main():
    v.require(__debug__ and sys.version_info>=(3,11), "use Python 3.11+ with assertions")
    manifest = v.ROOT/"REVIEW.sha256"
    if manifest.is_file():
        seen = set()
        for line in manifest.read_text().splitlines():
            m = v.LINE.fullmatch(line)
            v.require(m, "invalid reading index")
            expected, name = m.groups()
            v.require(not Path(name).is_absolute(), name)
            p = v.ROOT/name
            v.require(p not in seen and not p.is_symlink(), name)
            v.require(p.resolve().is_relative_to(v.ROOT) and p.is_file(),name)
            v.require(v.digest(p)==expected,name)
            seen.add(p)
        v.require(Path(__file__).resolve() in seen, "wrong reading copy")
        print("reading copy entries",len(seen),flush=True)
    else:
        v.integrity()
    for name in ("pr-opening", "front-page", "fixed-menu", "address-bit"):
        v.verify_sum(v.X/"reviews"/name/"inputs.sha256")
        v.verify_sum(v.X/"reviews"/name/"SHA256SUMS")
    v.check("probes/known-lower/check.py")
    for name in CHECKS:
        v.check(name+"/check.py", name+"/check.txt")
    print("Portable checks passed.")


if __name__=="__main__":
    main()

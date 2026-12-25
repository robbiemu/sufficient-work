"""Time one offline report from receipt files, including interpreter startup."""
from pathlib import Path
import json
import resource
import subprocess
import sys
import time

root = Path(__file__).resolve().parent.parent
if not __debug__:
    raise RuntimeError("assertions required")
if (Path.cwd() != root or sys.argv[1] not in
    ("provenance", "selection", "layer_report", "profile_summary",
     "timing", "mix_report", "four_report", "four_profile", "explanation")):
    raise ValueError("run a named offline report from the artifact root")
argv = [sys.executable, "-B", f"t/{sys.argv[1]}.py", *sys.argv[2:]]
start = time.perf_counter()
subprocess.run(argv, check=True)
elapsed = time.perf_counter() - start
r = resource.getrusage(resource.RUSAGE_CHILDREN)
print(json.dumps(dict(script=argv[2], arguments=argv[3:], python=sys.version.split()[0],
                      platform=sys.platform, wall_s=elapsed, user_s=r.ru_utime, sys_s=r.ru_stime,
                      peak_rss_bytes=r.ru_maxrss if sys.platform=="darwin" else 1024*r.ru_maxrss),
                 sort_keys=True, allow_nan=False), file=sys.stderr)

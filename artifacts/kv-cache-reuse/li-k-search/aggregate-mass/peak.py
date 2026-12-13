"""Run a panel entry point in a fresh interpreter and report whole-process Linux peak RSS."""
import json
from pathlib import Path
import platform
import resource
import sys

path=Path(sys.argv.pop(1))
import panel
panel.main()
path.write_text(json.dumps({"linux_process_peak_RSS_KiB":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           "python":platform.python_version(),"kernel":platform.release(),
                           "includes_capture_baseline_validation_writers_readers_and_dense_observers":True},
                          sort_keys=True,indent=2)+"\n")

"""Freeze the historical inputs and all execution/accounting code before native capture."""
import datetime
import os
from pathlib import Path
import platform
import subprocess
import sys
import zlib

import numpy as np

import operators  # resolve the complete in-repository operator import set
from schedule import HERE, LAYERS, OLD, OLD_MANIFEST, SEARCH, file_sha, save


def manifest(name, paths):
    lines = sorted((os.path.relpath(p,HERE),file_sha(p)) for p in set(paths))
    output = HERE/name
    output.write_text("".join(f"{h}  {p}\n" for p,h in lines))
    return file_sha(output)


def main():
    assert not (HERE/"registration.json").exists() and not (HERE/"capture").exists()
    assert file_sha(OLD/"manifest.json") == OLD_MANIFEST
    pinned = {"finer-cap/SHA256SUMS":"e66d0ae177b8f313cbeaca1b3b973dad5a7f79fe19c48e69c84343ad95c68e20",
              "finer-cap/evidence.sha256":"7d8341e04cd15fddbbf88f1e33fc0d5b1f5199b5e7467b1d79853ea41afa8225",
              "append-fine/SHA256SUMS":"81fca7cc3f0b4166736914b35ee03d56e15af54bc7ee2df17b0cd644ee8ea20b",
              "review/append-fine/SHA256SUMS":"a2c0b28a2a539b38834b8b017ad308a24e081935f89d64bb818a7da6556e4bbf"}
    for key,h in pinned.items():
        assert file_sha(SEARCH/key) == h
    deps = {SEARCH/k for k in pinned}
    for mod in list(sys.modules.values()):
        target = getattr(mod,"__file__",None)
        if target:
            path = Path(target).resolve()
            if path.is_relative_to(SEARCH) and not path.is_relative_to(HERE):
                deps.add(path)
    for name in ("decode-workload/capture.py","decode-workload/protocol.py","decode-workload/plan.md",
                 "decode-workload/capture.sha256","review/decode-workload/native.py","review/decode-workload/native.json",
                 "review/append-fine/full_issuer.py","review/append-fine/controls.py","review/decode-workload/directories.py",
                 "review/key-codecs/check.py","review/key-codecs/planes.c","small-scratch/projection.c",
                 "aggregate-mass/panel.py","aggregate-native/capture/text-sources.json","aggregate-native/capture/cpython-v3.12.0.txt",
                 "aggregate-native/capture/sources/Lib/ast.py","aggregate-native/capture/sources/Lib/asyncio/base_events.py",
                 "finer-cap/dependencies.sha256","finer-cap/policy.sha256","finer-cap/calls.csv","finer-cap/lifecycle.csv",
                 "finer-cap/README.md","finer-cap/summary.json","append-fine/dependencies.sha256","append-fine/policy.sha256",
                 "review/append-fine/inputs.sha256","review/decode-workload/SHA256SUMS",
                 "review/root-aggregate-controls/full_key_codecs.py"):
        deps.add(SEARCH/name)
    for entry in (SEARCH/"finer-cap"/"dependencies.sha256").read_text().splitlines():
        _, name = entry.split("  ",1)
        path = (SEARCH/"finer-cap"/name).resolve()
        if path.suffix in (".py",".c"):
            deps.add(path)
    for layer in LAYERS:
        for name in (f"finer-cap/results/receipt-{layer:02}.json",f"finer-cap/results/writer-{layer:02}.json",
                     f"append-fine/results/receipt-{layer:02}.json",f"append-fine/results/writer-{layer:02}.json",
                     f"review/append-fine/full-issuer-{layer:02}.json",f"review/decode-workload/backing-{layer:02}.json"):
            deps.add(SEARCH/name)
    deps.update([OLD/"manifest.json",OLD/"input-ids.npy",*(OLD/f"layer-{l:02}.npz" for l in LAYERS)])
    policy = {HERE/k for k in ("plan.md","capture_boundary.py","schedule.py","operators.py","fixture_io.py",
                               "fine_calls.py","full_calls.py","account_boundary.py","old_smoke.py","register.py")}
    save(HERE/"registration.json",{
        "registered_at_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "phase":"Before new continuation capture, any new native writer or any new cold result. One old sealed coordinate was used for the adapter regression.",
        "git_revision_at_registration":subprocess.check_output(["git","rev-parse","HEAD"],cwd=HERE,text=True).strip(),
        "manifest_path_base":"seal-boundary directory, including historical paths beginning ../",
        "prior_capture_manifest_sha256":OLD_MANIFEST,"prior_seals":pinned,
        "old_smoke_sha256":{k:file_sha(HERE/("smoke-"+k+".json")) for k in ("fine","full")},
        "dependencies_sha256":manifest("dependencies.sha256",deps),"policy_sha256":manifest("policy.sha256",policy),
        "plan_sha256":file_sha(HERE/"plan.md"),"python":platform.python_version(),"numpy":np.__version__,
        "zlib_runtime":zlib.ZLIB_RUNTIME_VERSION})


if __name__ == "__main__":
    main()

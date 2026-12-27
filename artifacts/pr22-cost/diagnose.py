"""One-layer negative control. Leave the outer 16 GiB limit and system guard intact."""
from types import SimpleNamespace
from pathlib import Path
import os
import resource
import sys

from night_guard import poll
from stream_capture import Ledger, run, write_json

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    poll(force=True)
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    assert soft == hard == 16 << 30 and os.nice(0) >= 15
    assert os.environ["CUDA_VISIBLE_DEVICES"] == "" and os.environ["HF_HUB_OFFLINE"] == "1"
    core, ceiling, attempt = map(int, sys.argv[1:])
    assert ceiling in (8,16) and attempt >= 5
    assert core in os.sched_getaffinity(0)
    os.sched_setaffinity(0, {core})
    resource.setrlimit(resource.RLIMIT_AS, (ceiling << 30, hard))
    clock = Ledger()
    run(SimpleNamespace(model="qwen7",cohort="prior",attempt=attempt,check_prior=False,
                        resume=False,stop_after=1),clock)
    from capture import torch
    assert os.sched_getaffinity(0) == {core}
    stat = dict(attempt=attempt, cpu=core, gib=ceiling, peak_kib=resource.getrusage(
        resource.RUSAGE_SELF).ru_maxrss, precision=torch.get_float32_matmul_precision(),
        omp=torch.get_num_threads(), interop=torch.get_num_interop_threads(),
        torch=torch.__version__, blas=sorted({Path(row.split()[-1]).name
        for row in Path("/proc/self/maps").read_text().splitlines()
        if "blas" in row.lower() and ".so" in row}))
    print(stat)
    write_json(Path(f"receipts/diagnostic-{attempt}.json"),stat)
    poll(force=True)

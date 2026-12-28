"""Read and authenticate the stored numerical receipts. Standard library only."""
from hashlib import sha256
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = (
    "tc-overnight/checks/night_guard.py",
    "tc-overnight/checks/one_cpu.sh",
    "tc-overnight/shared/dyadic.py",
    "tc-overnight/shared/loss_sketch.py",
    "tc-overnight/shared/frontier.py",
    "tc-overnight/t/night_data.py",
    "tc-overnight/t/make_panels.py",
    "tc-overnight/shared/capture_shared.py",
    "tc-followup/worker/compat.py",
    "tc-followup/worker/get_extra.py",
    "tc-followup/calibration/repair.py",
    "tc-followup/calibration/repair.cpp",
    "tc-followup/calibration/tiles.cpp",
    "tc-followup/calibration/int_products.py",
    "tc-followup/calibration/centers.py",
    "tc-followup/calibration/block_search.py",
    "tc-followup/plans/qwen-pins.json",
    "tc-followup/plans/transfer.json",
)
SOURCES = {Path(s).name: HERE.parent/s for s in OLD}


def read(path):
    buf = path.read_bytes()
    data = gzip.decompress(buf) if path.name.endswith(".gz") else buf
    return json.loads(data), sha256(buf).hexdigest()


def script(name, attempt=None):
    """Recover the earlier capture revisions for the interrupted 8 GiB attempts."""
    assert name == Path(name).name
    path = SOURCES.get(name, HERE/name)
    if name == "stream_capture.py" and attempt in (91,92):
        lines = path.read_bytes().splitlines(keepends=True)
        for i,j in ((389,389),(142,145),(6,6)):
            del lines[i-1:j]
        if attempt == 91:
            del lines[81:88]
        v = b"".join(lines)
        v = v.replace(b'one_cpu16.sh', b'one_cpu.sh')
        v = v.replace(b'"memory.md", "one_cpu.sh", ', b'')
        v = v.replace(b'assert resource.getrlimit(resource.RLIMIT_AS)[0] == 16',
                      b'assert 0 < resource.getrlimit(resource.RLIMIT_AS)[0] <= 8')
        assert sha256(v).hexdigest() == {
            91:"2c9449fccb617f7d3497621e7bf94c7da313a6f2839096dc7e6a66a6f9efc7b8",
            92:"63ea8f59b59e514eb4534dfa6001eb4675383fcf19599111018ffafedd638cf2"}[attempt]
        return v
    return path.read_bytes()


def check_files(pins, attempt=None):
    for name, digest in pins.items():
        assert sha256(script(name,attempt)).hexdigest() == digest, name


def capture(root, model, population, number=None):
    j = (8 if model == "qwen7" else 1) if number is None else number
    entry, digest = read(root/f"{model}-{population}-{j}.json")
    assert (entry["model"],entry["cohort"],entry["attempt"]) == (model,population,j)
    check_files(entry["scripts"], j)
    assert sum(entry["ns"].values()) == entry["total_ns"]
    if model == "qwen" and population == "prior":
        assert entry["banks"] == json.loads(script("qwen-pins.json"))["validation"]
    if model == "qwen7":
        meta = json.loads(script("qwen7.json"))
        assert meta["revision"] == entry["revision"]
        assert all(entry["checkpoint_pins"][k] == v[1] for k,v in meta["files"].items())
    return entry, digest


def admission(root):
    import admission as gate
    for j in (1,91,92,93,94):
        capture(root,"qwen","prior",j)
    for j in (3,8,9):
        capture(root,"qwen7","prior",j)
    for j in (8,9):
        capture(root,"qwen7","refresh",j)
    ready, _ = read(root/"admission.json")
    check_files(ready.pop("sources"))
    assert ready == gate.check(root)
    return ready

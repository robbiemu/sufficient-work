"""Re-fit the public bank with all non-prefill fields removed, using one CPU thread."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

packet, capture, tokens = map(Path, sys.argv[1:])
sys.path.insert(0, str(packet))
import calibrate as c

spec = Path("artifacts/kv-cache-reuse/rolling-generalization/capture-manifests/raw/smollm3/pg19-65536/manifest.json")
ids = np.load(tokens, allow_pickle=False)
sha = lambda a: hashlib.sha256(a.tobytes()).hexdigest()
assert sha(ids) == json.loads(spec.read_bytes())["prefill_sha256_le_u32"] and len(ids) == 65088
info = json.loads((packet / "calibration.json").read_bytes())
bank = (packet / "prefill-bank.bin").read_bytes()
assert hashlib.sha256(bank).hexdigest() == info["bank_sha256"]
assert c.fit(capture)[0] == bank and c.CONTROL == info["control_sha256"]
with np.load(capture, allow_pickle=False) as f:
    k, pre = f["k"][:65024], f["pre"]
assert sha(k) == info["prefill_K_sha256"] and sha(pre) == info["prefill_Q_sha256"]
assert pre.shape == (len(ids[::16]), 4, 128)
with tempfile.TemporaryDirectory() as scratch:
    reduced = Path(scratch) / "reduced.npz"
    np.savez(reduced, pre=pre, k=k)
    # The original loader verifies the entire CUDA container's digest. Substitute
    # only the digest here, preserving the fit code and the frozen bank comparison.
    c.CONTROL = hashlib.sha256(reduced.read_bytes()).hexdigest()
    assert c.fit(reduced)[0] == bank
print(json.dumps(dict(bank=info["bank_sha256"], prefill=sha(ids), pre=sha(pre), k=sha(k),
                      control=info["control_sha256"], stripped_refit=True), sort_keys=True))

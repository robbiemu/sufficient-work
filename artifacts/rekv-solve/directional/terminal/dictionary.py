"""Initial-only retrieval stress control trained on pinned development prompts."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from compact_state import J

SHA = "edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a"


def fit(home):
    home = Path(home)
    raw = (home / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("wrong dictionary training panel")
    manifest = json.loads(raw)
    rows = []
    for index in (0, 1, 4, 5):
        prompt = manifest["prompts"][index]
        capture = home / prompt["id"] / "layer_00.npz"
        with J.verified_layer(capture, prompt["layer_file_sha256"]) as arrays:
            rows.append(arrays["v"][:prompt["prefill_length"], 0])
    return J.expand_bf16(np.unique(np.concatenate(rows), axis=0))


def predict(words,vt):
    flat=vt.reshape(-1,128)
    sigma=words.std(axis=0)[:14]
    db=cKDTree(words[:,:14]/sigma)
    q=flat[:,:14]/sigma
    _,ind=db.query(q,k=3,eps=.05)
    pred=flat.copy()
    known=np.zeros(len(q),bool)
    tol=(vt.max(axis=1)-vt.min(axis=1))*(.50001/15)
    for ix in range(3):
        x=words[ind[:,ix]]
        ok=np.all(np.abs((x-flat).reshape(vt.shape))<=tol[:,None,:],axis=2).reshape(-1)
        pred[ok]=x[ok]
        known|=ok
    return pred.reshape(vt.shape),known

"""Test the post-save hook with small, invented records only."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from night_four_advice import complete

with TemporaryDirectory() as scratch:
    root = Path(scratch).resolve()
    prior = dict(idx=0, subject="test")
    path = root/"final-00.json"
    path.write_text(json.dumps(prior))
    p = root/"four-00.json"
    row = dict(idx=0, subject="test", canonical=sha256(path.read_bytes()).hexdigest())
    called = []

    def save(target, z):
        assert not target.exists()
        target.write_text(json.dumps(z))
        called.append("save")

    def release(old):
        assert json.loads(p.read_bytes()) == row and prior == old
        called.append("release")

    complete(save, release)(p, row)
    assert called == ["save", "release"]

    for name, z in [(p, dict(row, canonical="0"*64)), (p, dict(row, subject="other")),
                    (p, dict(row, idx=1)), (path, row)]:
        try:
            complete(lambda d, x: None, release)(name, z)
        except AssertionError:
            assert called == ["save", "release"]
        else:
            raise RuntimeError("bad link accepted")

    try:
        complete(save, release)(p, row)
    except AssertionError:
        assert called == ["save", "release"]
    else:
        raise RuntimeError("released despite save failure")
    assert json.loads(p.read_bytes()) == row and json.loads(path.read_bytes()) == prior
    print("post-save release, four bad links and one failed save checked")

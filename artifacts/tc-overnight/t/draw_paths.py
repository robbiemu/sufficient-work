"""Draw once, before seeing four-query results. Replays read the saved file."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
from secrets import SystemRandom
from time import perf_counter


def main():
    folder = Path(__file__).resolve().parents[1]/"plans"
    plan, primary = folder/"query-paths.md", folder/"draws.json"
    dest = folder/"query-draws.json"
    assert __debug__ and not dest.exists() and not (folder.parent/"t/four").exists()
    pin = sha256(plan.read_bytes()).hexdigest()
    assert pin == "841420be386f53cd35df99b308fb4f5e1deb99a7af82b3b94d01c69469c4c22d"
    assert sha256(primary.read_bytes()).hexdigest() == "b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec"
    names = json.loads(primary.read_bytes())["final"]
    assert len(set(names)) == len(names) == 26
    start = perf_counter()
    rng = SystemRandom()
    indices = {name:rng.sample(range(64),64) for name in names}
    dt = perf_counter()-start
    result = dict(dt=dt,utc=datetime.now(timezone.utc).isoformat(),plan=pin,
                  source=sha256(Path(__file__).read_bytes()).hexdigest(),indices=indices)
    with dest.open("x") as f:
        print(json.dumps(result,sort_keys=True,allow_nan=False),file=f)
    print(result["utc"], dt, sha256(dest.read_bytes()).hexdigest())


if __name__=="__main__":
    main()

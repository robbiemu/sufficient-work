"""Release this run's private candidate pages after each saved supplement."""
from hashlib import sha256
import json
from pathlib import Path
from night_advice import advise

DRIVER = sha256(Path(__file__).read_bytes()).hexdigest()


def complete(save, release):
    def after_receipt(dest, result):
        save(dest, result)
        i = result["idx"]
        assert type(i) is int and 0 <= i < 26
        assert dest.name == f"four-{i:02d}.json" and dest.is_file()
        assert dest.resolve(strict=True) == Path.cwd()/dest
        old = dest.with_name(f"final-{i:02d}.json")
        assert old.resolve(strict=True) == Path.cwd()/old
        raw = old.read_bytes()
        assert sha256(raw).hexdigest() == result["canonical"]
        prior = json.loads(raw)
        assert prior["idx"] == i and prior["subject"] == result["subject"]
        release(prior)
    return after_receipt


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    import night_four as four
    print("after_four", DRIVER, flush=True)
    four.dump = complete(four.dump, advise)
    four.main()


if __name__ == "__main__":
    main()

"""Use the verified paired driver. Flush only its private tapes after writes."""
import os
import warnings

import night_resume as paired
from night_data import digest

DRIVER = digest(__file__)


class FlushedTape(paired.FileTape):
    def store(self, full):
        super().store(full)
        for stream in self.streams:
            stream.flush()
            os.fdatasync(stream.fileno())
            os.posix_fadvise(stream.fileno(),0,0,os.POSIX_FADV_DONTNEED)


def measure(model, enc, first):
    result,h,f = paired.measure(model,enc,first)
    result["flush"] = DRIVER
    return result,h,f


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    warnings.filterwarnings("error",message="mkldnn_matmul failed.*")
    base = paired.FOLDER
    base.mkdir(exist_ok=True,mode=0o700)
    assert base.resolve()==base and not base.stat().st_mode & 0o077
    paired.FileTape = FlushedTape
    paired.engine.measure = measure
    paired.engine.dump = paired.complete
    paired.engine.main()

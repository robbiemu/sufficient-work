"""Release clean file-cache pages for this run's private Qwen7 weight copies only."""
from pathlib import Path
import json
import os
import stat

from night_guard import poll

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    poll(force=True)
    folder = Path("inputs/qwen7")
    assert folder.resolve() == Path.cwd() / folder and not folder.is_symlink()
    pins = json.loads(Path("scripts/qwen7.json").read_bytes())
    for name, (size, _) in pins["files"].items():
        if name.endswith(".safetensors"):
            assert Path(name).name == name
            fd = os.open(folder/name, os.O_RDONLY | os.O_NOFOLLOW)
            try:
                info = os.fstat(fd)
                assert info.st_uid == os.getuid() and info.st_nlink == 1
                assert stat.S_ISREG(info.st_mode) and info.st_size == size
                os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
            finally:
                os.close(fd)
            poll()

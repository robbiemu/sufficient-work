"""Check score equivalence and the intended per-file writes on tiny fixtures."""
from unittest.mock import patch
import os
import runpy
from pathlib import Path

import night_flush as f


def sync(fd):
    os.fsync(fd)
    touched.append((fd,os.lseek(fd,0,os.SEEK_CUR)))


def evict(fd,offset,length,advice):
    assert (offset,length,advice)==(0,0,os.POSIX_FADV_DONTNEED)
    assert touched[-1] == (fd,os.lseek(fd,0,os.SEEK_CUR))
    seen.append(touched[-1])


if __name__=="__main__":
    touched,seen = [],[]
    with (patch.object(os,"posix_fadvise",evict,create=True),
          patch.object(os,"fdatasync",sync,create=True),
          patch.object(os,"POSIX_FADV_DONTNEED",4,create=True),
          patch.object(f.paired,"FileTape",f.FlushedTape)):
        runpy.run_path(str(Path(__file__).with_name("test_resume.py")),run_name="__main__")
    assert len(touched)==16*24 and touched==seen
    assert all(touched[i][1]<touched[i+24][1] for i in range(15*24))
    print("384 flushed payloads and matching private file advice calls")

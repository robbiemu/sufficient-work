"""Shared original-word, append-I/O and directed-arithmetic dependencies."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "append-fine"
sys.path.insert(0, str(PREVIOUS))
from frozen import (KINDS, LAYERS, LEAF, LINE, MANIFEST, OLD, POSITIONS, ROW,
                    account, aligned, digest, file_sha, gate, load_json, p, save,
                    screen, validate)
from experiment import PaidRows, allocation
from fine_archive import (END, FRAME, MAX_COUNT, ROOT, SLOTS, FormatError,
                          line_size, put, read_at, require)

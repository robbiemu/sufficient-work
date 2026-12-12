"""Pinned upstream inputs and unchanged arithmetic operators."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parent
OLD = SEARCH / "decode-workload"
REVIEW = SEARCH / "review" / "decode-workload"
MANIFEST = "8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913"

sys.path.insert(0, str(OLD))
from protocol import ARMS, KINDS, LAYERS, LEAF, LINE, POSITIONS, ROW, digest, file_sha, load_json, save, validate
import account
from tabulate import gate

sys.path.insert(0, str(SEARCH / "small-scratch"))
import screen
from upstream import previous as p
import adaptive_closure as eager
from geometry import aligned, packed_codes, unpack_codes
from moment import Wire
from progressive import Block, DESC, seal

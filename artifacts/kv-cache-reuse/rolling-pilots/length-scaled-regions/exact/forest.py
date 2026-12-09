"""Publish dyadic regions and lossless BF16 operands at the same append."""
from dataclasses import dataclass
import struct

import numpy as np

import kv_cert_intervals as iv
from packed_backing import Backing


WIDTH = PAGE = LINE = 128
WORD_ROW = 2 * WIDTH
RECORD = 5 * LINE
HEADER = struct.Struct("<8sQQ")
MOMENTS = struct.Struct("<ddd")


def decode(words):
    return (np.asarray(words, dtype="<u4") << 16).view("<f4").astype(np.float64)


def words(x):
    binary = x.astype("<f4").view("<u4")
    assert np.all((binary & 65535) == 0)
    return (binary >> 16).astype("<u2")


def poslo(x):
    return np.maximum(0., iv.down(x))


def region_offset(start,span):
    if start<0 or span<PAGE or span & (span-1) or start % span:
        raise ValueError("invalid aligned dyadic region")
    end = (start+span)//PAGE
    height = (span//PAGE).bit_length()-1
    return (2*(end-1)-(end-1).bit_count()+height)*RECORD


def stored_box(arena,node):
    offset=region_offset(*node)
    if offset+RECORD>len(arena):
        raise ValueError("regional address outside publication")
    return Box.read(arena[offset:offset+RECORD])


@dataclass(frozen=True)
class Box:
    low: np.ndarray
    high: np.ndarray
    energy_low: float
    centered_energy_high: float
    radius: float

    def wire(self):
        payload = self.low.tobytes() + self.high.tobytes()
        payload += MOMENTS.pack(self.energy_low, self.centered_energy_high, self.radius)
        return payload.ljust(RECORD, b"\0")

    @classmethod
    def read(cls, blob):
        assert len(blob) == RECORD
        low, high = np.frombuffer(blob, "<u2", count=2*WIDTH).reshape(2, WIDTH)
        return cls(low, high, *MOMENTS.unpack_from(blob, 2*WORD_ROW))

    @classmethod
    def leaf(cls, k, v, center):
        k, v = decode(k), decode(v)
        assert np.isfinite(k).all() and np.isfinite(v).all()
        energy = poslo(iv.norm_bounds(v)[0]**2)
        centered = np.where(v==center,0.,np.maximum(abs(iv.down(v-center)),abs(iv.up(v-center))))
        radius = iv.norm_bounds(centered)[1]
        return cls(words(k.min(axis=0)), words(k.max(axis=0)),
                   float(iv.positive_sum_bounds(energy)[0]),
                   float(iv.positive_sum_bounds(np.where(radius==0.,0.,iv.up(radius**2)))[1]), float(radius.max()))

    @classmethod
    def join(cls, a, b):
        lower = words(np.minimum(decode(a.low), decode(b.low)))
        upper = words(np.maximum(decode(a.high), decode(b.high)))
        centered = a.centered_energy_high+b.centered_energy_high
        return cls(lower, upper, float(poslo(a.energy_low+b.energy_low)),
                   float(iv.up(centered)) if centered else 0., max(a.radius,b.radius))


class Publisher:
    def __init__(self, alphabet, center):
        self.backing = Backing(alphabet)
        self.center = np.asarray(center, dtype="<u2").tobytes()
        assert len(self.center) == WORD_ROW
        self.center_decoded = decode(center)
        self.arena = bytearray()
        self.header = b""
        self.extents = []

    def publish_node(self,node,record):
        assert region_offset(*node)==len(self.arena)
        self.arena.extend(record.wire())

    def append(self, incoming_k, incoming_v):
        assert incoming_k.shape == incoming_v.shape and len(incoming_k) % PAGE == 0
        old = self.backing.rows
        new = set()
        reread = set()
        for start in range(old,old+len(incoming_k),PAGE):
            sl = slice(start-old,start-old+PAGE)
            node = (start,PAGE)
            record = Box.leaf(incoming_k[sl],incoming_v[sl],self.center_decoded)
            self.publish_node(node,record)
            new.add(node)
            left, span = node
            while left % (2*span):
                sibling = (left-span,span)
                if sibling not in new:
                    reread.add(sibling)
                record = Box.join(stored_box(self.arena,sibling),record)
                left, span = left-span, 2*span
                node = (left,span)
                self.publish_node(node,record)
                new.add(node)
        backing = self.backing.append(incoming_k)
        self.header = HEADER.pack(b"BDYADIC1",self.backing.rows,PAGE).ljust(LINE,b"\0")
        result = dict(
            pool=self.backing.rows, boundary_before=old,
            regional_writes_B=len(new)*RECORD, old_region_rereads_B=len(reread)*RECORD,
            directory_write_B=LINE, center_write_B=WORD_ROW if not old else 0, backing=backing,
            retained_K_and_metadata_B=self.backing.resident_bytes()+LINE+WORD_ROW+len(self.arena),
            raw_K_if_unfused_B=len(incoming_k)*WORD_ROW,
            raw_V_if_unfused_B=len(incoming_v)*WORD_ROW,
        )
        self.extents.append(result)
        return result


class SummaryReads:
    def __init__(self, writer):
        self.arena = writer.arena
        self.touched = {}
        magic, self.pool, leaf = HEADER.unpack_from(writer.header)
        assert magic == b"BDYADIC1" and leaf == PAGE
        pos = 0
        self.roots = []
        for width in reversed(range(self.pool.bit_length())):
            if self.pool & (1<<width):
                self.roots.append((pos,1<<width))
                pos += 1<<width
        assert pos == self.pool and all(span >= PAGE for _,span in self.roots)
        self.center = decode(np.frombuffer(writer.center,"<u2"))

    def get(self, addr):
        if addr not in self.touched:
            if addr[0]+addr[1]>self.pool:
                raise ValueError("regional address outside query snapshot")
            self.touched[addr] = stored_box(self.arena,addr)
        return self.touched[addr]

    def ledger(self):
        return dict(header_B=LINE, center_B=WORD_ROW, regional_B=len(self.touched)*RECORD)

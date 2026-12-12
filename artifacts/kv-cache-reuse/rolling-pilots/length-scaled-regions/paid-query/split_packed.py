"""Losslessly pack the original-coordinate 2-bit first pass of matched split."""
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
import zlib

import numpy as np

from packed import DIRECTORY, HEADER, LANES, decode_first, encode
from dyadic_index import LINE, align
import split_control as sc

PAGE = sc.PAGE
EXTREMA = 2 * sc.ROW
FIRST = PAGE * (sc.D * 2 // 8)
PAGE_BYTES = EXTREMA + FIRST
WIDTHS = np.full(sc.D, 2, dtype=int)


def segment(base):
    """Read the newly sealed base pages once, then build one self-framed extent."""
    pages = np.frombuffer(base, 'u1').reshape(-1, PAGE_BYTES)
    if not len(pages):
        raise ValueError('a packet must contain complete split pages')
    headers = zlib.compress(pages[:, :EXTREMA].tobytes(), 9)
    first = pages[:, EXTREMA:].reshape(-1, FIRST // PAGE)
    raw = first.tobytes()
    coded = encode(first, WIDTHS) if len(first) % LANES == 0 else raw
    mode = int(len(coded) < len(raw))
    data = coded if mode else raw
    packet = HEADER.pack(len(pages), len(headers), len(data), mode) + headers + data
    return packet.ljust(align(len(packet)), b'\0')


def restore(directory, packets):
    """Decode the entire physical directory and stream, without a segment index."""
    assert len(directory) == LINE and not any(directory[DIRECTORY.size:])
    pages, count, size = DIRECTORY.unpack_from(directory)
    assert pages > 0 and count > 0 and size == len(packets)
    base = np.empty((pages, PAGE_BYTES), dtype='u1')
    pos = start = 0
    for _ in range(count):
        k, h, p, mode = HEADER.unpack_from(packets, pos)
        assert 0 < k <= pages - start and mode in (0, 1)
        a = pos + HEADER.size
        b, end = a+h, a+h+p
        assert end <= size and align(end) <= size and not any(packets[end:align(end)])
        z = zlib.decompressobj()
        headers = z.decompress(packets[a:b])
        assert z.eof and not z.unused_data and not z.unconsumed_tail and len(headers) == k*EXTREMA
        slab = base[start:start+k]
        slab[:, :EXTREMA] = np.frombuffer(headers, 'u1').reshape(k, EXTREMA)
        data = packets[b:end]
        if mode:
            assert k*PAGE % LANES == 0 and p < k*FIRST
            first = decode_first(data, k*PAGE, WIDTHS)
        else:
            assert p == k*FIRST
            first = np.frombuffer(data, 'u1')
        slab[:, EXTREMA:] = first.reshape(k, FIRST)
        pos, start = align(end), start+k
    assert pos == size and start == pages
    return base.tobytes()


class SplitCompanion:
    """Serial append/read contract. Keep the original split representation resident."""
    def __init__(self):
        self.owner = None
        self.directory = b''
        self.packets = bytearray()
        self.bill = Counter()
        self.seals = []

    def publish(self, writer):
        if self.owner is None:
            self.owner = writer
        if self.owner is not writer:
            raise ValueError('companion belongs to another split writer')
        end, rem = divmod(writer.pool, PAGE)
        old, count, old_size = DIRECTORY.unpack_from(self.directory) if self.directory else (0, 0, 0)
        assert not rem and old <= end and old_size == len(self.packets)
        if old == end:
            return
        # Acquire the one original offset-directory line containing the new
        # terminal rank offset. The source contract pads its final line to 128 B.
        word = LINE // 8 * (end * 8 // LINE)
        source_line = np.asarray(writer.offsets[word:word+LINE//8], dtype='<u8').tobytes().ljust(LINE, b'\0')
        assert len(writer.offsets) == end+1
        rank_end = int.from_bytes(source_line[(end-word)*8:(end-word+1)*8], 'little')
        assert rank_end == len(writer.rank) and len(writer.base) == end*PAGE_BYTES
        staged_source = bytes(memoryview(writer.base)[old*PAGE_BYTES:end*PAGE_BYTES])
        packet = segment(staged_source)
        directory = DIRECTORY.pack(end, count+1, old_size+len(packet)).ljust(LINE, b'\0')
        self.packets.extend(packet)
        self.directory = directory
        self.bill.update(source_directory_read_B=LINE, prior_directory_read_B=LINE*int(bool(old)),
                         source_base_read_B=(end-old)*PAGE_BYTES, packet_write_B=len(packet),
                         directory_write_B=LINE)
        k, h, p, mode = HEADER.unpack_from(packet)
        self.seals.append(dict(pool=writer.pool, pages=k, mode=mode, headers_zlib_B=h,
                               strings_payload_B=p, packet_B=len(packet), read_B=self.resident(),
                               packet_sha256=sha256(packet).hexdigest()))

    def resident(self):
        return len(self.directory) + len(self.packets)

    def stage(self, state):
        """Expose a fresh decoded base, with only the original higher planes and directories."""
        src = state.writer
        if self.owner is not src:
            raise ValueError('companion belongs to another split writer')
        assert DIRECTORY.unpack_from(self.directory)[0]*PAGE == src.pool
        staged = restore(self.directory, self.packets)
        other = ('pool', 'producer', 'offsets', 'plane3', 'fine', 'rank', 'locators')
        w = SimpleNamespace(base=staged, **{name: getattr(src, name) for name in other})
        return SimpleNamespace(writer=w, phases=state.phases, source=state.source)


def line_ids(byte_count):
    assert byte_count % LINE == 0
    return np.arange(byte_count//LINE, dtype='<u4')


def price_staged(match, companion):
    """The archived split reader counts staged base lines. Replace these with its physical input."""
    packet_lines = {'packed_directory_B': line_ids(len(companion.directory)),
                    'packets_B': line_ids(len(companion.packets))}
    physical = sc._price(packet_lines)
    logical = match.ledger['pool']//PAGE * PAGE_BYTES
    delta = sum(physical.values()) - logical

    def hashes(original):
        return {**{k: v for k, v in original.items() if k != 'base_B'},
                **{k: sc._hash(v) for k, v in packet_lines.items()}}

    def receipt(record):
        terms = dict(record['K_terms'])
        assert terms.pop('base_B') == logical
        terms.update(physical)
        new = dict(record, K_terms=terms, K_B=sum(terms.values()), joint_B=sum(terms.values())+record['V_B'])
        assert new['K_B'] == record['K_B']+delta and new['joint_B'] == record['joint_B']+delta
        if record.get('line_ids_sha256') is not None:
            new['line_ids_sha256'] = hashes(record['line_ids_sha256'])
        return new

    ledger = receipt(match.ledger)
    ledger.update(sparse=receipt(ledger['sparse']), fallback=receipt(ledger['fallback']),
                  staged_base_B=logical)
    paid = dict(match.lines)
    assert np.array_equal(paid.pop('base_B'), line_ids(logical))
    paid.update(packet_lines)
    assert sc._price(paid) == ledger['K_terms']
    assert ledger['fallback']['incremental_K_B'] == ledger['fallback']['K_B']-ledger['sparse']['K_B']
    return replace(match, ledger=ledger, lines=paid)


class SplitControl:
    """One original split writer and its independently built append-only companion."""
    def __init__(self):
        self.frozen, self.producer, _ = sc._archive(Path.cwd().resolve())
        self.state = sc.SplitState()
        self.companion = SplitCompanion()

    def publish(self, keys, pool):
        pools = tuple(s['pool'] for s in self.state.phases)
        writer, _ = sc._writer(self.frozen, self.producer, keys, pool, pools, self.state)
        self.companion.publish(writer)

    def query(self, q, keys, marks, origins, terminal, **options):
        """Return the priced match and its staged backing for the output check."""
        if self.state.writer is None:
            self.publish(keys, 0)
        state = self.state
        pool = state.writer.pool
        pools = tuple(s['pool'] for s in state.phases)
        if not pool:
            match = sc.matched_split(q, keys, pool, marks, origins, terminal,
                                     publication_pools=pools, state=state, **options)
            return match, state.writer
        view = self.companion.stage(state)
        match = sc.matched_split(q, keys, pool, marks, origins, terminal,
                                 publication_pools=pools, state=view, **options)
        return price_staged(match, self.companion), view.writer

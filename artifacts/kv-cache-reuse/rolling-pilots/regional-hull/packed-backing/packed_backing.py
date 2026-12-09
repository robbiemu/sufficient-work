#!/usr/bin/env python3
"""Lossless native BF16 backing with addressed exponent and significand lines."""

from collections import defaultdict
from hashlib import sha256
import heapq
import struct

import numpy as np

D = PAGE = LINE = 128
RAW_ROW_B = 2 * D
OFFSET = struct.Struct("<Q")


def align(length):
    return (length + LINE - 1) // LINE * LINE


def huffman(frequency):
    queue = [(int(count) + 1, (i,)) for i, count in enumerate(frequency)]
    heapq.heapify(queue)
    lengths = np.zeros(256, dtype=np.uint8)
    while len(queue) > 1:
        a, left = heapq.heappop(queue)
        b, right = heapq.heappop(queue)
        symbols = left + right
        lengths[list(symbols)] += 1
        heapq.heappush(queue, (a + b, symbols))
    return lengths


def encode_bank(training):
    exponent = ((training >> 7) & 255).astype(np.int16)
    freq = np.array([np.bincount(column,minlength=256) for column in exponent.T])
    shifts = np.argmax(freq, axis=1).astype(np.uint8)
    symbol = (exponent - shifts.astype(np.int16)) & 255
    lengths = huffman(np.bincount(symbol.ravel(), minlength=256))
    return shifts.tobytes() + lengths.tobytes()


class Alphabet:
    def __init__(self, blob):
        if len(blob) != LINE * 3:
            raise ValueError("incorrect exponent bank size")
        self.shift = list(blob[:D])
        self.lengths = list(blob[D:])
        if min(self.lengths) < 1 or max(self.lengths) > 255:
            raise ValueError("invalid exponent code lengths")
        self.codes = [0] * 256
        self.symbol = {}
        code, previous = 0, 0
        for length, exp in sorted(zip(self.lengths, range(256), strict=True)):
            code <<= length - previous
            if code >= 1 << length:
                raise ValueError("invalid prefix alphabet")
            self.codes[exp] = code
            self.symbol[(1 << length) | code] = exp
            code += 1
            previous = length
        if code != 1 << previous:
            raise ValueError("incomplete prefix alphabet")

    def encode(self, exponent):
        bits = integer = 0
        for exp, offset in zip(exponent, self.shift, strict=True):
            symbol = (exp - offset) & 255
            width = self.lengths[symbol]
            integer = (integer << width) | self.codes[symbol]
            bits += width
        size = (bits + 7) // 8
        if size >= D:
            return bytes(exponent)
        return (integer << (8*size-bits)).to_bytes(size, "big")

    def decode(self, record):
        if len(record) == D:
            return record
        integer = int.from_bytes(record, "big")
        pending = len(record) * 8
        exponents = bytearray()
        for offset in self.shift:
            prefix = 1
            while prefix not in self.symbol:
                pending -= 1
                if pending < 0:
                    raise ValueError("truncated exponent record")
                prefix = (prefix << 1) | ((integer >> pending) & 1)
            exponents.append((self.symbol[prefix] + offset) & 255)
        if pending >= 8 or (integer & ((1 << pending) - 1)):
            raise ValueError("invalid exponent padding")
        return exponents


class Backing:
    """Append pages using a single externally trained, immutable alphabet."""

    def __init__(self, bank):
        self.bank = bank
        self.alphabet = Alphabet(bank)
        self.exponents = bytearray()
        self.signed_mantissas = bytearray()
        self.directory = bytearray()
        self.rows = 0

    def append(self, words):
        words = np.asarray(words)
        assert words.ndim == 2 and words.shape[1] == D and words.dtype == np.dtype("<u2")
        assert len(words) > 0 and len(words) % PAGE == 0
        first_page = self.rows // PAGE
        first_line = first_page * OFFSET.size // LINE
        directory_reads = LINE if (first_page * OFFSET.size) % LINE else 0
        sign = ((words >> 8) & 128).astype(np.uint8)
        mantissas = sign | (words & 127).astype(np.uint8)
        exponent = ((words >> 7) & 255).astype(np.uint8)
        new_payload_bytes = 0
        for start in range(0,len(words),PAGE):
            page = first_page + start // PAGE
            position = page * OFFSET.size
            self.directory.extend(bytes(align(position+OFFSET.size)-len(self.directory)))
            OFFSET.pack_into(self.directory,position,len(self.exponents))
            segments = [self.alphabet.encode(row) for row in exponent[start:start+PAGE].tolist()]
            lengths = bytes(len(segment) for segment in segments)
            payload = b"".join(segments)
            self.exponents.extend(lengths)
            self.exponents.extend(payload)
            self.exponents.extend(bytes(align(len(payload))-len(payload)))
            new_payload_bytes += LINE + align(len(payload))
        self.signed_mantissas.extend(mantissas.tobytes())
        self.rows += len(words)
        final_line = (self.rows//PAGE-1)*OFFSET.size//LINE
        return dict(new_rows=len(words),signed_mantissa_write_B=words.size,
                    exponent_pages_write_B=new_payload_bytes,
                    exponent_directory_write_B=(final_line-first_line+1)*LINE,
                    exponent_directory_reread_B=directory_reads,
                    exponent_bank_write_B=len(self.bank) if first_page==0 else 0,
                    cumulative_retained_K_B=self.resident_bytes())

    def resident_bytes(self):
        return len(self.bank)+len(self.directory)+len(self.exponents)+len(self.signed_mantissas)

    def reader(self, suffix):
        return Reads(self,suffix)


class Reads:
    def __init__(self, backing, suffix):
        self.backing = backing
        self.pool = backing.rows
        self.suffix = np.asarray(suffix)
        self.alphabet = None
        self.page_ends = {}
        self.lines = defaultdict(set)
        self.escaped = 0

    def read(self, name, start, length):
        data = getattr(self.backing,name)
        assert length > 0 and 0 <= start and start+length <= len(data)
        self.lines[name].update(range(start//LINE,(start+length-1)//LINE+1))
        return bytes(data[start:start+length])

    def read_sealed(self, row):
        if self.alphabet is None:
            self.alphabet = Alphabet(self.read("bank",0,len(self.backing.bank)))
        page, index = divmod(row,PAGE)
        if page not in self.page_ends:
            position = OFFSET.unpack(self.read("directory",page*OFFSET.size,OFFSET.size))[0]
            lengths = self.read("exponents",position,LINE)
            ends = np.cumsum(np.array([0,*lengths],dtype=np.int64)) + position + LINE
            self.page_ends[page] = ends
        start,stop = map(int,self.page_ends[page][index:index+2])
        packet = self.read("exponents",start,stop-start)
        self.escaped += int(len(packet)==D)
        exps = np.frombuffer(self.alphabet.decode(packet),dtype=np.uint8).astype(np.uint16)
        parts = np.frombuffer(self.read("signed_mantissas",row*LINE,LINE),dtype=np.uint8).astype(np.uint16)
        return ((parts&128)<<8) | (exps<<7) | (parts&127)

    def __getitem__(self, addresses):
        if isinstance(addresses,slice):
            addresses = range(*addresses.indices(self.pool+len(self.suffix)))
        result = np.empty((len(addresses),D),dtype="<u2")
        for i, row in enumerate(addresses):
            assert 0 <= row < self.pool+len(self.suffix)
            if row < self.pool:
                result[i] = self.read_sealed(int(row))
            else:
                at = int(row)-self.pool
                self.lines["raw_suffix"].update((2*at,2*at+1))
                result[i] = self.suffix[at]
        return result

    def ledger(self):
        return {name:len(self.lines[name])*LINE for name in
                ("bank","directory","exponents","signed_mantissas","raw_suffix")}

    def paid_bytes(self):
        return sum(self.ledger().values())


class PublishInput:
    """An incoming slice and a paid reader for completed older pages."""

    def __init__(self, previous, arrival):
        self.previous=previous
        self.arrival=arrival
        self.old=previous.backing.rows

    def __getitem__(self, block):
        start, stop=block.start,block.stop
        if start>=self.old:
            return self.arrival[start-self.old:stop-self.old]
        earlier=self.previous[start:min(stop,self.old)]
        if stop<=self.old:
            return earlier
        return np.concatenate((earlier,self.arrival[:stop-self.old]))


def check_round_trip():
    # Every exponent and sign is legal in the wire, even where numerical
    # attention separately requires finite operands.
    values=np.tile(np.arange(65536,dtype="<u2"),2).reshape(-1,D)
    repeats=np.full((PAGE,D),0x3f80,dtype="<u2")
    store=Backing(encode_bank(repeats))
    split=512
    store.append(values[:split])
    first=store.reader(repeats[:1])
    assert np.array_equal(first[:split],values[:split])
    store.append(values[split:])
    assert np.array_equal(first[[split]],repeats[:1])
    all_rows=store.reader(np.empty((0,D),dtype="<u2"))
    assert np.array_equal(all_rows[:len(values)],values)
    assert all_rows.paid_bytes()==store.resident_bytes()
    assert all_rows.escaped
    return dict(verified_words=values.size,raw_exponent_escape_rows=all_rows.escaped,
                wire_sha256=sha256(store.signed_mantissas+store.exponents+store.directory+store.bank).hexdigest(),
                exact_full_backing_B=all_rows.paid_bytes())

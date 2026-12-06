"""File-backed exact reads for the resident certificate's CPU replay."""

from os import pread
from tempfile import TemporaryFile

import numpy as np

PAGE_ROWS = 32
WIDTH = 128
RAW_BYTES = 2 * PAGE_ROWS * WIDTH * 2
COEFFICIENT_BYTES = 192
TRANSACTION_BYTES = 128


def encode_proxy(page, bits):
    """Rebuild the decoder return with a specified 32-term reduction order."""
    def column_sum(matrix):
        total = matrix[:, 0].copy()
        for row in range(1, PAGE_ROWS):
            total += matrix[:, row]
        return total[:, None, :] / PAGE_ROWS

    if bits == 0:
        return np.broadcast_to(column_sum(page).astype(np.float32), page.shape).astype(float)
    minimum = page.min(1, keepdims=True)
    maximum = page.max(1, keepdims=True)
    levels = 2**bits - 1
    step = ((maximum - minimum) / levels).astype(np.float16).astype(float)
    step[step == 0] = 2.**-24
    digits = np.rint((page - minimum) / step).clip(0, levels)
    shift = column_sum(page - digits * step).astype(np.float32).astype(float)
    return shift + digits * step


def paired_words(keys, values):
    floats = np.stack((keys, values), axis=1).astype(np.float32)
    words = floats.view(np.uint32)
    represented = np.array_equal(floats[:, 0], keys) and np.array_equal(floats[:, 1], values)
    if not represented or not np.isfinite(floats).all() or np.any(words & 0xffff):
        raise ArithmeticError("exact pages must contain finite BF16 values")
    return (words >> 16).astype("<u2")


class ExactFile:
    """Permanent raw pages and a per-query tape of directed coefficients."""

    def __init__(self, reader, keys, values, layout, reuse_moments=False):
        self.reader = reader
        self.reuse_moments = reuse_moments
        self.pages = len(keys)
        self.regular, self.kbits, self.vbits, self.coarse = layout
        self.raw = TemporaryFile()
        self.tape = TemporaryFile()
        raw = paired_words(keys, values).tobytes()
        if self.raw.write(raw)!=len(raw):
            raise OSError("short exact backing write")
        self.raw.flush()
        self.reset()

    def verify_proxy(self, keys, values, header):
        # Compare at seal time before a query may use the raw file. The
        # fallback covers any representation or reduction-order mismatch.
        for first, stop, kb, vb in (
            (0, self.regular, self.kbits, self.vbits),
            (self.regular, self.pages, self.coarse, 0),
        ):
            if first == stop:
                continue
            for exact, bits, part in zip((keys, values), (kb, vb), header[:2]):
                if not np.array_equal(encode_proxy(exact[first:stop], bits), part[0][first:stop]):
                    raise ArithmeticError("proxy recomputation differs from the sealed words")

    def reset(self):
        self.opens = []
        self.fallback = 0
        self.directory_reads = 0

    def bind(self, query, pivot, part, initial_exp, gamma, hub_cost):
        coeff = np.zeros((self.pages, 48), dtype="<u4")
        for offset, field in enumerate(part):
            words = field.T.copy().view(np.uint64)
            if np.any(words & 0xffffffff):
                raise ArithmeticError("unsupported coefficient representation")
            coeff[:, 6*offset:6*(offset+1)] = words >> 32
        coeff[:, 36:48] = initial_exp.T.copy().view(np.uint32)
        self.tape.seek(0)
        tape = coeff.tobytes() + bytes(-coeff.nbytes % TRANSACTION_BYTES)
        if self.tape.write(tape)!=len(tape):
            raise OSError("short coefficient tape write")
        self.tape.flush()
        # Optional math-only reuse across offline policies. Read the exact
        # backing and coefficients before looking up a previous calculation.
        memo = {} if self.reuse_moments else None

        def open_page(index):
            self.opens.append(int(index))
            words = pread(self.raw.fileno(), RAW_BYTES, index * RAW_BYTES)
            offset = index * COEFFICIENT_BYTES
            start = offset // TRANSACTION_BYTES * TRANSACTION_BYTES
            line = pread(self.tape.fileno(), 2 * TRANSACTION_BYTES, start)
            self.directory_reads += len(line)
            if len(words) != RAW_BYTES or len(line) != 2 * TRANSACTION_BYTES:
                raise ArithmeticError("short exact or coefficient read")
            if memo is not None and index in memo:
                return memo[index]
            line = memoryview(line)[offset-start:offset-start+COEFFICIENT_BYTES]
            k, v = self.reader.J.expand_bf16(np.frombuffer(words, dtype="<u2")).reshape(2, 1, PAGE_ROWS, WIDTH)
            regular = index < self.regular
            kb, vb = (self.kbits, self.vbits) if regular else (self.coarse, 0)
            proxy_k, proxy_v = encode_proxy(k, kb), encode_proxy(v, vb)
            load = np.frombuffer(line, dtype="<u4", count=36).astype(np.uint64)
            a_page, b_page, k0, k1, v0, v1 = (load << 32).view(np.float64).reshape(6, 6)
            for local, stacked, threshold in zip((k0, v0), (k1, v1), gamma):
                limit = np.maximum(threshold, 2.**-460)
                bound = np.minimum(hub_cost(stacked, limit), local) if regular else local
                cost = np.where((threshold > 0) & regular, bound, local)
                a_page = self.reader.add(a_page, cost)
            a_page = self.reader.prefixes(a_page, 32)
            orig_e = np.frombuffer(line, dtype="<f8", count=6, offset=144)
            try:
                w, n, e = self.reader.measure(query, k, v, pivot)
                u, p, r = self.reader.measure(query, proxy_k, proxy_v, pivot)
            except AssertionError as exc:
                raise ArithmeticError("unsupported exact-stage arithmetic") from exc
            add = self.reader.add
            total_e = add(add(e[:, 0], r[:, 0]), orig_e)
            total_w = add(self.reader.usum(w[:, 0]), r[:, 0])
            result = (w[:, 0].sum(-1)-u[:, 0].sum(-1), n[:, 0]-p[:, 0],
                      a_page, b_page, total_e, total_w)
            if memo is not None:
                memo[index] = result
            return result

        return open_page

    def dense(self, suffix_k, suffix_v):
        words = pread(self.raw.fileno(), self.pages * RAW_BYTES, 0)
        self.fallback = len(words) + 512 * len(suffix_k)
        if len(words) != self.pages * RAW_BYTES:
            raise ArithmeticError("short exact fallback read")
        cached = self.reader.J.expand_bf16(np.frombuffer(words, dtype="<u2"))
        cached = cached.reshape(self.pages, 2, PAGE_ROWS, WIDTH)
        return tuple(np.concatenate((cached[:, i].reshape(-1, WIDTH), suffix))
                     for i, suffix in enumerate((suffix_k, suffix_v)))

    def close(self):
        self.raw.close()
        self.tape.close()

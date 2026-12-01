"""Append-time witnesses for 79-byte lattice values and optional 66-byte E8 rows."""

from dataclasses import dataclass
from hashlib import sha256
import struct

import numpy as np

from kv_cert_intervals import distance_upper, down, norm_bounds, up
from kv_e8_short import SCALE_MIN_EXPONENT, SHORT_BYTES, ShortChoice
from replay_kv_lossless_exponents import RECORD
from replay_kv_selective_lattice import LATTICE_FACTOR, lattice_scales


LEVELS = np.array([3 / 4, 13 / 16, 7 / 8, 1.])
CALIBRATED_LEVELS_V1 = np.array([897, 915, 936, 1024]) / 1024
CALIBRATED_LEVELS_V1.flags.writeable = False
PREFIX_FACTOR = down(449 / 10000)
RADIUS_MIN_EXPONENT = -255
RADIUS_MAX_EXPONENT = 255
# The short decoder multiplies by an eight-bit scale, one half, and one
# sixteenth in its inverse Hadamard. This keeps the inherited exact completion's
# integer units at 2^-155 even for previously unseen finite BF16 streams.
MIN_GRID_WORD = 1 + 128 * (-143 - SCALE_MIN_EXPONENT)


@dataclass(frozen=True)
class Policy:
    name: str
    encoder: str = ""
    guard: str = "prefix"
    short_radius: str = "word"
    rank_witness: bool = False
    calibrated: bool = False


POLICIES = (
    Policy("fixed79"),
    Policy("rank4", rank_witness=True),
    Policy("matched", "refit", guard="row"),
    Policy("greedy_word", "greedy"),
    Policy("refit_word", "refit"),
    Policy("refit_global", "refit", short_radius="global"),
    Policy("refit_rank4", "refit", rank_witness=True),
    Policy("refit_page_rank4", "refit", short_radius="page", rank_witness=True),
    Policy("local_page_rank4", "local_refit", short_radius="page", rank_witness=True),
    Policy("rank4_calibrated", rank_witness=True, calibrated=True),
    Policy("refit_page_calibrated", "refit", short_radius="page", rank_witness=True, calibrated=True),
)
BY_NAME = {p.name: p for p in POLICIES}


def radius_words(radius):
    """Round an absolute radius upward on a 16-bit exponent/significand grid."""
    radius = np.asarray(radius, dtype=np.float64)
    if np.any(~np.isfinite(radius)) or np.any(radius < 0.):
        raise ValueError("a finite, nonnegative radius is required")
    fraction, exponent = np.frexp(np.maximum(radius, 2.**RADIUS_MIN_EXPONENT))
    significand = np.ceil(256 * fraction).astype(np.int32)
    carry = significand == 256
    exponent = exponent - 1 + carry
    significand = np.where(carry, 128, significand)
    if np.any(exponent > RADIUS_MAX_EXPONENT):
        raise ValueError("radius is outside the finite word range")
    return np.where(radius == 0., 0, 1 + 128 * (exponent - RADIUS_MIN_EXPONENT)
                    + significand - 128).astype("<u2")


def radius_values(words):
    words = np.asarray(words)
    if words.dtype != np.uint16:
        raise ValueError("radius columns must hold unsigned 16-bit words")
    code = words.astype(np.int32) - 1
    octave, fraction = np.divmod(code, 128)
    if np.any(words > 128 * (RADIUS_MAX_EXPONENT - RADIUS_MIN_EXPONENT + 1)):
        raise ValueError("reserved radius word")
    return np.where(words == 0, 0., np.ldexp(128 + fraction, octave + RADIUS_MIN_EXPONENT - 7))


def positive_product(a, b):
    return np.where((a == 0.) | (b == 0.), 0., up(a * b))


def lattice_radius(scales, classes, levels=LEVELS):
    base = positive_product(LATTICE_FACTOR, lattice_scales(scales))
    # Preserve the archived maximum, including its outward rounding.
    return np.where(classes == 3, base, positive_product(base, levels[classes]))


def classes_for(residual, scales, levels=LEVELS):
    if np.any(~np.isfinite(residual)) or np.any(residual < 0.) or np.shape(residual) != np.shape(scales):
        raise ValueError("expected a finite nonnegative directed distance per lattice row")
    selector = np.zeros(len(scales), dtype=np.uint8)
    for c in range(3):
        selector += residual > lattice_radius(scales, np.full(len(scales), c, dtype=np.uint8), levels)
    if np.any(residual > lattice_radius(scales, selector, levels)):
        raise ArithmeticError("a supplied lattice residual exceeds its encoded class")
    return selector


def put_classes(canonical, selector):
    selector = np.asarray(selector)
    if (selector.dtype != np.uint8 or selector.ndim != 1
            or canonical.ndim != 2 or canonical.shape != (len(selector), 79)
            or canonical.dtype != np.uint8 or np.any(canonical[:, -1] & 0xc0)
            or np.any(selector > 3)):
        raise ValueError("expected canonical 614-bit ranks and two-bit selectors")
    payload = canonical.copy()
    payload[:, -1] |= selector << 6
    return payload


def get_classes(payload):
    canonical = payload.copy()
    selector = canonical[:, -1] >> 6
    canonical[:, -1] &= 0x3f
    return canonical, selector


def short_page_classes(radius, norm_lo):
    # A byte c<255 certifies ||v-vhat|| <= c*||vhat||/2048.
    # Sentinel 255 uses the independently proved chronological prefix cap.
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        quotient = np.divide(radius, norm_lo, out=np.full_like(radius, np.inf), where=norm_lo > 0.)
        encoded = np.minimum(255., np.ceil(np.ldexp(up(quotient), 11)))
    return np.where(radius == 0., 0, encoded).astype(np.uint8)


@dataclass
class ShortRows:
    payload: np.ndarray
    decoded: np.ndarray
    norm_hi: np.ndarray
    residual: np.ndarray
    words: np.ndarray
    page_classes: np.ndarray
    grid_ok: np.ndarray
    choice: ShortChoice

    @classmethod
    def from_bytes(cls, raw, payload, codec, choice):
        decoded = codec.decode(payload, choice)
        norm_lo, norm_hi = norm_bounds(decoded)
        residual = distance_upper(raw, decoded)
        words = radius_words(residual)
        if np.any(residual > radius_values(words)):
            raise ArithmeticError("radius word rounded downward")
        encoded_scale = payload.view("<u2")[:, 0]
        grid_ok = (encoded_scale == 0) | (encoded_scale >= MIN_GRID_WORD)
        return cls(payload, decoded, norm_hi, residual, words,
                   short_page_classes(residual, norm_lo), grid_ok, choice)


@dataclass
class LongRows:
    decoded: np.ndarray
    scales: np.ndarray
    norm_hi: np.ndarray
    residual: np.ndarray
    classes: np.ndarray
    packed: np.ndarray | None
    calibrated_levels: np.ndarray | None
    calibrated_classes: np.ndarray | None

    @classmethod
    def from_points(cls, raw, decoded, scales, packed, calibrated_levels=None):
        residual = distance_upper(raw, decoded)
        if calibrated_levels is not None:
            calibrated_levels = np.asarray(calibrated_levels, dtype=np.float64)
            if (calibrated_levels.shape != (4,) or not np.all(np.diff(calibrated_levels) > 0.)
                    or not 0. < calibrated_levels[0] or calibrated_levels[-1] != 1.):
                raise ValueError("invalid calibrated lattice-radius endpoints")
        return cls(decoded, scales, norm_bounds(decoded)[1], residual,
                   classes_for(residual, scales), packed, calibrated_levels,
                   classes_for(residual, scales, calibrated_levels) if calibrated_levels is not None else None)


def descriptor(policy):
    if policy.name == "fixed79":
        return b""
    # Immutable stream descriptor; the visible historical row count is
    # supplied by the caller. Each public format has its own version id.
    return struct.pack("<4sBBB9x", b"HE8V", 1, POLICIES.index(policy), 7)


def validate_configuration(policy, choice, calibrated_levels):
    """Require the decoder settings registered for the version-one formats."""
    # The scale coefficients apply only to encoding. The stored scale and
    # these three settings determine the restored short coordinates.
    if policy.encoder and (
        choice is None or (choice.codec, choice.ratio, choice.rotate) != ("e8_shell", 4, True)
    ):
        raise ValueError("value stream requires the version-one signed Hadamard E8 shell with ratio 4")
    if policy.calibrated and not np.array_equal(calibrated_levels, CALIBRATED_LEVELS_V1):
        raise ValueError("value stream requires the version-one calibrated lattice-radius endpoints")


def validate_descriptor(header, policy, choice, calibrated_levels):
    if header != descriptor(policy):
        raise ValueError("value stream descriptor does not match the requested format")
    validate_configuration(policy, choice, calibrated_levels)


def short_selection(policy, lower_norm, short, long_scales=None):
    if not policy.encoder:
        return np.zeros(len(lower_norm), dtype=bool)
    prefix_lo = np.maximum.accumulate(lower_norm)
    gate = np.where(prefix_lo == 0., 0., down(PREFIX_FACTOR * prefix_lo))
    if policy.guard == "row":
        gate = np.minimum(gate, lattice_radius(long_scales, np.full(len(gate), 3, dtype=np.uint8)))
    return short.grid_ok & (short.residual <= gate)


@dataclass
class Layout:
    policy: Policy
    selected: np.ndarray
    cumulative: np.ndarray
    tags: np.ndarray
    directory: np.ndarray
    short_words: np.ndarray
    page_headers: np.ndarray
    classes: np.ndarray

    @classmethod
    def append(cls, policy, lower_norm, long, short):
        validate_configuration(policy, short.choice if policy.encoder else None, long.calibrated_levels)
        n = len(lower_norm)
        if n > np.iinfo(np.uint32).max:
            raise ValueError("a stream exceeds the 32-bit row directory")
        selected = short_selection(policy, lower_norm, short, long.scales)
        cumulative = np.r_[np.uint32(0), np.cumsum(selected, dtype=np.uint32)]
        tags = np.packbits(selected, bitorder="little") if policy.encoder else np.empty(0, dtype=np.uint8)
        directory = cumulative[RECORD::RECORD].astype("<u4") if policy.encoder else np.empty(0, dtype="<u4")
        words = short.words[selected] if policy.encoder and policy.short_radius == "word" else np.empty(0, "<u2")
        headers = np.empty(0, dtype=np.uint8)
        if policy.encoder and policy.short_radius == "page":
            count = n // RECORD * RECORD
            headers = np.where(selected[:count], short.page_classes[:count], 0).reshape(-1, RECORD).max(axis=1)
        if policy.calibrated:
            if long.calibrated_classes is None:
                raise ValueError("calibrated rank format requires the frozen endpoints")
            classes = long.calibrated_classes[~selected]
        else:
            classes = long.classes[~selected] if policy.rank_witness else np.empty(0, dtype=np.uint8)
        return cls(policy, selected, cumulative, tags, directory, words, headers, classes)

    def fields(self, n):
        short = int(self.cumulative[n])
        return dict(descriptor=len(descriptor(self.policy)), tags=(n + 7) // 8 if self.policy.encoder else 0,
                    directory=4 * (n // RECORD) if self.policy.encoder else 0, short_payload=SHORT_BYTES * short,
                    long_payload=79 * (n - short), radius_words=2 * short if len(self.short_words) else 0,
                    page_headers=n // RECORD if self.policy.encoder and self.policy.short_radius == "page" else 0)

    def read(self, n, cap_hi, long, short):
        keep = self.selected[:n]
        if self.policy.encoder:
            from_tags = np.unpackbits(self.tags[:(n + 7) // 8], count=n, bitorder="little").astype(bool)
            if not np.array_equal(from_tags, keep):
                raise ValueError("short row tag disagrees with the stored payload")
            keep = from_tags
            full = n // RECORD
            if not np.array_equal(self.directory[:full], np.cumsum(keep)[RECORD - 1::RECORD]):
                raise ValueError("visible row directory differs from the packed tags")
            before_tail = int(self.directory[full-1]) if full else 0
            s = before_tail + int(keep[full*RECORD:].sum())
        else:
            s = 0
        levels = CALIBRATED_LEVELS_V1 if self.policy.calibrated else LEVELS
        if self.policy.rank_witness:
            classes = self.classes[:n - s]
        else:
            classes = np.full(n - s, 3, dtype=np.uint8)
        if not self.policy.encoder:
            return long.decoded[:n], long.norm_hi[:n], lattice_radius(long.scales[:n], classes, levels)
        point = long.decoded[:n].copy()
        point[keep] = short.decoded[:n][keep]
        norm = long.norm_hi[:n].copy()
        norm[keep] = short.norm_hi[:n][keep]
        radius = np.empty(n)
        radius[~keep] = lattice_radius(long.scales[:n][~keep], classes, levels)
        global_radius = positive_product(PREFIX_FACTOR, cap_hi)
        if self.policy.short_radius == "word":
            radius[keep] = np.minimum(global_radius, radius_values(self.short_words[:s]))
        else:
            radius[keep] = global_radius
        if self.policy.short_radius == "page":
            complete = n // RECORD * RECORD
            codes = np.repeat(self.page_headers[:n // RECORD], RECORD)
            active = keep[:complete] & (codes != 255)
            side = positive_product(np.ldexp(codes.astype(np.float64), -11), norm[:complete])
            radius[:complete] = np.where(active, np.minimum(radius[:complete], side), radius[:complete])
        return point, norm, radius

    def verify_wire(self, long, short, decode_long, decode_short):
        """Read the physical columns and compare every restored row, including the final tail."""
        n = len(self.selected)
        selected = (np.unpackbits(self.tags, count=n, bitorder="little").astype(bool)
                    if self.policy.encoder else np.zeros(n, dtype=bool))
        if not np.array_equal(selected, self.selected):
            raise ValueError("tag decoding changed a row type")
        if self.policy.encoder and not np.array_equal(self.directory, np.cumsum(selected)[RECORD - 1::RECORD]):
            raise ValueError("directory count disagrees with the preceding tags")
        if long.packed is None:
            raise ValueError("wire verification needs serialized canonical values")
        retained = long.packed[~selected]
        encoded = put_classes(retained, self.classes) if self.policy.rank_witness else retained
        if self.policy.rank_witness:
            restored, bits = get_classes(encoded)
            if not np.array_equal(bits, self.classes):
                raise ArithmeticError("long radius class did not round-trip")
        else:
            restored = encoded
        if not np.array_equal(restored, retained):
            raise ArithmeticError("canonical payload differs after stripping the witness")
        if decode_long is not None and len(restored) and not np.array_equal(decode_long(restored), long.decoded[~selected]):
            raise ArithmeticError("the decoded physical long values disagree")
        sp = short.payload[selected] if self.policy.encoder else np.empty((0, SHORT_BYTES), dtype=np.uint8)
        if len(sp) and not np.array_equal(decode_short(sp), short.decoded[selected]):
            raise ArithmeticError("the decoded physical short values disagree")
        parts = (descriptor(self.policy), self.tags, self.directory, sp, encoded, self.short_words, self.page_headers)
        h = sha256()
        sizes = []
        for part in parts:
            blob = part if isinstance(part, bytes) else part.tobytes()
            h.update(blob)
            sizes.append(len(blob))
        if sizes != list(self.fields(n).values()):
            raise ArithmeticError("field lengths differ from the byte ledger")
        return h.hexdigest()


def encode_columns(words, policy, short_codec, long_codec, choice, calibrated_levels):
    """Build the selected physical streams; emit canonical long rows only for rejected short rows."""
    from kv_e8_neighborhood import refit_scale
    from kv_selective_lattice_points import exact_codes
    from replay_kv_decoder_headroom import expand_bf16

    validate_configuration(policy, choice, calibrated_levels)
    raw = expand_bf16(words)
    lo, hi = norm_bounds(raw)
    short = None
    if policy.encoder:
        prepared = short_codec.transform(raw) if choice.rotate else raw
        candidate = (short_codec.encode_neighborhood(prepared, choice) if policy.encoder == "local_refit"
                     else short_codec.encode_prepared(prepared, choice))
        if policy.encoder in ("refit", "local_refit"):
            candidate = refit_scale(short_codec, prepared, candidate, choice)
        short = ShortRows.from_bytes(raw, candidate, short_codec, choice)
    long_scales = exact_codes(words, lo, hi)[0] if policy.guard == "row" else None
    selected = short_selection(policy, lo, short, long_scales)
    # Rank traversal and the long residual computation touch only the rows
    # which will actually be written to the long payload stream.
    lp = long_codec.pack(words[~selected])
    if policy.rank_witness:
        levels = CALIBRATED_LEVELS_V1 if policy.calibrated else LEVELS
        lr = distance_upper(raw[~selected], long_codec.decode(lp))
        scales = np.ascontiguousarray(lp[:, :2]).view("<u2").ravel()
        lp = put_classes(lp, classes_for(lr, scales, levels))
    tags = np.packbits(selected, bitorder="little").tobytes() if policy.encoder else b""
    directory = np.cumsum(selected, dtype="<u4")[RECORD-1::RECORD].tobytes() if policy.encoder else b""
    sp = short.payload[selected].tobytes() if policy.encoder else b""
    sw = short.words[selected].tobytes() if policy.encoder and policy.short_radius == "word" else b""
    page = b""
    if policy.encoder and policy.short_radius == "page":
        complete = len(words) // RECORD * RECORD
        page = np.where(selected[:complete], short.page_classes[:complete], 0).reshape(-1, RECORD).max(axis=1).tobytes()
    return descriptor(policy), tags, directory, sp, lp.tobytes(), sw, page


def decode_columns(columns, n, cap_hi, policy, short_codec, long_codec, choice, calibrated_levels):
    """Decode a visible chronological prefix directly from the seven independent backing columns."""
    header, tags, directory, short_payload, long_payload, words, page = columns
    validate_descriptor(header, policy, choice, calibrated_levels)
    keep = np.zeros(n, bool)
    full = n // RECORD
    if policy.encoder:
        keep = np.unpackbits(np.frombuffer(tags, np.uint8, count=(n+7)//8), count=n, bitorder="little").astype(bool)
        ends = np.frombuffer(directory, "<u4", count=full)
        if not np.array_equal(ends, np.cumsum(keep)[RECORD-1::RECORD]):
            raise ValueError("stored page offsets disagree with the row tags")
    s = int(keep.sum())
    lp = np.frombuffer(long_payload, dtype=np.uint8, count=79*(n-s)).reshape(-1, 79)
    if policy.rank_witness:
        lp, classes = get_classes(lp)
    else:
        classes = np.full(n-s, 3, dtype=np.uint8)
    scales = np.ascontiguousarray(lp[:, :2]).view("<u2").ravel()
    levels = CALIBRATED_LEVELS_V1 if policy.calibrated else LEVELS
    point = np.empty((n, 128))
    radius = np.empty(n)
    point[~keep] = long_codec.decode(lp)
    radius[~keep] = lattice_radius(scales, classes, levels)
    if s:
        sp = np.frombuffer(short_payload, dtype=np.uint8, count=SHORT_BYTES*s).reshape(-1, SHORT_BYTES)
        point[keep] = short_codec.decode(sp, choice)
    norms = norm_bounds(point)[1]
    global_radius = positive_product(PREFIX_FACTOR, cap_hi)
    radius[keep] = global_radius
    if policy.encoder and policy.short_radius == "word":
        radius[keep] = np.minimum(global_radius, radius_values(np.frombuffer(words, "<u2", count=s)))
    if policy.encoder and policy.short_radius == "page":
        codes = np.repeat(np.frombuffer(page, np.uint8, count=full), RECORD)
        active = keep[:full*RECORD] & (codes != 255)
        side = positive_product(np.ldexp(codes.astype(np.float64), -11), norms[:full*RECORD])
        radius[:full*RECORD] = np.where(active, np.minimum(global_radius, side), radius[:full*RECORD])
    return point, norms, radius

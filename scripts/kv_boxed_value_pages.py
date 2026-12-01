"""Page residual witnesses valid for nonnegative softmax mass boxes."""

from dataclasses import dataclass, replace

import numpy as np

from kv_cert_intervals import distance_upper, down, norm_bounds, positive_sum_bounds, up
from kv_guarded_e8_values import positive_product, radius_values, radius_words
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_page_value_residuals import PAGE, seal
from replay_kv_refined_key_scan import weight_certificate


def plus_hi(a, b):
    return np.where((a == 0.) & (b == 0.), 0., up(a + b))


@dataclass
class Headers:
    means: np.ndarray
    raw: np.ndarray
    decoded: np.ndarray

    @classmethod
    def build(cls, raw, decoded):
        # seal() encloses the difference between a BF16 estimate and the
        # true page mean and outwardly bounds its centered residual operator.
        base = seal(raw, np.zeros_like(raw))
        coded = seal(raw, decoded)
        means = (np.asarray(base.mean, dtype=np.float32).view(np.uint32) >> 16).astype("<u2")
        if not np.array_equal(expand_bf16(means), base.mean):
            raise ArithmeticError("a stored page mean is not an exact BF16 vector")
        # The decoded representation emits its own rows. Its residual therefore
        # needs the whole norm of the residual mean, rather than its rounding radius.
        norm = plus_hi(norm_bounds(coded.mean)[1], coded.mean_radius)
        return cls(means, radius_words(np.stack((base.mean_radius, base.sigma), axis=1)),
                   radius_words(np.stack((norm, coded.sigma), axis=1)))

    def prefix(self, n):
        count = n // PAGE
        return Headers(self.means[:count], self.raw[:count], self.decoded[:count])

    @property
    def mean_row_bytes(self):
        return 256

    def mean_points(self):
        return expand_bf16(self.means)


@dataclass
class CompactMeans:
    means: np.ndarray
    raw: np.ndarray
    decoded: np.ndarray
    codec: object

    @classmethod
    def from_headers(cls, headers, codec):
        packed = codec.pack(headers.means)
        diff = distance_upper(headers.mean_points(), codec.decode(packed))
        raw = headers.raw.copy()
        raw[:, 0] = radius_words(plus_hi(radius_values(raw[:, 0]), diff))
        return cls(packed, raw, headers.decoded, codec)

    @property
    def mean_row_bytes(self):
        return 79

    def mean_points(self):
        return self.codec.decode(self.means)

    def prefix(self, n):
        count = n // PAGE
        return CompactMeans(self.means[:count], self.raw[:count], self.decoded[:count], self.codec)


def mass_stats(lo, hi, pages):
    """Any real scalar t bounds ||P w|| by ||w-t1||, including a rounded t."""
    left = lo[:, :pages*PAGE].reshape(len(lo), pages, PAGE)
    right = hi[:, :pages*PAGE].reshape(len(lo), pages, PAGE)
    t = ((left + right)*.5).mean(axis=-1, keepdims=True)
    distance = np.maximum(0., np.maximum(up(t-left), up(right-t)))
    distance = np.where((left == t) & (right == t), 0., distance)
    return positive_sum_bounds(right)[1], norm_bounds(distance)[1]


def page_error(mass, spread, words):
    mean, sigma = radius_values(words).T
    return plus_hi(positive_product(mass, mean), positive_product(spread, sigma))


def normalize(raw, z, cap):
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        result = up(up(raw / z) / cap)
    return np.where((z > 0.) & (cap > 0.) & np.isfinite(result), result, np.inf)


def boxed_certificate(lo, hi, values, header, opened):
    """Tighten the ordinary value contribution without changing the emitted point or key residual."""
    baseline = weight_certificate(lo, hi, values)
    if values.cap_hi == 0. or not len(opened) or not np.all(np.isfinite(hi)):
        return baseline, None
    mass, spread = mass_stats(lo, hi, len(opened))
    opened_err = page_error(mass, spread, header.decoded)
    error = opened_err if np.all(opened) else np.where(opened[None, :], opened_err,
                                                       page_error(mass, spread, header.raw))
    limit = len(opened)*PAGE
    # This is a second upper bound on each page; safely take the minimum
    # before summing across pages and the partly filled tail.
    by_row = positive_product(hi, values.quant_radius)
    ordinary = positive_sum_bounds(by_row[:, :limit].reshape(len(lo), len(opened), PAGE))[1]
    error = np.minimum(error, ordinary)
    tail = positive_sum_bounds(by_row[:, limit:])[1]
    z = positive_sum_bounds(lo)[0]
    improved = normalize(plus_hi(positive_sum_bounds(error)[1], tail), z, values.cap_lo)
    v_upper = np.minimum(improved, baseline.value_upper)
    key_numeric = plus_hi(baseline.key_upper, baseline.numeric_upper)
    total = np.minimum(baseline.upper, plus_hi(key_numeric, v_upper))
    result = replace(baseline, upper=total, value_upper=v_upper)
    return result, (error, opened_err, z)


def split_passes(certificate):
    # 3/200 + 7/200 = 1/20 exactly.
    return bool(np.all(plus_hi(certificate.key_upper, certificate.numeric_upper) <= down(3/200))
                and np.all(certificate.value_upper <= down(7/200)))

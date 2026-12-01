// Shared checked coordinate decoder and byte-length directory for compact record layouts.
#pragma once
#include "kv_lattice_residue_common.hpp"

namespace kvcompact_detail {
using namespace kvres_detail;
inline unsigned get_bits(const uint8_t *p, int bit, int n) {
    if (!n) return 0;
    unsigned v = p[bit / 8];
    if (bit % 8 + n > 8) v |= unsigned(p[bit / 8 + 1]) << 8;
    return (v >> (bit % 8)) & ((1u << n) - 1);
}
inline void set_bits(uint8_t *p, int bit, int n, unsigned value) {
    if (!n) return;
    unsigned v = (value & ((1u << n) - 1)) << (bit % 8);
    p[bit / 8] |= uint8_t(v);
    if (bit % 8 + n > 8) p[bit / 8 + 1] |= uint8_t(v >> 8);
}
template<int free>
inline unsigned read_low(const uint8_t *head, int bit, int n) {
    if constexpr (free != 0) {
        if (bit < free) {
            int first = std::min(free - bit, n);
            return get_bits(head + 8, 2 + bit, first) | (get_bits(head + 9, 0, n - first) << first);
        }
    }
    // A nonzero row has at least 128 subsequent unary terminators. A two-byte
    // read is valid even for the final low ribbon nibble. This avoids a
    // data-dependent boundary test on every coordinate of a checked record.
    int pos = bit - free;
    const uint8_t *p = head + 9 + pos / 8;
    return ((unsigned(p[0]) | (unsigned(p[1]) << 8)) >> (pos % 8)) & ((1u << n) - 1);
}

template<bool parity, int free>
inline void decode_direct(const uint8_t *head, int size, const Modes &modes, int code, double *out) {
    int ub = 8 * low_bytes(modes) - (parity ? 6 : 0) - free;
    require(size >= 9 + (ub + 128 + 7) / 8, "truncated compact coordinate row");
    require(code > 0 && code <= 265 * 128, "invalid compact scale or header");
    uint64_t h = 0;
    for (int j = 0; j < 8; ++j) h |= uint64_t(head[j]) << (8 * j);
    int odds = int(h >> 60) | ((head[8] & 3) << 4);
    double scale = std::ldexp(double(111 * (128 + (code - 1) % 128)), (code - 1) / 128 - 155);
    Unary unary{head + 9 + ub / 8, head + size};
    if (ub % 8) {
        unary.bits = *unary.next++ >> (ub % 8);
        unary.left = 8 - ub % 8;
    }
    int lp = 0, norm2 = 0;
    for (int b = 0; b < groups; ++b) {
        int y[24], accumulated = 0, odd = (odds >> b) & 1, target = (b < 5 ? odd : 0);
        uint32_t word = b < 5 ? golay[(h >> (12 * b)) & 4095] : 0;
        for (int i = 0; i < dimension(b); ++i) {
            bool drop = parity && i + 1 == dimension(b);
            int k = modes[b] - int(drop);
            unsigned z = (unary.pop() << k) | read_low<free>(head, lp, k);
            lp += k;
            if (drop) {
                unsigned sign = z & 1, missing = target ^ accumulated ^ sign;
                z = ((z & ~1u) << 1) | (missing << 1) | sign;
            }
            require(z <= 156, "compact integer outside bounds");
            int t = (z & 1) ? -1 - int(z / 2) : int(z / 2);
            accumulated ^= t & 1;
            int bit = (word >> i) & 1;
            y[i] = b == 5 ? 4 * t + 2 * odd : (odd ? (1 - 2 * bit) * (1 + 4 * t) : 4 * t + 2 * bit);
            norm2 += (b < 5 ? 2 : 1) * y[i] * y[i];
        }
        require(accumulated == target, "compact residue parity");
        if (b < 5) for (int i = 0; i < 24; i += 2) {
            out[24 * b + i] = scale * (y[i] + y[i + 1]);
            out[24 * b + i + 1] = scale * (y[i] - y[i + 1]);
        } else for (int i = 0; i < 8; ++i) out[120 + i] = scale * y[i];
    }
    require(!(norm2 % 32) && norm2 <= 32 * 3018, "compact point outside ball");
    require(unary.next == unary.end && !unary.bits && unary.left < 8, "unused compact unary bits");
}

struct Descriptor {
    bool packed, raw, has_escape;
    int base, bits, bytes;
    static Descriptor make(bool packed, const uint8_t *actual, int count) {
        if (!packed) return {false, true, true, 0, 8, header};
        // The open record has a stable byte per slot. The sealed record can
        // select its own range using exactly its 128 chronological rows.
        if (count < R) return {true, true, true, 0, 8, 146};
        int lo = 255, hi = 0;
        bool escape = false;
        for (int i = 0; i < count; ++i) {
            if (actual[i]) { lo = std::min(lo, int(actual[i])); hi = std::max(hi, int(actual[i])); }
            else escape = true;
        }
        int span = hi ? hi - lo + 1 + int(escape) : 1;
        int bits = 0;
        while ((1 << bits) < span) ++bits;
        return {true, false, escape, hi ? lo : 0, bits, 18 + 16 * bits};
    }
    void write(uint8_t *p, const Modes &modes, const uint8_t *actual, int count) const {
        std::memset(p, 0, bytes);
        if (!packed) {
            put16(p + 142, pack_modes(modes));
            std::copy_n(actual, count, p);
            return;
        }
        put16(p, pack_modes(modes));
        p[2] = base;
        p[3] = uint8_t(bits | (has_escape << 4) | (raw << 5));
        if (raw) std::copy_n(actual, count, p + 18);
        else for (int i = 0; i < count; ++i)
            set_bits(p + 18, i * bits, bits, actual[i] ? actual[i] - base : (1 << bits) - 1);
    }
    static Descriptor read(const uint8_t *p, size_t extent, bool packed, int count) {
        if (!packed) {
            require(extent >= header, "truncated byte directory");
            return {false, true, true, 0, 8, header};
        }
        require(extent >= 18, "truncated compact directory");
        int bits = p[3] & 15;
        bool raw = p[3] & 32, escape = p[3] & 16;
        require(bits <= 8 && !(p[3] & 192) && ((count < R) == raw), "invalid directory parameters");
        require(!raw || (bits == 8 && p[2] == 0 && escape), "invalid open directory");
        int bytes = 18 + 16 * bits;
        require(extent >= size_t(bytes), "incomplete width table");
        return {true, raw, escape, p[2], bits, bytes};
    }
    int width(const uint8_t *p, int i) const {
        if (raw) return (packed ? p + 18 : p)[i];
        unsigned code = get_bits(p + 18, i * bits, bits);
        if (has_escape && code + 1 == (1u << bits)) return 0;
        unsigned length = base + code;
        require(length > 0 && length <= 254, "invalid direct row length");
        return int(length);
    }
    int prefix_at() const { return packed ? 4 : 128; }
    Modes modes(const uint8_t *p) const {
        unsigned value = get16(p + (packed ? 0 : 142));
        require(value < 4096, "invalid Rice parameters");
        Modes out{};
        for (int b = 0; b < groups; ++b) out[b] = 1 + ((value >> (2 * b)) & 3);
        return out;
    }
};
} // namespace kvcompact_detail

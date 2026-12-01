// Internal integer coordinates and shared helpers for the direct Rice wire formats.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" {
const char *kv79_error();
int kv79_read_points(const uint8_t *, size_t, uint16_t *, int16_t *);
int kv79_closest_points(const uint16_t *, size_t, uint16_t *, int16_t *);
int kv79_pack(const uint16_t *, size_t, uint8_t *, size_t *);
}

namespace kvres_detail {
constexpr int W = 128, R = 128, header = 144, groups = 6;
using Modes = std::array<int, groups>;
constexpr Modes fixed{2, 2, 2, 2, 2, 2};
struct Coords {
    uint16_t code;
    uint8_t odd = 0;
    std::array<uint16_t, 5> golay{};
    std::array<uint8_t, W> z{};
    std::array<std::array<uint16_t, 4>, groups> bits{};
};
inline const auto golay = [] {
    std::array<uint32_t, 4096> all{};
    constexpr uint32_t poly = (1u << 11) | (1u << 9) | (1u << 7) | (1u << 6) | (1u << 5) | 3u;
    for (int i = 0; i < 4096; ++i) {
        uint32_t w = 0;
        for (int j = 0; j < 12; ++j) if ((i >> j) & 1) w ^= poly << j;
        w |= uint32_t(__builtin_parity(w)) << 23;
        all[w & 4095] = w;
    }
    return all;
}();
inline void require(bool ok, const char *message) {
    if (!ok) throw std::invalid_argument(message);
}
inline void canonical(int status) {
    if (status) throw std::invalid_argument(kv79_error());
}
inline uint16_t get16(const uint8_t *p) { return uint16_t(p[0]) | (uint16_t(p[1]) << 8); }
inline void put16(uint8_t *p, unsigned x) { p[0] = uint8_t(x); p[1] = uint8_t(x >> 8); }
inline size_t aligned(size_t n) { return (n + 127) / 128 * 128; }
inline int dimension(int b) { return b < 5 ? 24 : 8; }
inline unsigned zigzag(int t) { return t >= 0 ? 2u * t : unsigned(-2 * t - 1); }

inline void coordinates(Coords &c, uint16_t code, const int16_t *p) {
    c = {};
    c.code = code;
    for (int b = 0; b < groups; ++b) {
        const int n = dimension(b);
        int y[24];
        const int16_t *point = p + 24 * b;
        if (b < 5) {
            for (int i = 0; i < n; i += 2) {
                y[i] = (point[i] + point[i + 1]) / 2;
                y[i + 1] = (point[i] - point[i + 1]) / 2;
            }
        } else std::copy_n(point, 8, y);
        const int odd = b < 5 ? (y[0] & 1) : (y[0] & 3) / 2;
        c.odd |= odd << b;
        uint32_t word = 0;
        for (int i = 0; i < n; ++i) {
            int bit = ((y[i] - odd) & 3) / 2;
            word |= uint32_t(bit) << i;
            int t = b == 5 ? (y[i] - 2 * odd) / 4 :
                    (odd ? ((1 - 2 * bit) * y[i] - 1) / 4 : (y[i] - 2 * bit) / 4);
            unsigned z = zigzag(t);
            require(z <= 156, "coordinate outside finite shell");
            c.z[24 * b + i] = uint8_t(z);
            for (int k = 1; k <= 4; ++k) c.bits[b][k - 1] += k + 1 + (z >> k);
        }
        if (b < 5) {
            require(golay[word & 4095] == word, "point has invalid Golay residues");
            c.golay[b] = word & 4095;
        }
    }
}
using Block = std::array<Coords, R>;
inline Modes adaptive_modes(const Block &block) {
    Modes modes{};
    for (int b = 0; b < groups; ++b) {
        int totals[4]{};
        for (const auto &row : block) {
            if (!row.code) continue;
            for (int k = 0; k < 4; ++k) totals[k] += row.bits[b][k];
        }
        modes[b] = 1 + int(std::min_element(totals, totals + 4) - totals);
    }
    return modes;
}
inline int direct_length(const Coords &c, const Modes &modes) {
    if (!c.code) return 1;
    int bits = 0;
    for (int b = 0; b < groups; ++b) bits += c.bits[b][modes[b] - 1];
    return 11 + (bits + 7) / 8;
}
inline uint16_t pack_modes(const Modes &modes) {
    int v = 0;
    for (int b = 0; b < groups; ++b) v |= (modes[b] - 1) << (2 * b);
    return v;
}
inline Modes unpack_modes(const uint8_t *record) {
    unsigned v = get16(record + 142);
    require(v < 4096, "invalid record Rice parameters");
    Modes modes{};
    for (int b = 0; b < groups; ++b) modes[b] = 1 + ((v >> (2 * b)) & 3);
    return modes;
}
inline int low_bytes(const Modes &modes) {
    int bits = 0;
    for (int b = 0; b < groups; ++b) bits += dimension(b) * modes[b];
    return bits / 8;
}
struct Unary {
    const uint8_t *next, *end;
    uint64_t bits = 0;
    unsigned left = 0;
    unsigned pop() {
        unsigned q = 0;
        while (!bits) {
            q += left;
            require(next < end && q <= 156, "invalid unary quotient");
            size_t n = std::min<size_t>(8, end - next);
            if (n == 8) {
                std::memcpy(&bits, next, sizeof(bits));
#if __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
                bits = __builtin_bswap64(bits);
#endif
            } else for (size_t i = 0; i < n; ++i) bits |= uint64_t(next[i]) << (8 * i);
            left = unsigned(8 * n);
            next += n;
        }
        const unsigned zeros = __builtin_ctzll(bits);
        if (zeros == 63) bits = 0;
        else bits >>= zeros + 1;
        left -= zeros + 1;
        return q + zeros;
    }
};
inline uint8_t read_escape(const uint8_t *data, double *out) {
    uint8_t plain[79];
    std::memcpy(plain, data, sizeof(plain));
    uint8_t tag = plain[78] >> 6;
    plain[78] &= 63;
    uint16_t code;
    int16_t points[W];
    canonical(kv79_read_points(plain, 1, &code, points));
    if (!code) std::fill_n(out, W, 0.);
    else {
        double scale = std::ldexp(double(111 * (128 + (code - 1) % 128)), (code - 1) / 128 - 155);
        for (int i = 0; i < W; ++i) out[i] = scale * points[i];
    }
    return tag;
}

template<class Input> void prepare(const Input *input, int n, Block &block);
template<> inline void prepare(const uint8_t *input, int n, Block &block) {
    uint16_t codes[R]; int16_t points[R * W];
    canonical(kv79_read_points(input, n, codes, points));
    for (int i = 0; i < n; ++i) coordinates(block[i], codes[i], points + W * i);
}
template<> inline void prepare(const uint16_t *input, int n, Block &block) {
    uint16_t codes[R]; int16_t points[R * W];
    canonical(kv79_closest_points(input, n, codes, points));
    for (int i = 0; i < n; ++i) coordinates(block[i], codes[i], points + W * i);
}
inline void write_escape(const uint8_t *input, uint8_t *out) { std::memcpy(out, input, 79); }
inline void write_escape(const uint16_t *input, uint8_t *out) {
    size_t wide;
    canonical(kv79_pack(input, 1, out, &wide));
}
} // namespace kvres_detail

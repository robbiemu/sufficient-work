// Physical implementation of the eight-rank BF16 suffix bitstream.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace {
using Wide = unsigned __int128;
constexpr unsigned group = 8;
constexpr unsigned first_finite = 0x0080;
constexpr unsigned last_finite = 0xff7f;

unsigned ordered(uint16_t word) {
    return word ^ (word & 0x8000u ? 0xffffu : 0x8000u);
}

uint16_t word_at(unsigned order) {
    return uint16_t(order ^ (order < 0x8000u ? 0xffffu : 0x8000u));
}

unsigned bit_length(Wide x) {
    const uint64_t high = uint64_t(x >> 64);
    if (high) return 128u - unsigned(__builtin_clzll(high));
    const uint64_t low = uint64_t(x);
    return low ? 64u - unsigned(__builtin_clzll(low)) : 0u;
}

bool radices_for(const uint16_t* lower, const uint16_t* upper, unsigned (&radices)[group], Wide& cap) {
    cap = 1;
    for (unsigned i = 0; i < group; ++i) {
        if (lower[i] < first_finite || upper[i] > last_finite || lower[i] > upper[i]) return false;
        radices[i] = unsigned(upper[i]) - lower[i] + 1;
        cap *= radices[i];
    }
    return true;
}

bool write_bits(uint8_t* bytes, size_t limit, size_t& bit, Wide code, unsigned count) {
    if (count > limit - bit) return false;
    while (count) {
        const unsigned room = 8u - unsigned(bit % 8);
        const unsigned n = std::min(room, count);
        const unsigned mask = (1u << n) - 1;
        bytes[bit / 8] |= uint8_t((unsigned(code) & mask) << (bit % 8));
        code >>= n;
        bit += n;
        count -= n;
    }
    return true;
}

bool read_bits(const uint8_t* bytes, size_t limit, size_t& bit, Wide& code, unsigned count) {
    code = 0;
    if (count > limit - bit) return false;
    unsigned received = 0;
    while (count) {
        const unsigned room = 8u - unsigned(bit % 8);
        const unsigned n = std::min(room, count);
        const unsigned mask = (1u << n) - 1;
        code |= Wide((unsigned(bytes[bit / 8]) >> (bit % 8)) & mask) << received;
        bit += n;
        received += n;
        count -= n;
    }
    return true;
}

template<class Code>
void reconstruct(Code code, const uint16_t* lower, const unsigned (&radices)[group], uint16_t* words) {
    for (unsigned i = 0; i < group; ++i) {
        const unsigned digit = unsigned(code % radices[i]);
        code /= radices[i];
        words[i] = word_at(unsigned(lower[i]) + digit);
    }
}
}  // namespace

extern "C" bool kv_mixed_rank_pack(const uint16_t* words, const uint16_t* lower, const uint16_t* upper,
                                   size_t n, uint8_t* bytes, size_t capacity, size_t* used_bits) {
    if (n % group) return false;
    std::memset(bytes, 0, capacity);
    size_t bit = 0;
    for (size_t j = 0; j < n; j += group) {
        unsigned radix[group];
        Wide cap, code = 0;
        if (!radices_for(lower + j, upper + j, radix, cap)) return false;
        for (unsigned i = group; i-- > 0;) {
            const unsigned order = ordered(words[j + i]);
            if (order < lower[j + i] || order > upper[j + i]) return false;
            code = code * radix[i] + (order - lower[j + i]);
        }
        if (!write_bits(bytes, 8 * capacity, bit, code, bit_length(cap - 1))) return false;
    }
    *used_bits = bit;
    return true;
}

extern "C" bool kv_mixed_rank_unpack(const uint8_t* bytes, size_t n_bytes, const uint16_t* lower,
                                     const uint16_t* upper, size_t n, uint16_t* words) {
    if (n % group) return false;
    size_t bit = 0;
    for (size_t j = 0; j < n; j += group) {
        unsigned radix[group];
        Wide cap, code;
        if (!radices_for(lower + j, upper + j, radix, cap)) return false;
        const unsigned width = bit_length(cap - 1);
        if (!read_bits(bytes, 8 * n_bytes, bit, code, width) || code >= cap) return false;
        if (width <= 64) reconstruct(uint64_t(code), lower + j, radix, words + j);
        else reconstruct(code, lower + j, radix, words + j);
    }
    if ((bit + 7) / 8 != n_bytes) return false;
    return bit % 8 == 0 || bytes[n_bytes - 1] >> (bit % 8) == 0;
}

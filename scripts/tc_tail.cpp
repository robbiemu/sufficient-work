// C2 exact short-tail front end. Native-endian IEEE binary32 input bytes.
// Requires GCC/Clang signed and unsigned 128-bit integers.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>

namespace {
using i128 = __int128;
using u128 = unsigned __int128;

struct Dyadic {
    uint32_t magnitude;
    int exponent;
    bool negative;
};

Dyadic decode(const unsigned char* bytes) {
    uint32_t bits;
    std::memcpy(&bits, bytes, sizeof(bits));
    const int e = (bits >> 23) & 255;
    const uint32_t m = (bits & 0x7fffffu) | (e ? 0x800000u : 0u);
    // e == 255 has sentinel exponent 105, beyond every finite value.
    return {m, e ? e - 150 : -149, (bits >> 31) != 0};
}

bool lift(const unsigned char* src, int size, int bits, int64_t* dst, int32_t& shift) {
    shift = 0;
    for (int k = 0; k < size; ++k) {
        const Dyadic z = decode(src + 4*k);
        if (z.exponent == 105) return false;
        if (z.magnitude) {
            const int need = -z.exponent - __builtin_ctz(z.magnitude);
            if (need > shift) shift = need;
        }
    }
    const uint64_t limit = (uint64_t{1} << bits) - 1;
    for (int k = 0; k < size; ++k) {
        const Dyadic z = decode(src + 4*k);
        uint64_t mag = z.magnitude;
        if (mag) {
            const int s = z.exponent + shift;
            if (s < 0) {
                // By construction -s <= ctz(mag) <= 23.
                if (s < -23) return false;
                mag >>= -s;
            } else {
                if (s >= bits || mag > (limit >> s)) return false;
                mag <<= s;
            }
        }
        dst[k] = z.negative ? -int64_t(mag) : int64_t(mag);
    }
    return true;
}

// Export x modulo 2^128 as two native uint64 values, low word first.
// No signed shift of a negative value or narrowing to a signed type.
void emit(uint64_t*& out, i128 x) {
    const u128 u = static_cast<u128>(x);
    *out++ = static_cast<uint64_t>(u);
    *out++ = static_cast<uint64_t>(u >> 64);
}
}  // namespace

// Caller provides stable contiguous buffers, checked by tc_tail_native.py.
// shifts[2], weights[m*w + m] (row-major tail then peaks), and
// out[2*(1 + w*(w+1)/2 + 2*w*m)] (energy, Gram triangle, split cross terms).
extern "C" int tc_contract(int n, int m, int d, int p, const unsigned char* x,
                           const unsigned char* raw, const int8_t* prefix,
                           int32_t* shifts, int64_t* weights, uint64_t* out) noexcept {
    if (n < 1 || n > 1024 || m < 1 || m > 1024 || d < 1 || d > 1024 ||
        p < 0 || p >= d || d - p > 4 || !x || !raw || (p && !prefix) ||
        !shifts || !weights || !out) return 1;
    const int w = d - p;
    try {
        std::unique_ptr<int64_t[]> a(new int64_t[n*d]), b(new int64_t[m*d]);
        std::unique_ptr<i128[]> t(new i128[d]);
        if (!lift(x, n*d, 52, a.get(), shifts[0])) return 2;
        if (!lift(raw, m*d, 31, b.get(), shifts[1])) return 3;

        i128 energy = 0;
        for (int k = 0; k < n*d; ++k) energy += i128(a[k])*a[k];
        if (!energy) return 4;
        emit(out, energy);  // E < 2^(20+2*52) = 2^124.

        for (int i = 0; i < m; ++i) {
            int64_t* row = b.get() + i*d;
            int64_t peak = 1;
            for (int k = 0; k < d; ++k)
                peak = std::max(peak, row[k] < 0 ? -row[k] : row[k]);
            weights[m*w + i] = peak;
            std::copy_n(row + p, w, weights + i*w);
            for (int k = 0; k < p; ++k) {
                const int q = prefix[i*p+k];
                if (q < -3 || q > 3) return 5;
                row[k] = peak*q - 3*row[k];  // magnitude < 2^34
            }
        }

        uint64_t* cross = out + w*(w+1);
        constexpr i128 base = i128(1) << 62;
        for (int j = p; j < d; ++j) {
            std::fill_n(t.get(), j+1, i128(0));
            for (int r = 0; r < n; ++r) {
                const int64_t* row = a.get() + r*d;
                for (int k = 0; k <= j; ++k)
                    t[k] += i128(row[j])*row[k];  // magnitude < 2^114
            }
            for (int k = p; k <= j; ++k) emit(out, t[k]);
            for (int i = 0; i < m; ++i) {
                i128 lo = 0, hi = 0;
                for (int k = 0; k < p; ++k) {
                    const int64_t f = b[i*d+k];
                    // Truncating division gives signed limbs < 2^62 and 2^52
                    // in magnitude. Even partial sums are < 2^106 and 2^96.
                    lo += (t[k] % base)*f;
                    hi += (t[k] / base)*f;
                }
                emit(cross, lo);
                emit(cross, hi);
            }
        }
        return 0;
    } catch (const std::bad_alloc&) {
        return 6;
    }
}

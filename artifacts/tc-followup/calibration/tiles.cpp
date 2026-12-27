// Dense and sparse int8 contractions for a single caller on one AArch64 CPU.
// Every product returns signed int32. The driver checks shapes and accumulator bounds.
#include <arm_neon.h>
#include <cstdint>
#include <vector>

using i8 = std::int8_t;
using i32 = std::int32_t;

static void pack(const i8* x, int m, int k, i8* out) {
    // Groups of eight rows, then chunks of eight inner coordinates per row.
    for (int row = 0; row < m; row += 8) {
        for (int j = 0; j < k; j += 16) {
            for (int i = 0; i < 8; i += 2) {
                auto a = vreinterpretq_s64_s8(vld1q_s8(x + (row + i) * k + j));
                auto b = vreinterpretq_s64_s8(vld1q_s8(x + (row + i + 1) * k + j));
                auto target = out + row * k + j * 8 + i * 8;
                vst1q_s8(target, vreinterpretq_s8_s64(vzip1q_s64(a,b)));
                vst1q_s8(target + 64, vreinterpretq_s8_s64(vzip2q_s64(a,b)));
            }
        }
    }
}

static inline void write4(i32* y, int stride, int32x4_t x, int32x4_t z) {
    auto a = vreinterpretq_s64_s32(x), b = vreinterpretq_s64_s32(z);
    vst1q_s32(y, vreinterpretq_s32_s64(vzip1q_s64(a,b)));
    vst1q_s32(y+stride, vreinterpretq_s32_s64(vzip2q_s64(a,b)));
}

extern "C" int dense(const i8* x, const i8* y, i32* result, int m, int n, int k) {
    if (m <= 0 || m > 16384 || n <= 0 || n > 256 || k <= 0 || k > 8192 ||
        m % 8 || n % 8 || k % 16) return 1;
    try {
        std::vector<i8> a(m*k), b(n*k);
        pack(x, m, k, a.data());
        pack(y, n, k, b.data());
        for (int i = 0; i < m; i += 8) {
            for (int j = 0; j < n; j += 8) {
                const i8* u = a.data() + i*k;
                const i8* v = b.data() + j*k;
                int32x4_t sum[4][4]{};
                for (int s = 0; s < k; s += 8, u += 64, v += 64) {
                    int8x16_t by[4];
                    for (int col = 0; col < 4; ++col)
                        by[col] = vld1q_s8(v+16*col);
                    for (int row = 0; row < 4; ++row) {
                        auto ax = vld1q_s8(u+16*row);
                        for (int col = 0; col < 4; ++col)
                            sum[row][col] = vmmlaq_s32(sum[row][col],ax,by[col]);
                    }
                }
                for (int row = 0; row < 4; ++row) {
                    i32* target = result + (i+2*row)*n + j;
                    write4(target, n, sum[row][0], sum[row][1]);
                    write4(target+4, n, sum[row][2], sum[row][3]);
                }
            }
        }
    } catch (...) { return 2; }
    return 0;
}

static inline int32x4_t add4(int32x4_t z, int16x4_t v, std::int16_t delta) {
    return vmlal_n_s16(z, v, delta);
}

extern "C" int sparse(const i8* before, const i8* after, const i8* transposed,
                      i32* result, int m, int n, int k) {
    if (m <= 0 || m > 16384 || n <= 0 || n > 16384 || k <= 0 || k > 8192 || n%16)
        return 1;
    // Per-row posting list. The int16 difference allows a change of up to 255.
    int idx[8192];
    std::int16_t delta[8192];
    for (int i = 0; i < m; ++i) {
        int count = 0;
        for (int s = 0; s < k; ++s) {
            int diff = int(after[i*k+s]) - int(before[i*k+s]);
            if (diff) {
                idx[count] = s*n;
                delta[count++] = static_cast<std::int16_t>(diff);
            }
        }
        for (int col = 0; col < n; col += 64) {
            int32x4_t sums[16]{};
            const int lanes = n-col < 64 ? (n-col)/4 : 16;
            for (int h = 0; h < count; ++h) {
                const i8* x = transposed + idx[h] + col;
                const auto change = delta[h];
                for (int lane = 0; lane < lanes; lane += 4) {
                    auto p = vld1q_s8(x+4*lane);
                    auto a = vmovl_s8(vget_low_s8(p)), b = vmovl_high_s8(p);
                    sums[lane] = add4(sums[lane], vget_low_s16(a), change);
                    sums[lane+1] = add4(sums[lane+1], vget_high_s16(a), change);
                    sums[lane+2] = add4(sums[lane+2], vget_low_s16(b), change);
                    sums[lane+3] = add4(sums[lane+3], vget_high_s16(b), change);
                }
            }
            for (int lane = 0; lane < lanes; ++lane)
                vst1q_s32(result + i*n + col + 4*lane, sums[lane]);
        }
    }
    return 0;
}

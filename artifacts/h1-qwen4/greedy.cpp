// Single-threaded integer sign selection. See fallback.md for input promises.
#include <algorithm>
#include <cstdint>
#include <memory>
#include <new>

extern "C" int greedy(int m, int d, const int8_t *A, const int32_t *r, int Q,
                      int beta_num, int beta_den, int8_t *out) {
    constexpr int limit = 1 << 20;
    if (!A || !r || !out || m < 1 || m > 16384 || d < 1 || d > 512 ||
        Q < 1 || Q > limit || beta_num < 1 || beta_num > limit ||
        beta_den < 1 || beta_den > limit)
        return 1;
    for (int p = 0; p < d * d; ++p)
        if (A[p] != -1 && A[p] != 1) return 2;
    for (int i = 0; i < m; ++i) {
        int64_t norm2 = 0;
        for (int j = 0; j < d; ++j) {
            const int64_t v = r[i * d + j];
            if (v < -Q || v > Q) return 3;
            norm2 += v * v;
        }
        if (norm2 > int64_t(Q) * Q) return 3;
    }

    int shift = 0;
    while ((1 << shift) < 16 * d) ++shift;
    const int64_t B = 1 << shift;
    const __int128 h = int64_t(beta_den) * Q;
    const auto coefficient = [&](int32_t v) {
        const __int128 n = int64_t(beta_num) * v;
        return int((3 * B * n * h) / (3 * h * h + n * n));
    };

    std::unique_ptr<int64_t[]> weights(new (std::nothrow) int64_t[2 * m * d]);
    if (!weights) return 4;
    std::fill_n(weights.get(), 2 * m * d, B);
    int k[16384];
    for (int i = 0; i < m; ++i) k[i] = coefficient(r[i * d]);

    // Initially both orientations have equal weight. Each update also
    // scores the next column. The last update cannot affect a choice.
    int64_t score = 0;
    for (int j = 0; j < d; ++j) {
        const int s = score > 0 ? -1 : 1;
        out[j] = int8_t(s);
        if (j + 1 == d) break;
        int a[512], next[512];
        for (int p = 0; p < d; ++p) {
            a[p] = A[p * d + j];
            next[p] = A[p * d + j + 1];
        }
        score = 0;
        for (int i = 0; i < m; ++i) {
            int64_t *plus = weights.get() + 2 * i * d;
            int64_t *minus = plus + d;
            const int t = s * k[i];
            int64_t row = 0;
            for (int p = 0; p < d; ++p) {
                const int delta = a[p] * t;
                const int64_t u = (plus[p] * (B + delta) + B - 1) >> shift;
                const int64_t v = (minus[p] * (B - delta) + B - 1) >> shift;
                plus[p] = u;
                minus[p] = v;
                row += next[p] == 1 ? u - v : v - u;
            }
            k[i] = coefficient(r[i * d + j + 1]);
            score += row * k[i];
        }
    }
    return 0;
}

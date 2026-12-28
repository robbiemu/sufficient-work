// C++17. Compile without reassociation or contraction. See tc-strict-product.md.
#include <algorithm>
#include <cfenv>
#include <limits>

#ifdef __FAST_MATH__
#error "Requires IEEE round-to-nearest without fast math"
#endif

static_assert(std::numeric_limits<float>::is_iec559 && std::numeric_limits<float>::digits == 24);
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

namespace {
constexpr int lanes = 16;

// Each input contributes to one lane. At most d/16 additions precede
// the horizontal sum. Blocking examples only reuses a weight row.
template<class T, int block>
void tile(int n, int c, int d, const float* w, const float* x, double* out) {
    int i = 0;
    for (; i + block <= n; i += block) {
        for (int j = 0; j < c; ++j) {
            T sum[block][lanes] = {};
            for (int k = 0; k < d; k += lanes)
                for (int b = 0; b < block; ++b)
                    for (int l = 0; l < lanes; ++l)
                        sum[b][l] += T(w[j*d+k+l]) * T(x[(i+b)*d+k+l]);
            for (int b = 0; b < block; ++b) {
                T z = 0;
                for (T v : sum[b]) z += v;
                out[(i+b)*c+j] = z;
            }
        }
    }
    if constexpr (block > 1)
        if (i < n) tile<T,1>(n-i, c, d, w, x+i*d, out+i*c);
}
}

extern "C" int head(int wide, int n, int c, int d, const float* w, const float* x, double* out) {
    if (std::fegetround() != FE_TONEAREST || d % lanes || d < 1 || d > 1024 ||
        n < 1 || n > 4096 || c < 1 || c > 200000) return 1;
    if (wide) tile<double,2>(n, c, d, w, x, out);
    else tile<float,4>(n, c, d, w, x, out);
    return 0;
}

// Compute exp(z - anchor) for guarded inputs. Positive Taylor series for
// exp(a), a in [0,1/2], reciprocal and nine squarings. No libm exp.
extern "C" int masses(int n, int c, double* data) {
    if (std::fegetround() != FE_TONEAREST || n < 1 || n > 4096 || c < 1 || c > 200000) return 1;
    for (int i = 0; i < n; ++i) {
        double* row = data + i*c;
        double anchor = *std::max_element(row, row+c);
        if (!(anchor - *std::min_element(row, row+c) <= 256.0)) return 1;
        for (int j = 0; j < c; ++j) {
            double a = (anchor - row[j]) / 512.0;
            double p = 1;
            for (int k = 16; k >= 1; --k) p = 1 + (a / k) * p;
            double z = 1 / p;
            for (int k = 0; k < 9; ++k) z *= z;
            row[j] = z;
        }
    }
    return 0;
}

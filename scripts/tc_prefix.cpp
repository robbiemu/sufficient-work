// Fixed-order binary64 verifier and exact bounded-integer screen.
// Compile without reassociation or contraction. See drafts/tc-fast-prefix.md.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#ifdef __FAST_MATH__
#error "Requires strict IEEE arithmetic"
#endif
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

namespace {
constexpr int unit = 1 << 27;

// C = A B. Vectorize independent outputs, preserving the order within each dot.
// A may be transposed. B and C have contiguous rows.
template<int rows = 4>
void product(int m, int p, int k, const double* a, int row, int col,
             const double* b, double* c) {
    int i = 0;
    for (; i + rows <= m; i += rows) {
        int j = 0;
        for (; j + 8 <= k; j += 8) {
            double s[rows][8] = {};
            for (int h = 0; h < p; ++h)
                for (int r = 0; r < rows; ++r)
                    for (int t = 0; t < 8; ++t)
                        s[r][t] += a[(i+r)*row+h*col] * b[h*k+j+t];
            for (int r = 0; r < rows; ++r)
                std::copy_n(s[r], 8, c+(i+r)*k+j);
        }
        for (; j < k; ++j)
            for (int r = 0; r < rows; ++r) {
                double s = 0;
                for (int h = 0; h < p; ++h) s += a[(i+r)*row+h*col] * b[h*k+j];
                c[(i+r)*k+j] = s;
            }
    }
    if constexpr (rows > 1)
        if (i < m) product<1>(m-i, p, k, a+i*row, row, col, b, c+i*k);
}

// Nonnegative arguments only. The guards below keep nonzeros normal.
double up(double a) { return a == 0 ? 0 : std::nextafter(a, INFINITY); }
double add(double a, double b) { return up(a+b); }
double mul(double a, double b) { return up(a*b); }
double norm(double ss) { return up(std::sqrt(mul(ss, 1 + 0x1p-40))); }
bool bounded(double a, double lo, double hi) {
    return a == 0 || (std::abs(a) >= lo && std::abs(a) <= hi);
}
}

// x: n*d, y: n*k (trial for columns start..start+k-1), z: d*k and r: n*k.
// Caller provides space for the full packet through start+k, preserving the
// header and earlier records. Return global stored width, or zero on failure.
extern "C" int certify_range(int n, int d, int start, int k, const double* x,
                             const double* y, double* z, double* r, char* data) {
    if (std::fegetround() != FE_TONEAREST || n < 1 || n > 1024 ||
        k < 1 || d < k || d > 1024 || start < 0 || start > d-k) return 0;
    double energy = 0;
    for (int i = 0; i < n; ++i) {
        double row = 0;
        for (int j = 0; j < d; ++j) {
            double a = x[i*d+j];
            if (!bounded(a, 0x1p-60, 0x1p60)) return 0;
            row += a*a;
        }
        energy += row;
    }
    if (energy == 0) return 0;
    for (int i = 0; i < n*k; ++i)
        if (!bounded(y[i], 0x1p-80, 0x1p80)) return 0;

    double lam = energy / (50*d);
    double dl = mul((n+d+2)*0x1p-52, lam);
    double low = std::nextafter(lam-dl, 0.);
    double xn = norm(energy);
    double gain = up(xn/low);
    double tail = up(xn / (2*std::nextafter(std::sqrt(low), 0.)));
    product(d, n, k, x, 1, d, y, z);
    const int first = std::max(1, start);
    const int begin = 16 + 2*first*(first-1) + 8*(first-1);
    int offset = begin;
    double lost[1024] = {};
    int stored = start+k;
    for (int j = first; j < start+k; ++j) {
        int col = j-start;
        for (int i = 0; i < j; ++i) {
            double a = unit*z[i*k+col], t = std::nearbyint(-a);
            if (t < -0x1p31 || t >= 0x1p31) {
                stored = j;
                break;
            }
            int32_t v = int32_t(t);
            std::memcpy(data+offset, &v, 4);
            offset += 4;
            lost[j] += (t+a)*(t+a);
            z[i*k+col] = 0;
        }
        if (stored == j) break;
        offset += 8;
    }
    product(n, d, k, x, d, 1, z, r);
    offset = begin;
    for (int j = first; j < stored; ++j) {
        int col = j-start;
        double ys = 0, xs = 0, zs = 0, rs = 0;
        for (int i = 0; i < n; ++i) {
            double a = x[i*d+j], b = y[i*k+col];
            double v = (a - lam*b) - r[i*k+col];
            xs += a*a;
            ys += b*b;
            rs += v*v;
        }
        for (int i = j; i < d; ++i) zs += z[i*k+col]*z[i*k+col];
        double yn = norm(ys);
        double dz = mul((n+1)*0x1p-52, mul(xn, yn));
        double size = add(norm(xs), add(mul(lam, yn), mul(xn, norm(zs))));
        double dr = add(mul((d+3)*0x1p-52, size), mul(dl, yn));
        double err = add(mul(dz, add(1, tail)), mul(gain, add(norm(rs), dr)));
        double e = std::ceil(add(norm(lost[j]), mul(unit, err)));
        if (!(e < 0x1p64)) return j;
        uint64_t radius = uint64_t(e);
        offset += 4*j;
        std::memcpy(data+offset, &radius, 8);
        offset += 8;
    }
    return stored;
}

extern "C" int certify(int n, int d, int k, const double* x, const double* y,
                       double* z, double* r, char* data) {
    return certify_range(n, d, 0, k, x, y, z, r, data);
}

// Header, shapes and row finiteness checked by the Python wrapper. Return
// distinct bytes read or zero for a complete retry with unbounded integers.
extern "C" int readout(int m, int d, int k, const double* raw, const char* data,
                       int8_t* codes, int64_t* lengths, int64_t* traffic) {
    using wide = __int128;
    if (m < 1 || m > 1024 || k < 1 || d < k || d > 1024) return 0;
    int read = 16;
    *traffic = 16;
    for (int i = 0; i < m; ++i) {
        const double* row = raw + i*d;
        double peak = 0;
        for (int j = 0; j < d; ++j) {
            if (!bounded(row[j], 0x1p-126, 0x1p128)) return 0;
            peak = std::max(peak, std::abs(row[j]));
        }
        int exp = 0;
        std::frexp(peak, &exp);
        double factor = std::ldexp(1., 34-exp);
        int64_t width = peak == 0 ? 1 : int64_t(peak*factor);
        if (peak && peak*factor != width) return 0;
        int64_t f[1024];
        wide ss = 0, base = wide(width)*unit;
        int offset = 16;
        lengths[i] = 0;
        for (int j = 0; j < k; ++j) {
            double value = row[j]*factor;
            int64_t b = int64_t(value);
            if (value != b) return 0;
            wide c = 3*wide(b)*unit;
            uint64_t e = 0;
            if (j) {
                for (int h = 0; h < j; ++h) {
                    int32_t t;
                    std::memcpy(&t, data+offset, 4);
                    offset += 4;
                    c += wide(f[h])*t;
                }
                std::memcpy(&e, data+offset, 8);
                offset += 8;
                *traffic += 4*j+8;
                if (e > (1u << 20)) return 0;
            }
            int q = -3;
            while (q < 3 && (2*c > (2*q+1)*base || (2*c == (2*q+1)*base && q%2))) ++q;
            wide left = 2*c-(2*q-1)*base, right = (2*q+1)*base-2*c;
            wide gap = q == -3 ? right : q == 3 ? left : std::min(left, right);
            if (j && (gap <= 0 || (gap < (wide(1)<<63) && gap*gap <= 4*wide(e)*e*ss))) break;
            codes[i*d+j] = int8_t(q);
            lengths[i] = j+1;
            f[j] = q*width-3*b;
            ss += wide(f[j])*f[j];
        }
        read = std::max(read, offset);
    }
    return read;
}

// One translation unit. Reuse the reviewed strict dot and prefix packet kernels.
// Compile this file alone with -fno-fast-math -ffp-contract=off.
#include "tc_prefix.cpp"
#include <vector>

namespace {
constexpr int block = 32;
constexpr double twice_u = 0x1p-52;

// Trial keys are n by (d-p). The suffix Gram matrix never includes damping.
// Key and rounding-error bounds are independent of the quality of the trial.
double verify_keys(int n, int d, int p, const double* x, const double* y,
                   double* error, double* length) {
    int w = d-p;
    double energy = 0;
    for (int i = 0; i < n; ++i) {
        double row = 0;
        for (int j = 0; j < d; ++j) {
            double a = x[i*d+j];
            if (!bounded(a, 0x1p-60, 0x1p60)) return -1;
            row += a*a;
        }
        energy += row;
    }
    if (energy == 0) return -1;
    for (int i = 0; i < n*w; ++i)
        if (!bounded(y[i], 0x1p-80, 0x1p80)) return -1;

    double lam = energy / (50*d);
    double dl = mul((n+d+2)*twice_u, lam);
    double low = std::nextafter(lam-dl, 0.);
    double a = norm(energy);
    double path = (n+block+(w+block-1)/block+10)*twice_u;
    std::vector<double> gram(n*n), delta(n*n), b(n*block), bt(n*block);
    std::vector<double> yt(n*block), past(n*block), local(n*block), z(block*block);
    for (int end = d; end > p; end -= block) {
        int begin = std::max(p, end-block);
        int k = end-begin;
        for (int i = 0; i < n; ++i) {
            std::copy_n(x+i*d+begin, k, b.data()+i*k);
            std::copy_n(y+i*w+(begin-p), k, yt.data()+i*k);
        }
        // All columns beyond this block are represented by gram. Within
        // the block use only the columns at or after the current step.
        product(n, n, k, gram.data(), n, 1, yt.data(), past.data());
        product(k, n, k, b.data(), 1, k, yt.data(), z.data());
        for (int i = 0; i < k; ++i)
            std::fill(z.data()+i*k+i+1, z.data()+(i+1)*k, 0.);
        product(n, k, k, b.data(), k, 1, z.data(), local.data());
        for (int j = 0; j < k; ++j) {
            double xs = 0, ys = 0, rs = 0;
            for (int i = 0; i < n; ++i) {
                int h = i*k+j;
                double r = ((b[h]-lam*yt[h])-past[h])-local[h];
                xs += b[h]*b[h];
                ys += yt[h]*yt[h];
                rs += r*r;
            }
            double yn = norm(ys);
            double size = add(norm(xs), mul(add(lam, mul(a, a)), yn));
            double dr = add(mul(dl, yn), mul(path, size));
            length[begin+j-p] = yn;
            error[begin+j-p] = up(add(norm(rs), dr)/low);
        }
        if (begin == p) break;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < k; ++j) bt[j*n+i] = b[i*k+j];
        product(n, k, n, b.data(), k, 1, bt.data(), delta.data());
        for (int i = 0; i < n*n; ++i) gram[i] += delta[i];
    }
    // Bound absolute error in every prefix moment times the exact key norm.
    double dp = mul((12+8*(d+1))*twice_u, mul(a, up(std::sqrt(double(d)))));
    return up(dp/(2*std::nextafter(std::sqrt(low), 0.)));
}

// The unchecked specialization is a timing control, never a certificate.
template<bool checked>
int sweep(int n, int d, int m, int p, const double* x, const double* raw, const double* y,
          int8_t* codes, double* error, double* length, double* center, double* radius,
          const double* verified_propagation) {
    if (n < 1 || n > 1024 || d < 2 || d > 1024 || m < 1 || m > 1024 ||
        p < 1 || p >= d || std::fegetround() != FE_TONEAREST) return -1;
    // The split reader supplies only bounds already proved for these exact
    // keys, activations, damping and column positions. The default rechecks.
    double propagated = checked ? (verified_propagation ? *verified_propagation :
                                  verify_keys(n, d, p, x, y, error, length)) : 0;
    if (propagated < 0) return -1;
    int w = d-p;
    std::vector<double> scale(m), moment(n*m), f(m), dot(m), squares(m);
    for (int i = 0; i < m; ++i) {
        double peak = 0;
        for (int j = 0; j < d; ++j) {
            double v = raw[i*d+j];
            if (!bounded(v, 0x1p-60, 0x1p60)) return -1;
            peak = std::max(peak, std::abs(v));
        }
        scale[i] = peak == 0 ? 1 : peak;
    }
    for (int j = 0; j < d; ++j) {
        if (j >= p) {
            std::fill(dot.begin(), dot.end(), 0.);
            if constexpr (checked) std::fill(squares.begin(), squares.end(), 0.);
            for (int h = 0; h < n; ++h) {
                double key = y[h*w+j-p];
                for (int i = 0; i < m; ++i) {
                    double z = moment[h*m+i];
                    dot[i] += key*z;
                    if constexpr (checked) squares[i] += z*z;
                }
            }
        }
        bool stop = false;
        for (int i = 0; i < m; ++i) {
            int h = i*d+j;
            double b = 3*raw[h]/scale[i];
            if (j >= p) {
                double c = b-dot[i];
                if (!std::isfinite(c)) return -1;
                int q = int(std::nearbyint(std::clamp(c, -3., 3.)));
                if constexpr (checked) {
                    double pn = norm(squares[i]);
                    double round = mul((n+2)*twice_u, add(4., mul(length[j-p], pn)));
                    double e = add(add(propagated, mul(error[j-p], pn)), add(2*twice_u, round));
                    double gap = q == -3 ? -2.5-c : q == 3 ? c-2.5 : std::min(c-(q-.5), q+.5-c);
                    if (!(gap > 0 && std::nextafter(gap, -INFINITY) > e)) stop = true;
                    if (center) center[h] = c;
                    if (radius) radius[h] = e;
                }
                codes[h] = int8_t(q);
            }
            if (codes[h] < -3 || codes[h] > 3) return -1;
            f[i] = codes[h]-b;
        }
        if (stop) return j;  // caller discards all code slots at and after j
        if (j+1 == d) break;
        for (int h = 0; h < n; ++h)
            for (int i = 0; i < m; ++i) moment[h*m+i] += x[h*d+j]*f[i];
    }
    return d;
}
}

// Inputs are validated binary32 arrays widened to binary64. The first p
// columns in codes must have been certified on the same original arrays.
extern "C" int moments(int checked, int n, int d, int m, int p,
                       const double* x, const double* raw, const double* y, int8_t* codes,
                       double* error, double* length, double* center, double* radius) {
    if (!x || !raw || !y || !codes || !error || !length) return -1;
    try {
        return (checked ? sweep<true> : sweep<false>)(n, d, m, p, x, raw, y, codes,
                                                     error, length, center, radius, nullptr);
    } catch (...) {
        return -1;
    }
}

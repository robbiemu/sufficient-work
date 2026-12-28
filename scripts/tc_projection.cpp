// Split a checked solve into validation, weight-independent retention and
// readout on later weight batches. Build just this translation unit with
// -fno-fast-math -ffp-contract=off. See drafts/tc-projected-keys.md.
#include "tc_moments.cpp"

// Caller keeps arrays frozen. p is the first suffix column (zero based).
extern "C" double check_keys(int n, int d, int p, const double* x, const double* y,
                             double* error, double* length) {
    if (n < 1 || n > 1024 || d < 2 || d > 1024 || p < 1 || p >= d ||
        !x || !y || !error || !length || std::fegetround() != FE_TONEAREST) return -1;
    try {
        return verify_keys(n, d, p, x, y, error, length);
    } catch (...) {
        return -1;
    }
}

// Internal reader for the replay. y, error, length and propagation must
// come from check_keys on these inputs, with any storage error included.
// This is not a validator for an externally supplied cache.
extern "C" int read_keys(int n, int d, int m, int p, const double* x, const double* raw,
                         const double* y, int8_t* codes, double* error, double* length,
                         double propagation) {
    if (!x || !raw || !y || !codes || !error || !length ||
        !std::isfinite(propagation) || propagation < 0) return -1;
    try {
        return sweep<true>(n, d, m, p, x, raw, y, codes, error, length,
                           nullptr, nullptr, &propagation);
    } catch (...) {
        return -1;
    }
}

// x is n by d. y contains the checked trial keys for columns 1..k-1
// in a contiguous n by (k-1) array. data has room for size(k) bytes.
// Form only a small square of projections. Order and weight scale stay fixed.
extern "C" int project_keys(int n, int d, int k, const double* x, const double* y,
                            const double* error, const double* length, double* z, char* data) {
    if (!x || !y || !error || !length || !z || !data || std::fegetround() != FE_TONEAREST ||
        n < 1 || n > 1024 || k < 2 || k > d || d > 1024) return 0;
    const int w = k-1;
    product(w, n, w, x, 1, d, y, z);
    double energy = 0;
    for (int i = 0; i < n; ++i) {
        double row = 0;
        for (int j = 0; j < w; ++j) row += x[i*d+j]*x[i*d+j];
        energy += row;
    }
    double gain = norm(energy);
    int offset = 16;
    for (int j = 1; j < k; ++j) {
        double lost = 0;
        for (int i = 0; i < j; ++i) {
            double a = unit*z[i*w+j-1], t = std::nearbyint(-a);
            if (!(t >= -0x1p31 && t < 0x1p31)) return j;
            int32_t v = int32_t(t);
            std::memcpy(data+offset, &v, 4);
            offset += 4;
            lost += (t+a)*(t+a);
        }
        double dz = mul((n+1)*twice_u, mul(gain, length[j-1]));
        double err = add(dz, mul(gain, error[j-1]));
        double e = std::ceil(add(norm(lost), mul(unit, err)));
        if (!(e >= 0 && e < 0x1p64)) return j;
        uint64_t radius = uint64_t(e);
        std::memcpy(data+offset, &radius, 8);
        offset += 8;
    }
    return k;
}

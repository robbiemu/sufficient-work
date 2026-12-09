#include <mpfr.h>
#include <stddef.h>
#include <stdint.h>

void weights(const int64_t *raw, size_t n, int e, int width, double *lo, double *hi) {
    mpfr_t ll, lu, x, a, b;
    mpfr_inits2(160, ll, lu, x, a, b, (mpfr_ptr)0);
    mpfr_sqrt_ui(ll, width, MPFR_RNDD);
    mpfr_sqrt_ui(lu, width, MPFR_RNDU);
    for (size_t i = 0; i < n; ++i) {
        mpfr_set_si(x, raw[i], MPFR_RNDN);
        mpfr_mul_2si(x, x, e, MPFR_RNDN);
        mpfr_div(a, x, raw[i] < 0 ? ll : lu, MPFR_RNDD);
        mpfr_div(b, x, raw[i] < 0 ? lu : ll, MPFR_RNDU);
        mpfr_exp(a, a, MPFR_RNDD);
        mpfr_exp(b, b, MPFR_RNDU);
        lo[i] = mpfr_get_d(a, MPFR_RNDD);
        hi[i] = mpfr_get_d(b, MPFR_RNDU);
    }
    mpfr_clears(ll, lu, x, a, b, (mpfr_ptr)0);
}

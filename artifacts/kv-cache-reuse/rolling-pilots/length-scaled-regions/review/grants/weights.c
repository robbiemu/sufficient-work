#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <mpfr.h>

_Static_assert(sizeof(long) == sizeof(int64_t), "native audit uses 64-bit long");

/* Enclose exp(scaled integer difference / sqrt(128)) independently. */
void weight_bounds(const int64_t *difference, size_t count, long scale,
                   double *lower, double *upper)
{
    mpfr_t root_lo, root_hi, exact, endpoint;
    mpfr_inits2(192, root_lo, root_hi, exact, endpoint, (mpfr_ptr) 0);
    mpfr_sqrt_ui(root_lo, 128, MPFR_RNDD);
    mpfr_sqrt_ui(root_hi, 128, MPFR_RNDU);

    for (size_t i = 0; i < count; ++i) {
        if (mpfr_set_si(exact, difference[i], MPFR_RNDN) ||
            mpfr_mul_2si(exact, exact, scale, MPFR_RNDN))
            abort();
        int negative = difference[i] < 0;
        mpfr_div(endpoint, exact, negative ? root_lo : root_hi, MPFR_RNDD);
        mpfr_exp(endpoint, endpoint, MPFR_RNDD);
        lower[i] = mpfr_get_d(endpoint, MPFR_RNDD);
        mpfr_div(endpoint, exact, negative ? root_hi : root_lo, MPFR_RNDU);
        mpfr_exp(endpoint, endpoint, MPFR_RNDU);
        upper[i] = mpfr_get_d(endpoint, MPFR_RNDU);
    }

    mpfr_clears(root_lo, root_hi, exact, endpoint, (mpfr_ptr) 0);
}

#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stddef.h>

/* d is the exact integer difference from the head maximum. */
void weights(const int64_t *d, size_t count, int binary_exp, int width, double *lower, double *upper) {
    mpfr_t denlo, denhi, exact, lo, hi;
    mpfr_inits2(160, denlo, denhi, exact, lo, hi, (mpfr_ptr)0);
    mpfr_sqrt_ui(denlo, width, MPFR_RNDD);
    mpfr_sqrt_ui(denhi, width, MPFR_RNDU);
    for(size_t i=0; i<count; ++i) {
        if (d[i]>0) { lower[i]=NAN; upper[i]=NAN; continue; }
        mpfr_set_si(exact, (long)d[i], MPFR_RNDN);
        mpfr_mul_2si(exact, exact, binary_exp, MPFR_RNDN);
        mpfr_div(lo, exact, denlo, MPFR_RNDD);
        mpfr_div(hi, exact, denhi, MPFR_RNDU);
        mpfr_exp(lo, lo, MPFR_RNDD);
        mpfr_exp(hi, hi, MPFR_RNDU);
        lower[i]=mpfr_get_d(lo, MPFR_RNDD);
        upper[i]=mpfr_get_d(hi, MPFR_RNDU);
    }
    mpfr_clears(denlo, denhi, exact, lo, hi, (mpfr_ptr)0);
}

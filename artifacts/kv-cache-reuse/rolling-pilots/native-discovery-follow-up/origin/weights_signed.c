#include <mpfr.h>
#include <stddef.h>
#include <stdint.h>

/* An exact integer difference from a purchased score may have either sign. */
void weights(const int64_t *differences, size_t count, int binary_exp, int width,
             double *lower, double *upper) {
    mpfr_t denominator_lo, denominator_hi, exact, lo, hi;
    mpfr_inits2(160, denominator_lo, denominator_hi, exact, lo, hi, (mpfr_ptr)0);
    mpfr_sqrt_ui(denominator_lo, width, MPFR_RNDD);
    mpfr_sqrt_ui(denominator_hi, width, MPFR_RNDU);
    for (size_t i=0; i<count; ++i) {
        const int64_t difference=differences[i];
        mpfr_set_si(exact, (long)difference, MPFR_RNDN);
        mpfr_mul_2si(exact, exact, binary_exp, MPFR_RNDN);
        mpfr_div(lo, exact, difference < 0 ? denominator_lo : denominator_hi, MPFR_RNDD);
        mpfr_div(hi, exact, difference < 0 ? denominator_hi : denominator_lo, MPFR_RNDU);
        mpfr_exp(lo, lo, MPFR_RNDD);
        mpfr_exp(hi, hi, MPFR_RNDU);
        lower[i]=mpfr_get_d(lo, MPFR_RNDD);
        upper[i]=mpfr_get_d(hi, MPFR_RNDU);
    }
    mpfr_clears(denominator_lo, denominator_hi, exact, lo, hi, (mpfr_ptr)0);
}

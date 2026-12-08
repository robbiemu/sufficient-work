#include <math.h>
#include <stdint.h>
#include <mpfr.h>

/* On [0,pi], cosine is decreasing. Symmetry covers the full turn.
   Direct the numerator, argument, and value separately; handle the two
   constant extrema analytically. */
void cos_turns(unsigned n, double *lo, double *hi) {
    mpfr_t pl, pu, loarg, hiarg, val;
    mpfr_inits2(160, pl, pu, loarg, hiarg, val, (mpfr_ptr)0);
    mpfr_const_pi(pl, MPFR_RNDD);
    mpfr_const_pi(pu, MPFR_RNDU);
    for (unsigned k = 0; k <= n/2; ++k) {
        if (!k || k == n/2) {
            lo[k] = hi[k] = k ? -1. : 1.;
        } else {
            mpfr_mul_ui(loarg, pl, 2U*k, MPFR_RNDD);
            mpfr_mul_ui(hiarg, pu, 2U*k, MPFR_RNDU);
            mpfr_div_ui(loarg, loarg, n, MPFR_RNDD);
            mpfr_div_ui(hiarg, hiarg, n, MPFR_RNDU);
            mpfr_cos(val, loarg, MPFR_RNDU);
            hi[k] = mpfr_get_d(val, MPFR_RNDU);
            mpfr_cos(val, hiarg, MPFR_RNDD);
            lo[k] = mpfr_get_d(val, MPFR_RNDD);
        }
        if (k) {
            lo[n-k] = lo[k];
            hi[n-k] = hi[k];
        }
    }
    mpfr_clears(pl, pu, loarg, hiarg, val, (mpfr_ptr)0);
}

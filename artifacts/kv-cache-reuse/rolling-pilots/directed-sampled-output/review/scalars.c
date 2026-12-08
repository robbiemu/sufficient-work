#include <mpfr.h>

int budget_upper(unsigned long n, unsigned long d, double endpoint) {
    mpfr_t value;
    mpfr_init2(value, 256);
    mpfr_set_ui(value, n, MPFR_RNDN);
    mpfr_div_ui(value, value, d, MPFR_RNDU);
    mpfr_log(value, value, MPFR_RNDU);
    int valid = mpfr_cmp_d(value,endpoint) <= 0;
    mpfr_clear(value);
    return valid;
}

int poisson_outer(double observed, double mu, double width, int upper) {
    if ((upper && mu<observed) || (!upper && mu>observed)) return 0;
    if (observed==0) return upper ? mu>=width : mu==0;
    if (mu==0) return !upper;
    mpfr_t x,m,t;
    mpfr_inits2(256,x,m,t,(mpfr_ptr)0);
    mpfr_set_d(x,observed,MPFR_RNDN);
    mpfr_set_d(m,mu,MPFR_RNDN);
    mpfr_div(t,x,m,MPFR_RNDD);
    mpfr_log(t,t,MPFR_RNDD);
    mpfr_mul(t,t,x,MPFR_RNDD);
    mpfr_add(t,t,m,MPFR_RNDD);
    mpfr_sub(t,t,x,MPFR_RNDD);
    int valid=mpfr_cmp_d(t,width)>=0;
    mpfr_clears(x,m,t,(mpfr_ptr)0);
    return valid;
}

int bennett_outer(double variance,double increment,double radius,double width) {
    if (variance==0 || increment==0) return radius>=0;
    mpfr_t s,b,r,yl,yu,den,t,result;
    mpfr_inits2(256,s,b,r,yl,yu,den,t,result,(mpfr_ptr)0);
    mpfr_set_d(s,variance,MPFR_RNDN);
    mpfr_set_d(b,increment,MPFR_RNDN);
    mpfr_set_d(r,radius,MPFR_RNDN);
    mpfr_mul(t,b,r,MPFR_RNDN); /* Exact product of 2 binary64 inputs. */
    mpfr_div(yl,t,s,MPFR_RNDD);
    mpfr_div(yu,t,s,MPFR_RNDU);
    mpfr_add_ui(yl,yl,1,MPFR_RNDD);
    mpfr_log(t,yl,MPFR_RNDD);
    mpfr_mul(t,t,yl,MPFR_RNDD);
    mpfr_sub(t,t,yu,MPFR_RNDD);
    mpfr_mul(den,b,b,MPFR_RNDN);
    mpfr_mul(t,t,s,MPFR_RNDD);
    mpfr_div(result,t,den,MPFR_RNDD);
    int valid=mpfr_cmp_d(result,width)>=0;
    mpfr_clears(s,b,r,yl,yu,den,t,result,(mpfr_ptr)0);
    return valid;
}

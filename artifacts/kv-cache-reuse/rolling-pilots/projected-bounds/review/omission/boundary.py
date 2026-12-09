"""Small numerical and exact combinatorial cases for the audit hypotheses."""
import itertools
import json
import math
from fractions import Fraction as F


def blind_query():
    # Width 128, q=128 e2, tail K=(17/16)e2 and V=e1.  Other K are -e2
    # except a possible single +e2. All nonspecial V are -e1 (including
    # 63 exact tail rows). Every q,K,V entry is exactly representable in BF16.
    N, extra_tail, n = 65024, 63, 2048
    c, alpha = 2.**-18, F(1,400)
    small = math.exp((-128-136)/math.sqrt(128))
    spike = math.exp((128-136)/math.sqrt(128))
    d0, d1 = N*small, (N-1)*small+spike
    y0, y1 = [(1-t)/(1+t) for t in (d0+extra_tail*small,d1+extra_tail*small)]
    assert spike > .49 and d0 < 1.e-5 and y0-y1 > .65
    # All probability endpoint calculations in the producer are upward dyadics.
    den=2**20
    num=math.ceil((1-float(alpha)**(1/n))*den)
    assert 400*(den-num)**n<=den**n < 400*(den-num+1)**n
    zero_upper=N*c*num/den
    clipped_total=(N-1)*min(small,c)+min(spike,c)
    accept32_small=(math.floor(2**32*small/c)+1)*2.**-32
    p32=(1+(N-1)*accept32_small)/N
    no_positive_bits=(1-p32)**n
    assert clipped_total < zero_upper < .001 < .49 < d1
    assert no_positive_bits > .93
    return dict(N=N,extra_tail=extra_tail,pivot_score=136/math.sqrt(128),
                original_null_omitted=d0,original_singleton_omitted=d1,
                original_null_mean=y0,original_singleton_mean=y1,original_RMS=1,
                thinning_mean_without_a_valid_cap=clipped_total,
                false_mass_upper_on_zero_bits=zero_upper,
                probability_zero_bits_ideal_uniform_rows_and_32bit_clocks=no_positive_bits)


def fixed_sample_check():
    N,k=6,2
    known={1,4}
    bad=list(itertools.combinations(range(N),k))
    frac=F(sum(not (set(combo)&known) for combo in bad),len(bad))
    assert frac == F(math.comb(N-len(known),k),math.comb(N,k)) == F(2,5)
    return str(frac)


def moment_check():
    # Known upper b, mean, population variance. At the two support
    # points the majorizing quadratic and exp agree.
    a,b,p = F(-2),F(1),F(1,4)
    mu = (1-p)*a+p*b
    variance=(1-p)*(a-mu)**2+p*(b-mu)**2
    delta=b-mu
    assert variance/(variance+delta**2)==p and mu-variance/delta==a
    large_b=[4,10,20]
    # The mean and variance can stay fixed while the exp moment grows
    # without a fixed upper support. Here P(T)=1/(1+T^2), P(-1/T)=1-P(T).
    moments=[]
    for T in large_b:
        probability=F(1,1+T**2)
        lower=F(-1,T)
        assert probability*T+(1-probability)*lower==0
        assert probability*T**2+(1-probability)*lower**2==1
        moments.append(float(probability)*math.exp(T)+float(1-probability)*math.exp(float(lower)))
    assert moments[-1]>1_000_000
    return dict(two_point_contact=[float(a),float(b)],upper_weight=float(p),
                equal_mean_variance_examples=dict(upper=large_b,exp_moments=moments))


if __name__=="__main__":
    assert __debug__
    print(json.dumps(dict(blind=blind_query(),two_subset_no_hit=fixed_sample_check(),
                          moment=moment_check()),indent=2))

// Common checked arithmetic for a compact dense target and a sparse repair target.
// Python supplies contiguous buffers, verifies shapes, and enforces all public bounds.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

using I = std::int32_t;
using U = std::uint32_t;
using L = std::int64_t;
using D = std::uint64_t;
using S = __int128;
using W = unsigned __int128;
static_assert(sizeof(float) == 4 && sizeof(double) == 8);

static float unpack(U u) {
    float v;
    std::memcpy(&v, &u, sizeof(v));
    return v;
}

// Absolute-value bit order gives extrema even in a row of signed zeroes.
// Return 1 for a format fallback. Negative returns signal invalid inputs.
extern "C" int split_bf(const float* a, I m, I k, I width,
                        double* high, double* low, double* maximum, I* info) {
    if (m <= 0 || m > 8192 || k <= 0 || k > 8192 || width < 1 || width > 26)
        return -1;
    for (I i=0; i<m; ++i, a+=k, high+=k, low+=k, info+=3) {
        U small=0x7f800000u, big=0, extra=0;
        for (I j=0; j<k; ++j) {
            U u;
            std::memcpy(&u, a+j, sizeof(u));
            u &= 0x7fffffffu;
            big = std::max(u, big);
            small = std::min(small, u ? u : 0x7f800000u);
            extra |= u;
        }
        if (big >= 0x7f800000u || (extra & 65535u)) return -2;
        if (small < 0x00800000u) return 1;
        maximum[i] = unpack(big);
        I e = big ? std::max(-133, int(small>>23)-126-8) : -7;
        I bits = big ? int(big>>23)-126-e : 0;
        if (bits > 2*width) return 1;
        I h = std::max(0, bits-width);
        double up = std::ldexp(1., -e-h), back = std::ldexp(1., h);
        I count=0;
        for (I j=0; j<k; ++j) {
            double z = double(a[j])*up;
            double b = std::trunc(z);
            double tail = (z-b)*back;
            high[j] = b;
            low[j] = tail;
            count += tail != 0;
        }
        info[0]=e;
        info[1]=h;
        info[2]=count;
    }
    return 0;
}

// A proposal must pass both exact midpoint comparisons. All finite cell
// boundaries have at most 11+8 significant bits and are normal binary32.
extern "C" int encode_bf(const float* a, const float* step, I m, I k, I peak,
                         std::int8_t* out, I* stats) {
    if (m<=0 || m>8192 || k<=0 || k>8192 || (peak!=7 && peak!=127)) return -1;
    I bad=0, ties=0, sat=0;
    for (I i=0; i<m; ++i, a+=k, out+=k) {
        float d=step[i], bound=float(peak);
        if (!(d>=0x1p-24f && d<=65504.f)) return -2;
        for (I j=0; j<k; ++j) {
            float v=a[j];
            float q=std::nearbyint(std::min(bound,std::max(-bound,v/d)));
            float lo=(q-0.5f)*d, hi=(q+0.5f)*d;
            I z=I(q), odd=(z%2)!=0;
            bad |= (z > -peak) & ((v<lo) | ((v==lo) & odd));
            bad |= (z < peak) & ((v>hi) | ((v==hi) & odd));
            ties += (v==lo) | (v==hi);
            sat += std::fabs(v)>bound*d;
            out[j]=std::int8_t(z);
        }
    }
    stats[0]=ties;
    stats[1]=sat;
    return bad ? -3 : 0;
}

struct Hit { I j, t; L z; };

static bool lift(S u, I shift, D* ptr) {
    if (shift<0 || shift>118) return false;
    S cap=S(1)<<(118-shift);
    if (u<=-cap || u>=cap) return false;
    W bits=W(u)<<shift;
    ptr[0]=D(bits);
    ptr[1]=D(bits>>64);
    return true;
}

// A prefix of any digit dot has absolute value strictly below 2^53.
// Rows in the dense product are [all leading, selected trailing].
extern "C" int combine_bf(I m, I k, I e, I sparse,
        const double* grid, I stride, const I* ai, const I* bi,
        const I* ar, const I* br, const double* ah, const double* al,
        const double* bh, const double* bl, D* output) {
    if (m<=0 || m>8192 || k<=0 || k>8192 || stride<64 || stride>128) return -1;
    try {
        std::vector<Hit> hits;
        std::vector<L> h, l;
        if (sparse) {
            for (I j=0; j<64; ++j) if (bi[3*j+2]) {
                for (I t=0; t<k; ++t) if (bl[j*k+t])
                    hits.push_back({j,t,L(bl[j*k+t])});
            }
            h.resize(64*k);
            l.resize(64*k);
            for (I t=0; t<k; ++t) for (I j=0; j<64; ++j) {
                h[t*64+j]=L(bh[j*k+t]);
                l[t*64+j]=L(bl[j*k+t]);
            }
        }
        for (I i=0; i<m; ++i) {
            L hl[64]{}, lh[64]{}, ll[64]{};
            if (sparse) {
                for (auto r : hits) hl[r.j] += r.z*L(ah[i*k+r.t]);
                if (ai[3*i+2]) for (I t=0; t<k; ++t) {
                    L v=L(al[i*k+t]);
                    if (!v) continue;
                    for (I j=0; j<64; ++j) {
                        lh[j] += v*h[t*64+j];
                        ll[j] += v*l[t*64+j];
                    }
                }
            } else {
                for (I j=0; j<64; ++j) {
                    if (br[j]>=0) hl[j]=L(grid[i*stride+br[j]]);
                    if (ar[i]>=0) {
                        lh[j]=L(grid[ar[i]*stride+j]);
                        if (br[j]>=0) ll[j]=L(grid[ar[i]*stride+br[j]]);
                    }
                }
            }
            S a=S(1)<<ai[3*i+1];
            for (I j=0; j<64; ++j) {
                S b=S(1)<<bi[3*j+1];
                S mixed=(S(L(grid[i*stride+j]))*a+lh[j])*b+S(hl[j])*a+ll[j];
                if (!lift(mixed,ai[3*i]+bi[3*j]-e,output+2*(i*64+j))) return 1;
            }
        }
    } catch (...) { return -2; }
    return 0;
}

static S original(const D* p) {
    W v=(W(p[1])<<64)+p[0];
    return (p[1]>>63) ? -S(~v+1) : S(v);
}

// Add the square of a magnitude below 2^119 to four base-2^64 digits.
// The doubled cross term fits in 120 bits. A cell sums just 512 squares.
static void square(W z, D* sum) {
    W a=D(z), b=z>>64, cross=2*a*b;
    W u=a*a+sum[0];
    sum[0]=D(u);
    u=(u>>64)+cross+sum[1];
    sum[1]=D(u);
    u=(u>>64)+b*b+sum[2];
    sum[2]=D(u);
    sum[3]+=D(u>>64);
}

// Python checks max(abs(code_product))*max(sw)*max(sx)*2^shift < 2^118.
// The original is already in that range. Python supplies a zeroed accumulator.
extern "C" int losses_bf(I m, I shift, const D* y, const I* dots,
                         const L* sw, const L* sx, D* totals) {
    if (m<=0 || m>8192 || m%64 || shift<0 || shift>117) return -1;
    S scale=S(1)<<shift;
    for (I i=0; i<m; ++i) for (I j=0; j<64; ++j) {
        S v=original(y+2*(i*64+j));
        for (I a=0; a<2; ++a) for (I b=0; b<2; ++b) {
            S decoded=S(dots[((a*m+i)*2+b)*64+j])*sw[a*m+i]*sx[b*64+j]*scale;
            S err=v-decoded;
            I cell=((i/64)*8+j/8)*4+2*a+b;
            square(W(err<0 ? -err : err),totals+4*cell);
        }
    }
    return 0;
}

// Compile as one translation unit with the archived repair.cpp on the include path.
// Reuse split_bf, encode_bf, lift, original and square without changing the archive.
#include "repair.cpp"
#include <cfenv>
#include <limits>

static_assert(std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<float>::is_iec559);

extern "C" int nearest_bf() {
    return std::fegetround() == FE_TONEAREST;
}

// The ordinary DGEMM uses the original values. Check the same finite BF16
// representation as split_bf while converting, without constructing digits.
extern "C" int widen_bf(const float* a, I m, I k, double* raw, double* maximum) {
    if (m <= 0 || m > 8192 || k <= 0 || k > 18944) return -1;
    for (I i=0; i<m; ++i, a+=k, raw+=k) {
        U big=0, extra=0;
        for (I j=0; j<k; ++j) {
            U u;
            std::memcpy(&u, a+j, sizeof(u));
            u &= 0x7fffffffu;
            big = std::max(big, u);
            extra |= u;
            raw[j] = double(a[j]);
        }
        if (big >= 0x7f800000u || (extra & 65535u)) return -2;
        maximum[i] = unpack(big);
    }
    return 0;
}

// The archived routine caps k at 8192. For longer rows keep one exponent
// and one digit-width test across the entire row, including both end pieces.
extern "C" int split_full(const float* a, I m, I k, I width,
                          double* high, double* low, double* maximum, I* info) {
    if (k <= 8192) return split_bf(a,m,k,width,high,low,maximum,info);
    if (width<1 || width>26) return -1;
    int rc=widen_bf(a,m,k,high,maximum);
    if (rc) return rc;
    for (I i=0; i<m; ++i, high+=k, low+=k, info+=3) {
        double smallest=std::numeric_limits<double>::infinity();
        for (I t=0; t<k; ++t) if (high[t])
            smallest=std::min(smallest,std::fabs(high[t]));
        if (smallest < 0x1p-126) return 1;
        I e=maximum[i] ? std::ilogb(smallest)-7 : -7;
        I bits=maximum[i] ? std::ilogb(maximum[i])+1-e : 0;
        if (bits>2*width) return 1;
        I h=std::max(0,bits-width), count=0;
        double up=std::ldexp(1.,-e-h), back=std::ldexp(1.,h);
        for (I t=0; t<k; ++t) {
            double value=high[t]*up;
            high[t]=std::trunc(value);
            low[t]=(value-high[t])*back;
            count += low[t]!=0;
        }
        info[0]=e;
        info[1]=h;
        info[2]=count;
    }
    return 0;
}

// The input scale is already final. Midpoint checks are coordinatewise.
extern "C" int encode_full(const float* a, const float* step, I m, I k, I peak,
                           std::int8_t* out) {
    I stats[2];
    if (k<=8192) return encode_bf(a,step,m,k,peak,out,stats);
    if (m<=0 || m>8192 || k>18944) return -1;
    for (I i=0; i<m; ++i) for (I t=0; t<k; t+=8192) {
        int rc=encode_bf(a+i*k+t,step+i,1,std::min(k-t,8192),peak,out+i*k+t,stats);
        if (rc) return rc;
    }
    return 0;
}

// All units are exactly representable. The two half scales have at most
// 11 bits apiece and the code dot at most 25, so decoding is exact.
extern "C" int approx_bf(I m, I n, I choices, const double* grid, const I* dots,
                         const L* sw, const L* sx, double* totals) {
    if (m<=0 || m>8192 || m%64 || (n!=32 && n!=64) ||
        (choices!=1 && choices!=2)) return -1;
    for (I tile=0; tile<m; tile+=64)
        for (I q=0; q<choices; ++q)
            for (I start=0; start<n; start+=32) {
                double sums[32]{};
                for (I i=tile; i<tile+64; ++i) {
                    const double step = double(sw[q*m+i])*0x1p-48;
                    for (I j=0; j<32; ++j) {
                        I col=start+j;
                        double decoded=step*double(sx[col])*dots[(q*m+i)*n+col];
                        double r=grid[i*n+col]-decoded;
                        sums[j] += r*r;
                    }
                }
                double total=0;
                for (double term : sums) total += term;
                *totals++=total;
            }
    return 0;
}

// Compact and sparse routes share the final reconstruction and reduction.
// N is the number of columns requested. It can be just one task.
template<int N>
static int reduce(I m, I k, I choices, I e, I sparse, const double* grid, I stride,
        const I* ai, const I* bi, const I* ar, const I* br,
        const double* ah, const double* al, const double* bh, const double* bl,
        const I* dots, const L* sw, const L* sx, D* totals) {
    if (stride<N || stride>2*N) return -1;
    std::vector<Hit> hits;
    if (sparse) {
        for (I j=0; j<N; ++j) if (bi[3*j+2])
            for (I t=0; t<k; ++t) if (bl[j*k+t])
                hits.push_back({j,t,L(bl[j*k+t])});
    }
    const S scale=S(1)<<(-48-e);
    for (I i=0; i<m; ++i) {
        // Each digit product and each of its partial sums is below 2^53.
        L hl[N]{}, lh[N]{}, ll[N]{};
        if (sparse) {
            for (auto r : hits) hl[r.j] += r.z*L(ah[i*k+r.t]);
            if (ai[3*i+2]) for (I t=0; t<k; ++t) {
                L v=L(al[i*k+t]);
                if (!v) continue;
                for (I j=0; j<N; ++j) {
                    lh[j] += v*L(bh[j*k+t]);
                    ll[j] += v*L(bl[j*k+t]);
                }
            }
        } else {
            for (I j=0; j<N; ++j) {
                if (br[j]>=0) hl[j]=L(grid[i*stride+br[j]]);
                if (ar[i]>=0) {
                    lh[j]=L(grid[ar[i]*stride+j]);
                    if (br[j]>=0) ll[j]=L(grid[ar[i]*stride+br[j]]);
                }
            }
        }
        S a=S(1)<<ai[3*i+1];
        for (I j=0; j<N; ++j) {
            S b=S(1)<<bi[3*j+1];
            S mixed=(S(L(grid[i*stride+j]))*a+lh[j])*b+S(hl[j])*a+ll[j];
            D p[2];
            if (!lift(mixed,ai[3*i]+bi[3*j]-e,p)) return 1;
            S v=original(p);
            for (I q=0; q<choices; ++q) {
                // Python bounds the decoded magnitude by 2^118 before entry.
                S decoded=S(dots[(q*m+i)*N+j])*sw[q*m+i]*sx[j]*scale;
                S err=v-decoded;
                I cell=(i/64*choices+q)*(N/32)+j/32;
                // At most 2048 squares of magnitudes below 2^119 per cell.
                square(W(err<0 ? -err : err),totals+4*cell);
            }
        }
    }
    return 0;
}

extern "C" int exact_bf(I m, I n, I k, I choices, I e, I sparse,
        const double* grid, I stride, const I* ai, const I* bi, const I* ar, const I* br,
        const double* ah, const double* al, const double* bh, const double* bl,
        const I* dots, const L* sw, const L* sx, D* totals) {
    if (m<=0 || m>8192 || m%64 || k<=0 || k>18944 || (n!=32 && n!=64) ||
        (choices!=1 && choices!=2) || e < -165 || e > -48) return -1;
    try {
        auto run=n==32 ? reduce<32> : reduce<64>;
        return run(m,k,choices,e,sparse,grid,stride,ai,bi,ar,br,ah,al,bh,bl,
                   dots,sw,sx,totals);
    } catch (...) { return -2; }
}

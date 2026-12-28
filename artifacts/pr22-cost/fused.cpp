// A single digit product supplies both the price and a loss enclosure.
// Compile with the same flags as products.cpp in a separate shared object.
#include "products.cpp"
#include <array>

// Given the SAME grid and int8 dot matrix as direct, finish one 32-column
// half. Pack only what the existing exact reducer needs for that half.
extern "C" int finish_half(I m, I k, I e, I sparse, I off, I choices,
        const std::uint8_t* take, const double* grid,
        I height, I stride, const I* ai, const I* bi, const I* ar, const I* br,
        const double* ah, const double* al, const double* bh, const double* bl,
        const I* dots, const L* sw, const L* sx, D* totals) {
    if (m<=0 || m>8192 || m%64 || k<=0 || k>18944 || (off!=0 && off!=32) ||
        e < -165 || e > -48 || height < m || height > 2*m ||
        (choices!=1 && choices!=2) || stride<64 || stride>128 || (sparse && (height!=m || stride!=64))) return -1;
    try {
        std::vector<I> half(choices*m*32);
        std::vector<L> selected;
        if (choices==1) selected.resize(m);
        for (I i=0; i<choices*m; ++i) {
            I j=i;
            if (choices==1) {
                if (take[i/64]>1) return -2;
                j+=m*take[i/64];
                selected[i]=sw[j];
            }
            std::memcpy(half.data()+i*32,dots+j*64+off,32*sizeof(I));
        }
        const double* data=grid+off;
        std::vector<double> owned;
        std::array<I,32> loc;
        loc.fill(-1);
        // For a compact product the full matrix stores every trailing
        // column after the 64 leading ones. Reindex those of this half.
        if (!sparse && stride>64) {
            I cols=32;
            for (I j=0; j<32; ++j) {
                I h=br[j+off];
                if (h>=0) {
                    if (h<64 || h>=stride) return -2;
                    loc[j]=cols++;
                }
            }
            owned.resize(height*cols);
            for (I i=0; i<height; ++i) {
                auto row=grid+i*stride;
                auto out=owned.data()+i*cols;
                std::memcpy(out,row+off,32*sizeof(double));
                for (I j=0; j<32; ++j)
                    if (loc[j]>=0) out[loc[j]]=row[br[j+off]];
            }
            data=owned.data();
            stride=cols;
        }
        return reduce<32>(m,k,choices,e,sparse,data,stride,ai,bi+3*off,ar,loc.data(),
                          ah,al,bh+off*k,bl+off*k,half.data(),choices==1 ? selected.data() : sw,sx+off,totals);
    } catch (...) { return -2; }
}

struct Moment {
    double tail2=0., both=0., peak2=0.;

    double add(const I* info, double peak) {
        const double unit=std::ldexp(1., info[0]+info[1]);
        // There are info[2] nonzero integer tails with |L| < 2^h.
        const double mass=std::ldexp(double(info[2])*((I(1)<<info[1])-1), info[0]);
        tail2+=mass*mass;
        both+=mass*peak;
        peak2+=peak*peak;
        return unit;
    }
};

extern "C" int leading_loss(I m, const double* grid, I stride,
        const I* ai, const I* bi, const double* wm, const double* xm,
        const I* dots, const L* sw, const L* sx, double* out) {
    if (m<=0 || m>8192 || m%64 || stride<64 || stride>128) return -1;
    Moment x;
    double xu[32];
    for (I j=0; j<32; ++j)
        xu[j]=x.add(bi+3*(j+32),xm[j+32]);
    for (I tile=0; tile<m; tile+=64) {
        Moment w;
        double sums[2][32]{};
        for (I i=tile; i<tile+64; ++i) {
            double wu=w.add(ai+3*i,wm[i]);
            for (I q=0; q<2; ++q) {
                double step=double(sw[q*m+i])*0x1p-48;
                for (I j=0; j<32; ++j) {
                    I col=j+32;
                    double decoded=step*double(sx[col])*dots[(q*m+i)*64+col];
                    double original=grid[i*stride+col]*wu*xu[j];
                    double r=original-decoded;
                    sums[q][j]+=r*r;
                }
            }
        }
        *out++=w.tail2*x.peak2+2*w.both*x.both+w.peak2*x.tail2;
        for (I q=0; q<2; ++q) {
            double t=0.;
            for (double v : sums[q]) t+=v;
            *out++=t;
        }
    }
    return 0;
}

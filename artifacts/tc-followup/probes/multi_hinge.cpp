// Uniform pilot. Evaluate every hinge at once using the archived recurrence.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

using wide = __uint128_t;
constexpr int n=64, m=505, b=32, R=126;
int choose2(int i) { return i*(i-1)/2; }
wide binom(int a, int c) {
    assert(0<=c && c<=a);
    wide x=1;
    for (int j=1; j<=c; ++j) x=x*(a+1-j)/j;
    return x;
}
std::string decimal(wide a) {
    if (a<10) return std::to_string(int(a));
    return decimal(a/10)+char('0'+a%10);
}
struct Cell { wide x[R+1]{}; };
int addr(int j, int e) {return j*(m+1)+e;}
int main() {
    // Sums are bounded by C(64,32)*126. Even the threshold comparisons
    // have fewer than 90 significant bits.
    std::vector<Cell> before((b+1)*(m+1)), after(before.size());
    for (int i=0; i<=n; ++i) {
        const int emin=std::max(0,m-choose2(n)+choose2(i));
        for (int j=std::max(0,b-n+i); j<=std::min(b,i); ++j) {
            const auto count=binom(i,j);
            for (int e=emin; e<=std::min(m,choose2(i)); ++e) {
                auto &q=after[addr(j,e)];
                if (j<2 || !e) {
                    for (int r=0; r<=R; ++r) q.x[r]=count*r;
                } else if (j==i) {
                    for (int r=0; r<=R; ++r) q.x[r]=std::max(0,r-e);
                } else {
                    bool iso=e<=choose2(i-1), univ=e>=i-1;
                    assert(iso || univ);
                    for (int r=0; r<=R; ++r) {
                        wide z=iso? before[addr(j,e)].x[r]+before[addr(j-1,e)].x[r] : 0;
                        if (univ) {
                            const int rem=e-i+1;
                            z=std::max(z,before[addr(j,rem)].x[r]+
                                before[addr(j-1,rem)].x[std::max(0,r-j+1)]);
                        }
                        q.x[r]=z;
                    }
                }
            }
        }
        swap(before, after);
    }
    const auto &q=before[addr(b,m)];
    assert(decimal(q.x[61])=="1185067062696872321");
    std::cout << "C " << decimal(binom(n,b)) << "\n";
    for (int r=0; r<=R; ++r) std::cout << r << " " << decimal(q.x[r]) << "\n";
    for (int number=1; number<=6; ++number) {
        int threshold=-1, best=0;
        for (int t=0; t<R; ++t) for (int r=t+1; r<=R; ++r) {
            if (20*number*q.x[r]>binom(n,b)*(r-t)) continue;
            if (threshold<t || q.x[best]*(r-t)>q.x[r]*(best-t)) best=r;
            threshold=t;
        }
        assert(threshold>=0 && threshold<best);
        std::cout << "gates " << number << " allow " << threshold << " at " << best
                  << " bound " << decimal(q.x[best]*number) << "/"
                  << decimal(binom(n,b)*(best-threshold)) << "\n";
    }
}

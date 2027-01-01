// Raw (unoriented) ratios on each positive triple level.
#include "panel.hpp"
#include <limits>

void moments(int p) {
    check(p >= 7 && p <= 524287 && p%4 == 3, "field range");
    for(int i=3; i*i<=p; i+=2) check(p%i, "prime");
    Field field(p);
    Labels degree(p), active;
    for(const auto& level : field.levels) {
        Labels xs;
        for(int x : level)
            if(field.chi[x]==1 && field.chi[x-1]==1) xs.push_back(x);
        if(xs.empty()) continue;
        int t = field.S[xs[0]];
        active.clear();
        for(int x : xs) {
            int u = U(x)*field.inv[x-1]%p;
            check(field.S[u]==-t && field.chi[u]==1 && field.chi[u-1]==1, "twist");
            for(int y : xs) if(y!=x) {
                int r = U(y)*field.inv[x]%p;
                if(degree[r]++==0) active.push_back(r);
            }
        }
        std::array<U,4> sum{};
        int peak = 0;
        for(int r : active) {
            int d = degree[r];
            check(field.chi[r]==1 && r!=1 && degree[field.inv[r]]==d, "reciprocal");
            peak=std::max(peak,d);
            U term=1;
            for(auto &out : sum) {
                check((std::numeric_limits<U>::max()-out)/d>=term,"power sum");
                term*=d;
                out+=term;
            }
        }
        check(sum[0]==xs.size()*(xs.size()-1), "pair count");
        std::cout<<p<<' '<<t<<' '<<xs.size()<<' '<<active.size()<<' '<<peak;
        for(auto total : sum) std::cout<<' '<<total;
        std::cout<<'\n';
        for(int r : active) degree[r]=0;
    }
}

int main(int argc, char **argv) {
    check(argc>1, "give one or more primes");
    for(int i=1;i<argc;i++) moments(std::stoi(argv[i]));
}

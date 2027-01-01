// Exact triple moments at the two roots in the small Klein case.
#include "panel.hpp"

using Word = std::uint64_t;

int power(Word x, int k, int p) {
    Word v=1;
    for(; k; k>>=1,x=x*x%p) if(k&1) v=v*x%p;
    return int(v);
}

int main(int argc,char** argv) {
    check(argc==2,"exclusive upper bound");
    int limit=std::stoi(argv[1]);
    check(7<limit && limit<=10000000,"range");
    std::vector<bool> composite(limit,false);
    for(int i=2;i*i<limit;i++) if(!composite[i])
        for(int j=i*i;j<limit;j+=i) composite[j]=true;
    for(int p=23;p<limit;p+=16) if(!composite[p]){
        int s=power(p-7,(p+1)/4,p);
        if(Word(s)*s%p!=Word(p-7)) continue;
        int t=(s-1)*Word((p+1)/2)%p, u=p-1-t;
        if(power(t,(p-1)/2,p)!=p-1) continue;
        check(t!=u && Word(t)*u%p==2,"roots");
        if(t>u) std::swap(t,u);
        int n=(p+63)/64;
        std::vector<Word> v(n+1), c(n);
        // Enumerate the nonzero squares by first differences.
        for(int j=1,x=1; j<=(p-1)/2; j++){
            v[x/64]|=Word(1)<<(x%64);
            x+=2*j+1;
            if(x>=p) x-=p;
        }
        auto shift=[&](int j){
            return j<0 ? Word(0) : (v[j/64]>>(j%64)) |
                   (j%64 ? v[j/64+1]<<(64-j%64) : 0);
        };
        auto window=[&](int j){
            if(j<0) j+=p;
            Word w=shift(j);
            if(j+64>p) w|=v[0]<<(p-j);
            return w;
        };
        // p<64 can require several wraps. Only the first p bits are used then.
        for(int i=0;i<n;i++) c[i]=v[i]&window(i*64-1);
        auto F=[&](int a){
            int count=0;
            for(int i=0;i<n;i++) count+=__builtin_popcountll(c[i]&window(i*64-a));
            return 8*count+7-p;
        };
        std::cout<<p<<' '<<t<<' '<<u;
        for(int x:{t,u,p-t,p-u,int(Word(t)*t%p),int(Word(u)*u%p)})
            std::cout<<' '<<F(x);
        std::cout<<'\n';
    }
}

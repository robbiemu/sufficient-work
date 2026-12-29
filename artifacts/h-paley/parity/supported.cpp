// All positive levels, in blocks of ratios. Use a constant field modulus
// for each measured field so the hot loop has no general integer division.
#include "panel.hpp"

template<int P>
struct Census : Field {
    using Field::Field;
    struct Leaf {
        int a, c, first, second, hits;
    };
    struct Stats {
        U pairs=0, cubes=0, fourths=0;
        int peak=0, ratio=0;
        void count(int d,int r) {
            pairs+=d;
            cubes+=U(d)*d*d;
            fourths+=U(d)*d*d*d;
            if (d>peak) {peak=d; ratio=r;}
        }
    };
    struct Level {
        std::array<Stats,4> stats{};
        U witnesses=0;
        int size=0;
    };

    static int divide(int u, int reciprocal) {
        return U(u)*reciprocal%P;
    }
    void run() const {
        check(q==P,"modulus");
        std::vector<Level> table(width);
        std::vector<std::array<Labels,4>> bins(width);
        for(int x=2;x<P;++x)
            bins[I[x]-base][2*(chi[x]>0)+(chi[x-1]>0)].push_back(x);
        for(int i=0;i<width;++i){
            auto& v=table[i];
            v.size=int(bins[i][2].size());
            check(v.size<=4096 && v.size==int(bins[i][3].size()),"level sizes");
        }
        constexpr int block=P>200000 ? 16384 : P>50000 ? 32768 : P;
        for(int lo=2;lo<P;lo+=block){
            int hi=std::min(P,lo+block);
            std::vector<std::vector<Leaf>> groups(hi-lo);
            for(const auto& level:bins) {
                const auto& list=level[2]; // a=x^{-1}, c=y^{-1}
                for(int a:list) for(int c:list){
                    int r=divide(a,inv[c]);
                    if(r<lo || r>=hi || chi[r-1]!=1) continue;
                    check(chi[P+1-a]==1 && chi[(P+r-a)%P]==1,"orientation");
                    groups[r-lo].push_back({a,c,inv[P+1-a],inv[(P+r-a)%P],0});
                }
            }
            for(const auto& level:bins) for(const auto& list:level)
                for(int b:list) for(int d:list){
                    int r=divide(b,inv[d]);
                    if(r<lo || r>=hi) continue;
                    for(auto& e:groups[r-lo]){
                        int delta=P+b-e.a;
                        if(delta==P) continue;
                        if(I[divide(delta,e.first)]!=I[divide(delta,e.second)]) continue;
                        if(fourth(e.a,b)==fourth(e.c,d)) ++e.hits;
                    }
                }
            for(int r=lo;r<hi;r++){
                auto& list=groups[r-lo];
                // Insertion order groups the positive pairs by level.
                for(auto it=list.begin();it!=list.end();){
                    int key=I[it->a];
                    auto& v=table[key-base];
                    std::array<int,4> n{};
                    do {
                        v.witnesses+=it->hits;
                        for(int j=0;j<=3 && j<=it->hits;++j) ++n[j];
                        ++it;
                    } while(it!=list.end() && I[it->a]==key);
                    for(int j=0;j<4;++j) v.stats[j].count(n[j],r);
                }
            }
        }
        for(int i=0;i<width;++i) if(table[i].size){
            auto& v=table[i];
            check(2*v.stats[0].pairs==U(v.size)*(v.size-1),"pair partition");
            std::cout<<P<<' '<<8*(base+i)+7-P<<' '<<v.size<<' '<<v.witnesses;
            for(auto &w:v.stats)
                std::cout<<' '<<w.pairs<<' '<<w.peak<<' '<<w.ratio<<' '<<w.cubes<<' '<<w.fourths;
            std::cout<<'\n';
        }
        std::cout.flush();
    }
};

template<int P> void measure() { Census<P>(P).run(); }

int main(int argc,char** argv) {
    check(argc<=2 && (argc==1 || std::string(argv[1])=="--large"), "optional --large");
    measure<31>(); measure<127>(); measure<191>(); measure<1031>();
    measure<4091>(); measure<8191>();
    if(argc>1){ measure<131071>(); measure<524287>(); }
}

// Test whether an oriented ratio pair extends by any further signed common mark.
// Each record has a=x^{-1}, c=a/r=y^{-1}, and counts distinct eligible b.
#include "panel.hpp"

struct Leaf {
    int a, c, n = 0;
};

struct Support : Field {
    using Field::Field;

    int div(int x, int y) const {
        return U(x)*inv[y]%q;
    }

    // Moving from 1 to r must preserve the two further quartets.
    bool hit(int a, int c, int b, int d, int r) const {
        if (I[normalize(a,b,1)] != I[normalize(a,b,r)]) return false;
        return fourth(a,b)==fourth(c,d);
    }

    void inspect(int t, bool details) const {
        Labels list;
        for(int x=2;x<q;++x)
            if(chi[x]==1 && chi[x-1]==1 && S[x]==t) list.push_back(x);
        check(list.size()>=2 && list.size()<=4096,"level outside checked size range");
        std::vector<std::vector<Leaf>> group(q);
        int peak=0;
        for(int x:list) for(int y:list) if(chi[(q+y-x)%q]==1){
            int r=div(y,x), a=inv[x], c=inv[y];
            check(r>1 && chi[r]==1 && chi[r-1]==1 && c==div(a,r),"ratio");
            check(I[a]==I[c] && chi[a-1]==-1 && chi[c-1]==-1,"positive pair");
            group[r].push_back({a,c});
            peak=std::max(peak,int(group[r].size()));
        }
        // Partition b and b/r by both signs and the common triple count.
        for(const Labels& level:levels){
            std::array<Labels,4> bins;
            for(int x:level) bins[2*(chi[x]>0)+(chi[x-1]>0)].push_back(x);
            for(const auto& bin:bins) for(int b:bin) for(int d:bin){
                int r=div(b,d);
                for(auto& leaf:group[r]){
                    if(b!=leaf.a && hit(leaf.a,leaf.c,b,d,r)) ++leaf.n;
                }
            }
        }
        std::array<int,4> maxima{};
        std::array<U,4> pairs{},cubes{},fourths{};
        int first=0;
        U witnesses=0;
        for(int r=2;r<q;++r) if(!group[r].empty()){
            std::array<U,4> n{};
            for(auto leaf:group[r]){
                witnesses+=leaf.n;
                for(int j=0;j<=3 && j<=leaf.n;++j) ++n[j];
                if(details) std::cout<<"leaf "<<q<<' '<<t<<' '<<r<<' '<<leaf.a<<' '<<leaf.n<<'\n';
            }
            if(!first && int(n[0])==peak){
                first=r;
                std::cout<<"peak "<<q<<' '<<t<<' '<<r;
                for(auto x:n) std::cout<<' '<<x;
                std::cout<<'\n';
            }
            for(int j=0;j<4;++j){
                maxima[j]=std::max(maxima[j],int(n[j]));
                pairs[j]+=n[j];
                cubes[j]+=n[j]*n[j]*n[j];
                fourths[j]+=n[j]*n[j]*n[j]*n[j];
            }
        }
        check(pairs[0]*2==list.size()*(list.size()-1),"orientations");
        for(int j=0;j<4;++j)
            std::cout<<"supported "<<q<<' '<<t<<' '<<j<<' '<<pairs[j]<<' '<<maxima[j]
                     <<' '<<cubes[j]<<' '<<fourths[j]<<'\n';
        std::cout<<"extensions "<<q<<' '<<t<<' '<<witnesses<<'\n';
    }
};

int main(int argc,char** argv) {
    bool details=argc>1 && std::string(argv[1])=="--details";
    int begin=details?2:1;
    check(argc>begin && (argc-begin)%2==0,"give prime and level pairs");
    for(int i=begin;i<argc;i+=2){
        int p=std::stoi(argv[i]);
        check(7<=p && p<=524287 && p%4==3,"range");
        for(int j=3;j*j<=p;j+=2) check(p%j,"prime");
        Support(p).inspect(std::stoi(argv[i+1]),details);
    }
}

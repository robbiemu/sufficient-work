// Enumerate the four-square condition in orbits/many.md before orbit exclusions.
#include "panel.hpp"

struct Faces : Field {
    using Field::Field;

    int ratio(int y, int x) const { return U(y)*inv[x]%q; }

    // Assumes (1,a,b) in transitive order, all nonzero squares.
    int h(int a,int b) const { return 8*I[ratio(b-1,a-1)]+7-q; }

    bool distinct(int a,int b,int c) const {
        std::array<int,4> points{1,a,b,c};
        std::array<int,12> rs{};
        int n=0;
        for(int x:points) for(int y:points) if(x!=y) rs[n++]=ratio(x,y);
        check(n==12,"repeated point");
        std::sort(rs.begin(),rs.end());
        return std::adjacent_find(rs.begin(),rs.end())==rs.end();
    }

    void run() const {
        U pairs=0, lines=0, faces=0, forks=0, thirds=0, exact=0, nontrivial=0, unique=0;
        Labels xs;
        std::vector<std::pair<int,int>> outgoing;
        for(const Labels& level:levels) {
            xs.clear();
            for(int a:level) if(chi[a]==1 && chi[a-1]==1) xs.push_back(a);
            for(int a:xs) {
                int t=8*I[a]+7-q;
                outgoing.clear();
                // Orient an unordered pair by b/a-1 being square.
                for(int b:xs) if(b!=a){
                    int u=ratio(b,a);
                    if(chi[u-1]!=1) continue;
                    ++pairs;
                    if(I[u]!=I[a]) continue;
                    ++lines;
                    int s=h(a,b);
                    if(fourth(a,b)+1!=-s) continue;
                    ++faces;
                    outgoing.emplace_back(b,s);
                }
                for(auto [b,s]:outgoing) for(auto [c,v]:outgoing) {
                    if(s!=v || chi[(q+c-b)%q]!=1) continue;
                    ++forks;
                    if(I[ratio(c,b)]!=I[a] || h(b,c)!=s || fourth(b,c)+1!=-s) continue;
                    ++thirds;
                    int u=ratio(b,a), w=ratio(c,a);
                    if(h(u,w)!=s || fourth(u,w)+1!=-s) continue;
                    ++exact;
                    if(t==0 && s==0) continue;
                    ++nontrivial;
                    if(!distinct(a,b,c)) continue;
                    ++unique;
                    std::cout<<"candidate "<<q<<' '<<t<<' '<<s<<' '<<a<<' '<<b<<' '<<c<<'\n';
                }
            }
        }
        std::cout<<"faces "<<q<<' '<<pairs<<' '<<lines<<' '<<faces<<' '<<forks<<' '
                 <<thirds<<' '<<exact<<' '<<nontrivial<<' '<<unique<<std::endl;
    }
};

bool eligible(int p) {
    if(p<7 || p%4!=3) return false;
    for(int i=3;i*i<=p;i+=2) if(p%i==0) return false;
    return true;
}

int main(int argc,char** argv) {
    check(argc>=2,"supply primes or --sweep lo hi");
    if(std::string(argv[1])=="--sweep"){
        check(argc==4,"sweep bounds");
        int lo=std::stoi(argv[2]),hi=std::stoi(argv[3]);
        check(7<=lo && lo<hi && hi<=524288,"range");
        for(int p=lo;p<hi;++p) if(eligible(p)) Faces(p).run();
    } else {
        for(int i=1;i<argc;i++){
            int p=std::stoi(argv[i]);
            check(p<=524287 && eligible(p),"prime");
            Faces(p).run();
        }
    }
}

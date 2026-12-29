// Two increasing moves tied on three fixed anchors, now using quartics.
// See identification.md for why extending to just six positions suffices.
#include "panel.hpp"

struct Move { int x, y; };

struct Aligned : Field {
    using Field::Field;

    // Check distinctness on each side, allowing crossed images.
    bool fits(const Move* a, int n, Move m) const {
        for(int i=0;i<n;++i) if(a[i].x==m.x || a[i].y==m.y) return false;
        for(int i=0;i<n;++i) for(int j=0;j<i;++j){
            int u=normalize(a[i].x,a[j].x,m.x);
            int v=normalize(a[i].y,a[j].y,m.y);
            if(I[u]!=I[v]) return false;
            for(int k=0;k<j;++k){
                int s=normalize(a[i].x,a[j].x,a[k].x);
                int t=normalize(a[i].y,a[j].y,a[k].y);
                if(fourth(s,u)!=fourth(t,v)) return false;
            }
        }
        return true;
    }

    template<int Q>
    void census(U expected){
        check(q==Q,"field");
        std::vector<std::uint16_t> table(q);
        check(width<=364,"table width");
        for(int z=2;z<q;++z) table[z]=I[z]-base;
        Labels head(width*width),next(q),used(q);
        std::vector<Move> moves;
        U mass=0,anchors=0,ties=0,total=0,tests=0,five=0,fixed=0,inc=0,dec=0;
        for(int a=2;a<q;++a){
            int b=normalize(0,a,1),c=normalize(1,a,0);
            if(a>b || a>c) continue;
            int weight=1+(a!=b)+(c!=a && c!=b);
            mass+=weight;
            ++anchors;
            moves.clear();
            U s=scale[a], t=scale[a-1];
            int i=chi[a]<0, j=chi[a-1]<0;
            // Each list has one T(0,1,z) and is sorted by z. Add the
            // remaining two T colors to the key before testing the quartic.
            for(const auto &list:levels){
                int n=0;
                for(int z:list) if(z!=a){
                    int u=table[(s*z+i)%Q], v=table[(t*(z-1)+j)%Q];
                    int k=u*width+v, prior=head[k];
                    if(!prior) used[n++]=k;
                    else {
                        int g=fourth(a,z);
                        for(int x=prior;x;x=next[x])
                            if(fourth(a,x)==g) moves.push_back({x,z});
                    }
                    next[z]=prior;
                    head[k]=z;
                }
                for(int l=0;l<n;++l) head[used[l]]=0;
            }
            ties+=weight*moves.size();
            total+=moves.size();
            Move A[5]={{0,0},{1,1},{a,a},{},{}};
            for(std::size_t l=0;l<moves.size();++l){
                A[3]=moves[l];
                check(A[3].x<A[3].y,"increasing");
                for(std::size_t r=l+1;r<moves.size();++r){
                    ++tests;
                    A[4]=moves[r];
                    if(!fits(A,4,A[4])) continue;
                    ++five;
                    for(int z=2;z<q;++z) if(z!=a)
                        fixed+=fits(A,5,{z,z});
                    for(auto m:moves){
                        inc+=fits(A,5,m);
                        dec+=fits(A,5,{m.y,m.x});
                    }
                }
            }
        }
        check(mass==U(q-2) && ties==3*expected,"coverage");
        std::cout<<"core "<<q<<" representatives "<<anchors<<" moves "<<total
                 <<" weighted "<<ties<<" tests "<<tests<<" five "<<five
                 <<" fixed "<<fixed<<" increasing "<<inc<<" decreasing "<<dec<<std::endl;
    }
};

int main(int argc,char**argv){
    if(argc==1){
        Aligned(31).census<31>(100);
        Aligned(127).census<127>(777);
        Aligned(8191).census<8191>(94433);
    } else if(argc==2 && std::string(argv[1])=="131071"){
        Aligned(131071).census<131071>(1656475);
    } else if(argc==2 && std::string(argv[1])=="524287"){
        Aligned(524287).census<524287>(7094466);
    } else throw std::invalid_argument("optional size 131071 or 524287");
}

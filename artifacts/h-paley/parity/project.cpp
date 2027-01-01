// Signed four-row histories and the five projections of a projective five-set.
// See border.md for the decoder. This is a census, outside the decoder cost.
#include "panel.hpp"
#include <utility>

using Key = std::array<int,6>;
struct Edge {
    Key key;
    int c,z;
    bool operator<(const Edge& b) const {
        if (key!=b.key) return key<b.key;
        return c==b.c ? z<b.z : c<b.c;
    }
};

struct Project : Field {
    using Field::Field;
    std::vector<Edge> rows;
    U ordered=0;

    int div(int a,int b) const { return U(a)*inv[b]%q; }
    int diff(int x,int y) const { return (q+x-y)%q; }

    Key key(int c,int z) const {
        int signs=(chi[c]>0)+2*(chi[c-1]>0)+4*(chi[z]>0)
                  +8*(chi[z-1]>0)+16*(chi[diff(z,c)]>0);
        return {signs,I[c],I[z],I[normalize(0,c,z)],I[normalize(1,c,z)],fourth(c,z)};
    }

    // Canonicalize the three finite anchors by all six affine changes of
    // order. The scale may be nonsquare. Equal signs make the diagonal
    // corrections the same in every image.
    std::vector<std::array<int,3>> frames(int c) const {
        std::vector<std::array<int,3>> out;
        Labels seen;
        std::array<int,3> p{0,1,c};
        do {
            int mult=inv[diff(p[1],p[0])];
            int a=U(diff(p[2],p[0]))*mult%q;
            if (a<c) return {};
            if (std::find(seen.begin(),seen.end(),a)==seen.end()){
                seen.push_back(a);
                out.push_back({a,p[0],mult});
            }
        } while (std::next_permutation(p.begin(),p.end()));
        return out;
    }

    // The three sign bits for z are checked before the fourth moment.
    template<int Fixed=0>
    void census(){
        int p=Fixed ? Fixed : q;
        check(p==q,"field");
        Labels table(q);
        std::vector<Labels> strata(4*width);
        for (int z=2;z<q;++z){
            table[z]=I[z]-base;
            strata[4*table[z]+(chi[z]>0)+2*(chi[z-1]>0)].push_back(z);
        }
        Labels head(2*width*width),next(q),used(q),multi(q),group,subset;
        for (int c=2;c<q;++c){
            auto images=frames(c);
            if (images.empty()) continue;
            ordered+=U(images.size())*(q-3);
            U s=scale[c],t=scale[c-1];
            int i=chi[c]<0, j=chi[c-1]<0;
            for (const auto& list:strata){
                int n=0,m=0;
                for (int z:list) if (z!=c){
                    int u=table[(s*z+i)%p], v=table[(t*(z-1)+j)%p];
                    int k=2*(u*width+v)+(chi[z<c ? z-c+p : z-c]>0);
                    int prior=head[k];
                    if (!prior) used[n++]=k;
                    else if (!next[prior]) multi[m++]=k;
                    next[z]=prior;
                    head[k]=z;
                }
                for (int l=0;l<m;++l){
                    group.clear();
                    for (int z=head[multi[l]];z;z=next[z]) group.push_back(z);
                    while (group.size()>=2){
                        int z=group.back(), g=fourth(c,z);
                        group.pop_back();
                        subset.assign(1,z);
                        for (std::size_t r=0;r<group.size();){
                            if (fourth(c,group[r])!=g){ ++r; continue; }
                            subset.push_back(group[r]);
                            group[r]=group.back();
                            group.pop_back();
                        }
                        if (subset.size()<2) continue;
                        for (auto [a,b,mult]:images){
                            Key history{};
                            for (int x:subset){
                                int y=U(diff(x,b))*mult%q;
                                auto v=key(a,y);
                                if (x==subset[0]) history=v;
                                check(history==v,"transport");
                                rows.push_back({v,a,y});
                            }
                        }
                    }
                }
                for (int l=0;l<n;++l) head[used[l]]=0;
            }
        }
        check(ordered==U(q-2)*(q-3),"missing frame");
        std::sort(rows.begin(),rows.end());
    }

using Parts = std::array<std::pair<int,int>,5>;
    Parts parts(int c,int z) const {
        int u=div(z,c), v=div(z-1,c-1);
        return {{{c,z},{z,c},{u,inv[c]},{v,q-inv[c-1]},
                 {div(v,u),div(c,c-1)}}};
    }

    int invariant(int a,int b,int c,int d) const {
        // The first argument -1 denotes infinity. Use the coordinate
        // mapping (a,b,c) to (infinity,0,1).
        int x=div(diff(d,b),diff(c,b));
        if (a!=-1) x=U(x)*div(diff(c,a),diff(d,a))%q;
        int r=U(x)*(x-1)%q;
        check(r!=0,"coincident points");
        return U(256)*(r+1)%q*(r+1)%q*(r+1)%q*inv[r]%q*inv[r]%q;
    }

    bool separated(int a,int z,int w) const {
        const int p[]={-1,0,1,a,z,w};
        std::array<int,15> js{};
        int n=0;
        for (int i=0;i<3;++i) for (int j=i+1;j<4;++j)
        for (int k=j+1;k<5;++k) for (int l=k+1;l<6;++l){
            int x=invariant(p[i],p[j],p[k],p[l]);
            for (int u=0;u<n;++u) if (js[u]==x) return false;
            js[n++]=x;
        }
        return true;
    }

    // Deleting vertices from a fixed history, at fixed signs, amounts to
    // comparing one coordinate per part. Input lacks only z-singletons.
    Labels peel(const std::vector<Parts>& graph, int axes, int minimum, bool distinct) const {
        Labels alive;
        for (int i=0;i<int(graph.size());++i) alive.push_back(i);
        while (alive.size()>=std::size_t(minimum*minimum)){
            Labels kept;
            for (int i:alive){
                bool ok=true;
                for (int k=0;k<axes && ok;++k){
                    auto [a,x]=graph[i][k];
                    int count=1;
                    for (int j:alive) if (i!=j && graph[j][k].first==a){
                        if (distinct && !separated(a,x,graph[j][k].second)) continue;
                        if (++count>=minimum) break;
                    }
                    ok=count>=minimum;
                }
                if (ok) kept.push_back(i);
            }
            if (kept.size()==alive.size()) return kept;
            alive.swap(kept);
        }
        return {};
    }

void report(bool details){
        U ties=0, whole=0;
        std::array<U,7> all{}, outside{};
        for (std::size_t lo=0,hi;lo<rows.size();lo=hi){
            const auto& key=rows[lo].key;
            bool flat=key[5]==-1;
            for (int j=1;j<=4;++j) flat=flat && 8*key[j]+7==q;
            hi=lo+1;
            while (hi<rows.size() && rows[hi].key==key) ++hi;
            for (std::size_t i=lo;i<hi;++i){
                auto [v,a,z]=rows[i];
                if (details) std::cout<<"edge "<<q<<" "<<a<<" "<<z<<"\n";
                for (std::size_t j=i+1;j<hi && rows[j].c==a;++j){
                    check(rows[j].z>z,"duplicate");
                    ++ties;
                    whole+=separated(a,z,rows[j].z);
                }
            }
            if (hi-lo<4) continue;
            std::vector<Parts> graph;
            for (std::size_t i=lo;i<hi;++i) graph.push_back(parts(rows[i].c,rows[i].z));
            const int axes[]={2,4,5,2,4,5,5};
            for (int j=0;j<7;++j){
                auto nodes=peel(graph,axes[j],j==6 ? 3 : 2,j>=3 && j<6);
                all[j]+=nodes.size();
                if (!flat) outside[j]+=nodes.size();
                if (details) for (int i:nodes){
                    auto& e=rows[lo+i];
                    std::cout<<"kept "<<q<<" "<<j<<" "<<e.c<<" "<<e.z<<"\n";
                }
            }
        }
        std::cout<<"survey "<<q<<" "<<ordered<<" "<<rows.size()<<" "<<ties<<" "<<whole;
        for (auto v:all) std::cout<<" "<<v;
        for (auto v:outside) std::cout<<" "<<v;
        std::cout<<std::endl;
    }
};

int main(int argc,char**argv){
    int start=1;
    bool details=argc>1 && std::string(argv[1])=="--details";
    if (details) ++start;
    check(start<argc,"give primes or --sweep lower upper");
    bool sweep=std::string(argv[start])=="--sweep";
    check(!sweep || argc==start+3,"sweep range");
    int lo=sweep ? std::stoi(argv[start+1]) : start;
    int hi=sweep ? std::stoi(argv[start+2]) : argc;
    check(0<lo && lo<hi && hi<=524288,"range");
    for (int x=lo;x<hi;++x){
        int q=sweep ? x : std::stoi(argv[x]);
        bool prime=q>=7 && q<=524287 && q%4==3;
        for (int j=2;prime && j*j<=q;++j) if (q%j==0) prime=false;
        if (sweep && !prime) continue;
        check(prime,"expected prime 3 mod 4, at least 7");
        Project p(q);
        if (q==131071) p.census<131071>();
        else if (q==524287) p.census<524287>();
        else p.census();
        p.report(details);
    }
}

// Independent audit of the seven-row search, unequal root correspondences.
// c++ -O3 -std=c++17 -Wall -Wextra -pedantic check.cpp -o check
// ./check 524287 [lo hi]    where lo <= T < hi
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>
#include <map>
#include <tuple>
using namespace std;
using U = unsigned long long;
static_assert(sizeof(U)==8);
using H = uint16_t;
using B = uint8_t;

// 2 KiB pieces shared between the two joins.
struct Pool {
    enum { n = 256 };
    vector<unique_ptr<U[]>> all;
    vector<U*> unused;
    U *get() {
        if(unused.empty()) {
            all.emplace_back(new U[n]);
            return all.back().get();
        }
        U *p=unused.back(); unused.pop_back(); return p;
    }
};
struct Pile {
    vector<U*> pages;
    unsigned size=0;
    void add(Pool &pool,U v) {
        unsigned j=size++%Pool::n;
        if(j==0)pages.push_back(pool.get());
        pages.back()[j]=v;
    }
    template<class F> void walk(F f) const {
        unsigned left=size;
        for(const U *page:pages){
            unsigned n=min<unsigned>(left,Pool::n);
            for(unsigned i=0;i<n;i++)f(page[i]);
            left-=n;
        }
        assert(left==0);
    }
    // Data are grouped by the top 12 or 24 bits of each entry.
    template<bool twice> void drain(Pool &pool,vector<U>&out,vector<U>&tmp) {
        unsigned first[4096]={}, second[4096]={};
        walk([&](U v){++first[v>>52]; if(twice)++second[(v>>40)&4095];});
        for(int i=1;i<4096;i++){
            first[i]+=first[i-1];
            if(twice)second[i]+=second[i-1];
        }
        out.resize(size);
        if(twice) {
            tmp.resize(size);
            walk([&](U v){tmp[--second[(v>>40)&4095]]=v;});
            for(U v:tmp)out[--first[v>>52]]=v;
        } else walk([&](U v){out[--first[v>>52]]=v;});
        pool.unused.insert(pool.unused.end(),pages.begin(),pages.end());
        pages.clear(); size=0;
    }
};

template<unsigned Q> struct Audit {
    static constexpr int P=Q-1;
    static_assert(Q%64==63 || Q==31);
    static_assert(Q<=524287);
    struct Level { int t, freq; vector<int> roots; };
    vector<Level> levels;
    vector<int> lg,exp,raw,h;
    vector<int16_t> cubic;
    vector<H> colors[2];
    vector<B> fast[2];
    vector<int8_t> sign;
    using Triple=array<int,3>;
    Triple perms[6];
    int allowed[64][64]{};
    Pool pool;
    vector<U> tmp,out;
    U records=0,moves=0,pairs=0,five=0,six=0,seven=0,full=0;
    int neg(int x) const {return lg[x]&1;}
    int chi(int x) const {return 1-2*neg(x);}
    int root(int a,int b,int z) const {
        if(neg((b-a+Q)%Q))swap(a,b);
        return exp[lg[(z-a+Q)%Q]+P-lg[(b-a+Q)%Q]];
    }
    static int order(int x,int y,int z) {
        return (x<y)+2*(x>y)+4*(x<z)+8*(x>z)+16*(y<z)+32*(y>z);
    }
    Audit():lg(Q),exp(2*P),raw(Q),h(Q),cubic(2*P),sign(2*Q) {
        // Find a generator. Represent nonzero labels by their base-g logarithm.
        for(int g=2;;g++) {
            int t=1,i=0;
            do {exp[i]=exp[i+P]=t;lg[t]=i++;t=U(t)*g%Q;}while(t!=1 && i<P);
            if(i==P && t==1) break;
            assert(g<P);
        }
        for(int x=1;x<=P;x++){
            assert(exp[lg[x]]==x);
            sign[x]=sign[x+Q]=chi(x);
            h[x]=(lg[x]+P-lg[x-1])%P;
        }
        // Direct signed triple moment and all-plus count on every normalized label.
        constexpr int words=(Q+63)/64;
        vector<U> plus(2*words+1), both(words), diff(words);
        for(int x=1;x<=P;x++) if(chi(x)>0)
            for(unsigned y:{unsigned(x),x+Q})plus[y/64]|=U(1)<<(y%64);
        const U last=~U(0)>>(64*words-Q);
        for(int i=0;i<words;i++){
            U a=plus[i], b=(a<<1)|(i?plus[i-1]>>63:0);
            if(i==words-1){a&=last;b&=last;}
            both[i]=a&b; diff[i]=a^b;
        }
        map<int,int> freq;
        for(int z=2;z<=P;z++){
            unsigned offset=Q-z, b=offset%64;
            int cnt=0,s=0;
            for(int k=0;k<words;k++){
                const U *p=plus.data()+k+(offset/64);
                U row=p[0]>>b;
                if(b)row|=p[1]<<(64-b);
                if(k==words-1)row&=last;
                cnt+=__builtin_popcountll(row&both[k]);
                s+=__builtin_popcountll(row^diff[k]);
            }
            raw[z]=cnt;
            freq[cnt]++;
            // Delete the three diagonal columns from the signed triple.
            int c=2*s-int(Q)+chi(z)-chi(z-1)+chi(z)*chi(z-1);
            assert(c>=-2048&&c<2048);
            cubic[lg[z]]=cubic[lg[z]+P]=c;
        }
        assert(freq.size()<=512);
        for(auto [t,f]:freq)levels.push_back({t,f,{}});
        sort(levels.begin(),levels.end(),[](auto &a,auto &b){return a.freq!=b.freq?a.freq<b.freq:a.t<b.t;});
        map<int,int> rank;
        for(int i=0;i<int(levels.size());i++)rank[levels[i].t]=i;
        for(auto &v:colors)v.resize(2*P);
        for(int z=2;z<=P;z++) {
            int r=rank[raw[z]];
            colors[0][lg[z]]=colors[0][lg[z]+P]=r;
            colors[1][lg[Q+1-z]]=colors[1][lg[Q+1-z]+P]=r;
            // Use the greatest normalized third label.
            if(z>=root(0,z,1)&&z>=root(1,z,0))levels[r].roots.push_back(z);
        }
        for(int i=0;i<2;i++) fast[i].assign(colors[i].begin(),colors[i].end());
        Triple p{0,1,2};
        for(int i=0;i<6;i++){
            perms[i]=p;
            for(int x=0;x<3;x++) for(int y=0;y<3;y++) for(int z=0;z<3;z++){
                int v[]={x,y,z};
                int w=order(v[p[0]],v[p[1]],v[p[2]]);
                allowed[w][order(x,y,z)]|=1<<i;
            }
            next_permutation(p.begin(),p.end());
        }
    }
    // Invert j at u and send 1/(v-u),1/(x-u) to 0,1.
    // Delete the missing j'=0 and add the four diagonal products.
    int fourth(int u,int v,int x,int y) const {
        int a=(v-u+Q)%Q,b=(x-u+Q)%Q,c=(y-u+Q)%Q;
        int d=(x-v+Q)%Q,e=(y-v+Q)%Q,f=(y-x+Q)%Q;
        int t=(lg[b]+lg[e]+2*P-lg[c]-lg[d])%P;
        return chi(c)*chi(d)*cubic[t]-1
            +chi(a)*chi(b)*chi(c)-chi(a)*chi(d)*chi(e)
            +chi(f)*(chi(b)*chi(d)-chi(c)*chi(e));
    }
    int color(int u,int v,int w) const {
        int x=lg[(v-u+Q)%Q],y=lg[(w-u+Q)%Q];
        return colors[x&1][y+P-x];
    }
    void validate() const {
        vector<int> covered(Q);
        for(auto &level:levels) for(int a:level.roots) {
            Triple labels{0,1,a};
            for(auto p:perms) {
                int u=labels[p[0]],v=labels[p[1]],w=labels[p[2]];
                int z=root(u,v,w);
                assert(!covered[z]||covered[z]==a);
                assert(raw[z]==level.t);
                covered[z]=a;
            }
        }
        for(int z=2;z<=P;z++)assert(covered[z]);
        // Direct scan on reproducible quartets, including the first pair 0,1.
        for(int t=0;t<32;t++){
            int x=exp[U(421)*t%P],y=exp[(U(421)*t+1)%P];
            int u=0,v=1;
            if(x==1)continue;
            if(t&1){u=exp[(U(421)*t+2)%P];v=exp[(U(421)*t+3)%P];}
            int g=0,c=0;
            for(int z=0;z<=P;z++){
                int a=sign[Q+z-u]>0,b=sign[Q+z-v]>0,d=sign[Q+z-x]>0,e=sign[Q+z-y]>0;
                c+=a&b&d;
                g+=(2*a-1)*(2*b-1)*(2*d-1)*(2*e-1);
            }
            assert(g==fourth(u,v,x,y));
            assert(c==levels[color(u,v,x)].t);
        }
    }
    // Split the 37-bit key by the smallest rank and four low bits of the largest.
    // Store the common-plus count itself as the last 10 bits of the key.
    vector<Pile> generate(int r) {
        vector<Pile> input(8192);
        auto &roots=levels[r].roots;
        struct Point {int z, x, y, h, rank;};
        vector<Point> list;
        list.reserve(Q);
        int totals[512];
        for(int j=0;j<int(levels.size());j++) totals[j]=levels[j].t;
        for(int z=2;z<=P;z++){
            int t=colors[0][lg[z]];
            if(t>=r)list.push_back({z,lg[z],lg[z-1],h[z],t});
        }
        for(int i=0;i<int(roots.size());i++){
            int a=roots[i],s=chi(a),t=chi(a-1);
            auto A=colors[neg(a)].data()+P-lg[a],B1=colors[neg(a-1)].data()+P-lg[a-1];
            const auto S=cubic.data()+P+h[a];
            const auto delta=sign.data()+Q-a;
            for(auto pt:list) {
                int x=B1[pt.y],y=A[pt.x],z=pt.z,c=pt.rank;
                if(x<r || y<r || z==a)continue;
                int u=1-2*(pt.x&1),v=1-2*(pt.y&1);
                int g=t*u*S[-pt.h]-1+s*u-t*v+delta[z]*(s*t-u*v);
                int w=8*(totals[r]+totals[x]+totals[y]+totals[c])-3*int(Q)+14+g;
                assert(w>=0 && w%16==0);
                int d=w/16-int(Q)/16+512;
                assert(0<=d && d<1024);
                int lo=min(min(x,y),c), hi=max(max(x,y),c), mid=x+y+c-lo-hi;
                int block=lo*16+(hi&15);
                U key=(mid<<15)|((hi>>4)<<10)|d;
                input[block].add(pool,(key<<40)|(U(order(x,y,c))<<30)|(U(i)<<19)|z);
            }
        }
        for(auto &b:input)records+=b.size;
        return input;
    }
    struct Move { int a,b; };
    using Group=array<Move,7>;
    bool ok3(Move x,Move y,Move z) const {
        return color(x.a,y.a,z.a)==color(x.b,y.b,z.b);
    }
    bool ok4(Move u,Move v,Move x,Move y) const {
        return fourth(u.a,v.a,x.a,y.a)==fourth(u.b,v.b,x.b,y.b);
    }
    bool histogram(Group panel) const {
        int counts[128]={};
        for(int j=0;j<=P;j++) {
            int a=0,b=0;
            for(Move m:panel){
                a=2*a+(sign[j+Q-m.a]>0);
                b=2*b+(sign[j+Q-m.b]>0);
            }
            ++counts[a];--counts[b];
        }
        return all_of(counts,counts+128,[](int x){return x==0;});
    }
    struct Vertex {Move m; int l,r;};
    vector<Vertex> vs;
    vector<array<int,2>> edges;
    vector<Triple> triangles;
    // Edges count fives. Keep a triangle only after testing the triple of
    // new moves and each fourth with a root, and test all four new moves last.
    void graph(const U *data,int n,Move a,Move b,Move c) {
        if(a.a==a.b)swap(a,b);
        if(a.a==a.b)swap(a,c);
        assert(a.a!=a.b);
        edges.clear();
        vs.resize(n);
        for(int i=0;i<n;i++){
            int x=(data[i]>>19)&Pmask,y=data[i]&Pmask;
            vs[i]={{x,y},lg[(x-a.a+Q)%Q],lg[(y-a.b+Q)%Q]};
        }
        auto *v=vs.data();
        for(int i=1;i<n;i++){
            auto L=fast[v[i].l&1].data()+P-v[i].l;
            auto R=fast[v[i].r&1].data()+P-v[i].r;
            for(int j=0;j<i;j++){
                // A cheap necessary condition. Recheck without truncation.
                if(L[v[j].l]!=R[v[j].r])continue;
                Move x=v[i].m,y=v[j].m;
                if(x.a==y.a||x.b==y.b)continue;
                if(ok3(b,x,y)&&ok3(c,x,y)&&ok3(a,x,y)
                  &&ok4(a,b,x,y)&&ok4(a,c,x,y)&&ok4(b,c,x,y))
                    edges.push_back({i,j});
            }
        }
        five+=edges.size();
        if(edges.size()<3)return;
        triangles.clear();
        for(size_t m=0;m<edges.size();m++){
            auto [i,j]=edges[m];
            for(size_t t=m;t && edges[t-1][0]==i;t--){
                int k=edges[t-1][1];
                if(!binary_search(edges.begin(),edges.end(),array<int,2>{j,k}))continue;
                Move x=v[i].m,y=v[j].m,z=v[k].m;
                if(ok3(x,y,z)&&ok4(a,x,y,z)&&ok4(b,x,y,z)&&ok4(c,x,y,z))
                    triangles.push_back({i,j,k});
            }
        }
        six+=triangles.size();
        if(triangles.size()<4)return;
        sort(triangles.begin(),triangles.end());
        for(size_t m=0;m<triangles.size();m++){
            auto [i,j,k]=triangles[m];
            for(size_t t=m;t && triangles[t-1][0]==i && triangles[t-1][1]==j;t--){
                int d=triangles[t-1][2];
                if(binary_search(triangles.begin(),triangles.end(),Triple{i,k,d})
                  &&binary_search(triangles.begin(),triangles.end(),Triple{j,k,d})
                  &&ok4(v[i].m,v[j].m,v[k].m,v[d].m)){
                    ++seven;
                    Group panel{a,b,c,v[i].m,v[j].m,v[k].m,v[d].m};
                    if(histogram(panel))++full;
                }
            }
        }
    }
    static constexpr unsigned Pmask=(1<<19)-1;
    void process(int r) {
        auto &roots=levels[r].roots;
        int n=int(roots.size());
        assert(n<2048);
        U start=records,before=pairs;
        vector<int> keep(n);
        for(int i=0;i<n;i++)for(int j=0;j<6;j++){
            Triple a{0,1,roots[i]},p=perms[j];
            int u=a[p[0]],v=a[p[1]],w=a[p[2]];
            int slope=(v-u+Q)%Q;
            if(chi(slope)<0 || (U(slope)*roots[i]+u)%Q!=unsigned(w))keep[i]|=1<<j;
        }
        // Only equal representatives can yield an aligned root correspondence.
        auto input=generate(r);
        vector<Pile> output((6*n*n+4095)/4096);
        for(auto &pile:input) if(pile.size){
            pile.template drain<true>(pool,out,tmp);
            for(size_t k=0,end;k<out.size();k=end){
                for(end=k+1;end<out.size() && (out[k]>>40)==(out[end]>>40);end++){}
                for(size_t i=k;i<end;i++){
                    U l=out[i];
                    int a=(l>>19)&2047;
                    const int *mask=allowed[(l>>30)&63];
                    for(size_t j=k;j<end;j++){
                        U t=out[j];
                        int b=(t>>19)&2047;
                        if(b<a)continue;
                        int m=mask[(t>>30)&63];
                        if(a==b)m&=keep[a];
                        while(m) {
                            int code=(a*n+b)*6+__builtin_ctz(unsigned(m));
                            m&=m-1;
                            output[code>>12].add(pool,(U(code&4095)<<52)|((l&Pmask)<<19)|(t&Pmask));
                        }
                    }
                }
            }
        }
        for(int block=0;block<int(output.size());block++) if(output[block].size) {
            output[block].drain<false>(pool,out,tmp);
            moves+=out.size();
            for(size_t i=0,j;i<out.size();i=j) {
                for(j=i+1;j<out.size() && (out[i]>>52)==(out[j]>>52);j++){}
                if(j==i+1)continue;
                int id=4096*block+(out[i]>>52);
                int size=int(j-i);
                pairs+=U(size)*(size-1)/2;
                Triple p=perms[id%6],right{0,1,roots[id/6%n]};
                graph(out.data()+i,size,{0,right[p[0]]},{1,right[p[1]]},{roots[id/6/n],right[p[2]]});
            }
        }
        assert(pool.all.size()==pool.unused.size());
        printf("bucket %u %d %d %llu %llu %llu %llu %llu %llu %llu\n",Q,levels[r].t,n,
            records-start,pairs-before,pairs,five,six,seven,full);
        fflush(stdout);
    }
    void run(int lo,int hi) {
        validate();
        for(int t=lo;t<hi;t++)for(int r=0;r<int(levels.size());r++)
            if(levels[r].t==t)process(r);
        printf("core %u interval %d %d keys %llu fourth %llu pairs %llu fifth %llu sixth %llu seventh %llu full %llu\n",
            Q,lo,hi,records,moves,pairs,five,six,seven,full);
        fprintf(stderr,"q=%u max pool=%zu MiB\n",Q,pool.all.size()/512);
    }
};
int main(int argc,char **argv){
    if(argc==1){
        Audit<31>().run(0,31);
        Audit<127>().run(0,127);
        Audit<8191>().run(0,8191);
    } else if(argc==2&&atoi(argv[1])==131071) Audit<131071>().run(0,131071);
    else if(argc==2&&atoi(argv[1])==524287)Audit<524287>().run(0,524287);
    else if(argc==4&&atoi(argv[1])==524287)Audit<524287>().run(atoi(argv[2]),atoi(argv[3]));
    else return 1;
}

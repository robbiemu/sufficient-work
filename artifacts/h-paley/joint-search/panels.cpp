// Complete the search for matches with an inequivalent starting triple.
// Each bucket takes a rarest common-plus count as its first triple.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Int = std::int64_t;
using Word = std::uint64_t;
using Triple = std::array<int,3>;
using Labels = std::vector<int>;
struct Move { int x, y; };
void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
struct Search {
    static_assert(Q <= 131071 && Q%4 == 3);
    std::array<Triple,6> perm{};
    int allowed[8][8][4]{};
    Labels chi, inv, scale, order, S;
    std::vector<unsigned char> value;
    std::vector<Labels> roots;
    int base;
    Word fitted=0, matched=0, trials=0, fifth=0, sixth=0, seventh=0, full=0;
    std::array<Move,7> panel{};

    int norm(int a, int b, int z) const {
        int d = (Q+b-a)%Q;
        return (Int(scale[d])*((Q+z-a)%Q)+(chi[d]<0))%Q;
    }
    int triple(int a, int b, int z) const { return value[norm(a,b,z)]; }
    int quartic(int a, int z) const {
        // Signed fourth moment on 0,1,a,z by inverting about z.
        int d=(Q+z-a)%Q, x=Int(Q+1-a)*z%Q*inv[d]%Q;
        return -1+chi[d]*S[x]+chi[a]*chi[z]-chi[a-1]*chi[z-1]
               +chi[d]*(chi[a]*chi[a-1]-chi[z]*chi[z-1]);
    }
    int G(int i,int j,int x,int z) const {return quartic(norm(i,j,x),norm(i,j,z));}

    static int code(Triple &t) {
        int s=0;
        if(t[0]>t[1]) {std::swap(t[0],t[1]); s|=1;}
        if(t[1]>t[2]) {std::swap(t[1],t[2]); s|=2;}
        if(t[0]>t[1]) {std::swap(t[0],t[1]); s|=4;}
        return s;
    }
    void prepare() {
        // Which permutations match two ordered triples of colors? Index by
        // their sorting networks and equality of adjacent sorted values.
        Triple v{0,1,2};
        for(int i=0;i<6;i++,std::next_permutation(v.begin(),v.end())) perm[i]=v;
        for(auto a:perm) for(auto b:perm) for(int eq=0;eq<4;eq++) {
            auto p=a,r=b;
            int i=code(p),j=code(r);
            auto group=[eq](int u){return (u>0 && !(eq&1))+(u>1 && !(eq&2));};
            for(int k=0;k<6;k++) {
                bool ok=true;
                for(int h=0;h<3;h++) ok&=group(a[h])==group(b[perm[k][h]]);
                if(ok) allowed[i][j][eq]|=1<<k;
            }
        }
        std::bitset<Q> squares;
        for(int j=1;j<Q;j++) squares[Int(j)*j%Q]=1;
        auto both=squares & ((squares<<1)|(squares>>(Q-1)));
        inv.resize(Q); chi.resize(Q); scale.resize(Q); S.resize(Q); value.resize(Q);
        Labels raw(Q);
        inv[1]=1;
        for(int i=1;i<Q;i++) {
            if(i>1) inv[i]=Q-Int(Q/i)*inv[Q%i]%Q;
            check(Int(inv[i])*i%Q==1 && squares[i]!=squares[Q-i],"field");
            chi[i]=squares[i]?1:-1;
            scale[i]=squares[i]?inv[i]:Q-inv[i];
            if(i>1) {
                raw[i]=(both & ((squares<<i)|(squares>>(Q-i)))).count();
                S[i]=8*raw[i]-Q+7-4*(chi[i]<0 && chi[i-1]>0);
            }
        }
        base=*std::min_element(raw.begin()+2,raw.end());
        int n=1+*std::max_element(raw.begin()+2,raw.end())-base;
        check(n<=256,"triple width");
        Labels freq(n), cols(n);
        roots.resize(n);
        int mass=0;
        for(int z=2;z<Q;z++){
            value[z]=raw[z]-base;
            ++freq[value[z]];
            int u=norm(0,z,1), v2=norm(1,z,0);
            if(z<=u && z<=v2) {
                roots[value[z]].push_back(z);
                mass+=1+(z!=u)+(v2!=z && v2!=u);
            }
        }
        check(mass==Q-2,"triple representatives");
        std::iota(cols.begin(),cols.end(),0);
        std::stable_sort(cols.begin(),cols.end(),[&](int a,int b){return freq[a]<freq[b];});
        order.resize(n);
        for(int i=0;i<n;i++) order[cols[i]]=i;
    }
    // High half holds sorted colors and fourth moment. Low half gives
    // the extension label, root index, and sorting network in that order.
    using Keys = std::vector<Word>;
    Keys make_keys(int t){
        Keys keys;
        const auto &R=roots[t];
        check(R.size()<=1024,"payload root");
        for(int i=0;i<int(R.size());i++){
            int a=R[i],rank=order[t];
            Int u=scale[a-1],v=scale[a];
            int f=chi[a-1]<0,h=chi[a]<0;
            for(int z=2;z<Q;z++) if(z!=a && order[value[z]]>=rank) {
                int x=value[(u*(z-1)+f)%Q];
                if(order[x]<rank)continue;
                int y=value[(v*z+h)%Q];
                if(order[y]<rank)continue;
                Triple c{x,y,value[z]};
                int s=code(c), g=quartic(a,z)-Q%8+832;
                check(g>=0 && g<2048 && g%8==0,"quartic width");
                Word k=(Word(g/8)<<24)|(c[2]<<16)|(c[1]<<8)|c[0];
                keys.push_back((k<<32)|(s<<27)|(i<<17)|z);
            }
        }
        fitted+=keys.size();
        std::sort(keys.begin(),keys.end());
        return keys;
    }
static int idx(Word key){return (key>>17)&1023;}
    static int label(Word key){return key&131071;}
    static int sorting(Word key){return (key>>27)&7;}
    static int eqmask(Word key) {
        Word k=key>>32;
        return ((k&255)==((k>>8)&255))+2*(((k>>8)&255)==((k>>16)&255));
    }
    // For equal root indices both directions and matches of a record to itself
    // matter. The order of the three old positions is still unknown.
    template<class Callback>
    void joins(const Keys &keys, int n, int low, int high, Callback emit) const {
        for(std::size_t i=0,j;i<keys.size();i=j) {
            j=i+1;
            while(j<keys.size() && (keys[j]>>32)==(keys[i]>>32)) ++j;
            int e=eqmask(keys[i]);
            for(std::size_t k=i;k<j;k++) {
                Word x=keys[k];
                int a=idx(x);
                if(a<low || a>=high)continue;
                for(std::size_t l=i;l<j;l++) {
                    Word y=keys[l];
                    int b=idx(y);
                    if(b<a) continue;
                    int mask=allowed[sorting(x)][sorting(y)][e];
                    while(mask) {
                        int p=__builtin_ctz(unsigned(mask));
                        mask&=mask-1;
                        if(a!=b || p!=0) emit((a*n+b)*6+p,Move{label(x),label(y)});
                    }
                }
            }
        }
    }
    bool compatible(Move r,Move s,int len) const {
        if(r.x==s.x || r.y==s.y)return false;
        for(int i=0;i<len;i++) {
            Move a=panel[i];
            if(triple(a.x,r.x,s.x)!=triple(a.y,r.y,s.y)) return false;
        }
        for(int i=0;i<len;i++)for(int j=0;j<i;j++){
            Move a=panel[i],b=panel[j];
            if(G(a.x,b.x,r.x,s.x)!=G(a.y,b.y,r.y,s.y))return false;
        }
        return true;
    }
    bool histogram() const {
        std::array<int,128> freq{};
        for(int j=0;j<Q;++j){
            int x=0,y=0;
            for(auto m:panel){
                x=x*2+(chi[(Q+j-m.x)%Q]>0);
                y=y*2+(chi[(Q+j-m.y)%Q]>0);
            }
            ++freq[x];--freq[y];
        }
        return std::all_of(freq.begin(),freq.end(),[](int f){return !f;});
    }
    void extend(const Move* moves,int n,int len){
        std::vector<Move> next;
        // This list already passed all checks involving at most one new label.
        for(int i=0;i+1<n;++i) {
            panel[len]=moves[i];
            next.clear();
            for(int j=i+1;j<n;++j) {
                if(!compatible(moves[i],moves[j],len))continue;
                if(len==3) ++fifth;
                if(len==4) ++sixth;
                if(len==5){
                    panel[6]=moves[j];
                    ++seventh;
                    if(histogram()){
                        if(++full<=4){
                            std::cout<<"seven "<<Q;
                            for(auto t:panel)std::cout<<" "<<t.x;
                            std::cout<<" ->";
                            for(auto t:panel)std::cout<<" "<<t.y;
                            std::cout<<std::endl;
                        }
                    }
                } else next.push_back(moves[j]);
            }
            if(next.size()>=2)extend(next.data(),int(next.size()),len+1);
        }
    }
void bucket(int t) {
        const auto &R=roots[t];
        int n=int(R.size());
        if(!n)return;
        auto keys=make_keys(t);
        std::vector<int> count(n*n*6);
        joins(keys,n,0,n,[&](int i, Move){++count[i];});
        Word pairs=0;
        for(int a=0;a<n;++a) for(int b=a;b<n;++b) for(int p=0;p<6;++p) {
            int &c=count[(a*n+b)*6+p];
            Triple B{0,1,R[b]};
            int x=B[perm[p][0]],y=B[perm[p][1]],z=B[perm[p][2]];
            if(chi[(Q+y-x)%Q]>0 && norm(x,y,z)==R[a]) c=0;
            matched+=c;
            pairs+=Word(c)*(c-1)/2;
        }
        trials+=pairs;
        for(int low=0, high;low<n;low=high){
            int len=0;
            for(high=low;high<n;high++){
                int row=std::accumulate(count.begin()+high*n*6,count.begin()+(high+1)*n*6,0);
                if(high!=low && len+row>60000000)break;
                len+=row;
            }
            std::vector<Move> moves(len);
            std::vector<int> start(count.size()+1);
            for(int i=low*n*6;i<high*n*6;i++)start[i+1]=start[i]+count[i];
            check(start[high*n*6]==len,"allocation");
            auto cur=start;
            joins(keys,n,low,high,[&](int i,Move m){
                if(count[i]) moves[cur[i]++]=m;
            });
            for(int i=low*n*6;i<high*n*6;i++) {
                check(cur[i]==start[i+1],"joined keys");
                if(count[i]<2) continue;
                Triple A{0,1,R[i/6/n]},B{0,1,R[i/6%n]};
                auto p=perm[i%6];
                for(int j=0;j<3;j++) panel[j]={A[j],B[p[j]]};
                extend(moves.data()+start[i],count[i],3);
            }
        }
        std::cout<<"bucket "<<Q<<" "<<base+t<<" "<<n<<" "<<keys.size()<<" "<<pairs<<" "<<trials<<" "<<fifth<<" "<<sixth<<" "<<seventh<<" "<<full<<std::endl;
    }
    void run(int lo,int hi){
        prepare();
        for(int t=0;t<int(roots.size());t++) if(lo<=t+base && t+base<hi) bucket(t);
        std::cout<<"core "<<Q<<" interval "<<lo<<" "<<hi<<" keys "<<fitted<<" fourth "<<matched
                 <<" pairs "<<trials<<" fifth "<<fifth<<" sixth "<<sixth<<" seventh "<<seventh
                 <<" full "<<full<<std::endl;
    }
};
int main(int argc,char**argv){
    if(argc==1) {
        Search<31>().run(0,31);
        Search<127>().run(0,127);
        Search<8191>().run(0,8191);
        return 0;
    }
    if(argc==2 && std::string(argv[1])=="131071") Search<131071>().run(0,131071);
    else if(argc==3) Search<131071>().run(std::stoi(argv[1]),std::stoi(argv[2]));
    else throw std::invalid_argument("use 131071 or an interval of counts");
}

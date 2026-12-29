// Exact widths and sums of squared list lengths in one orientation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;
using ll = long long;
using Key = array<int, 5>;
struct Panel {
    int w,wq,lo,qlo;
    vector<int> m, width, nonzero, used;
    vector<ll> energy;
    pair<ll,Key> local, widest, best;
    Panel(int W,int WQ,int L,int QL) : w(W), wq(WQ), lo(L), qlo(QL),
        m(w*w*wq),width(m.size()),energy(m.size()) {}
    void add(int k) {
        assert(k>=0 && k<int(m.size()));
        if (!m[k]) nonzero.push_back(k);
        ++m[k];
    }
    Key key(int t,int y,int k) const {
        return {t,y,k/wq/w+lo,k/wq%w+lo,wq==1?0:qlo+8*(k%wq)};
    }
    void row(int y,int a) {
        for (int k:nonzero) {
            ll f=m[k];
            if (!width[k]) used.push_back(k);
            width[k]+=f; energy[k]+=f*f; m[k]=0;
            if(f>=local.first) local=max(local,make_pair(f,key(a,y,k)));
        }
        nonzero.clear();
    }
    void block(int t,int y) {
        for(int k:used) {
            if(width[k]>=widest.first) widest=max(widest,make_pair((ll)width[k],key(t,y,k)));
            if(energy[k]>=best.first) best=max(best,make_pair(energy[k],key(t,y,k)));
            width[k]=0; energy[k]=0;
        }
        used.clear();
    }
    void report() const {
        auto emit=[](const char* title,const pair<ll,Key>&x) {
            cout<<title<<" "<<x.first<<" at";
            for(int v:x.second) cout<<" "<<v;
            cout<<"\n";
        };
        emit("max joint d (a,v)",local);
        emit("max width (t,v)",widest);
        emit("max K2 (t,v)",best);
    }
};
template<bool quartic> void check(int p) {
    if (p<=3 || p%4!=3 || p>131071) throw invalid_argument("prime size");
    for(int i=2;i*i<=p;i++) if (p%i==0) throw invalid_argument("composite");
    vector<int>s(p,-1),inv(p),T(p),S(p);
    s[0]=0;inv[1]=1;
    for(ll x=1;x<p;x++){
        s[x*x%p]=1;
        if(x>1)inv[x]=p-(ll)(p/x)*inv[p%x]%p;
    }
    for(int j=1;j<p;j++) if(s[j]==1 && s[j-1]==1) {
        for(int i=0;i<=j;i++) T[i]+=s[j-i]==1;
        for(int i=j+1;i<p;i++) T[i]+=s[j+p-i]==1;
    }
    int lo=*min_element(T.begin()+2,T.end()),hi=*max_element(T.begin()+2,T.end()),w=hi-lo+1;
    vector<vector<int>> roots(w);
    for(int i=2;i<p;i++) {
        roots[T[i]-lo].push_back(i);
        S[i]=8*T[i]-p+7-4*(s[i]<0&&s[i-1]>0);
    }
    int qlo=p%8-8*(int(2*sqrt(p))/8+3),wq=2*(int(2*sqrt(p))/8+4);
    Panel r(w,1,lo,0),h(quartic?w:1,quartic?wq:1,lo,qlo);
    ll total=0;
    for(int t=lo;t<=hi;t++) for(int y=lo;y<=hi;y++){
        for(int a:roots[t-lo]){
            int a0=inv[a],a1=inv[a-1];
            for(int z:roots[y-lo]) if(z!=a){
                int u=(ll)z*a0%p,v=(ll)(z-1)*a1%p;
                if(s[a]<0)u=p+1-u;
                if(s[a-1]<0)v=p+1-v;
                int k=(T[u]-lo)*w+T[v]-lo;
                ++total;
                r.add(k);
                if constexpr(quartic) {
                    int d=(z-a+p)%p, x=(ll)(p+1-a)*z%p*inv[d]%p;
                    int Q=-1+s[d]*S[x]+s[a]*s[z]-s[a-1]*s[z-1]+s[d]*(s[a]*s[a-1]-s[z]*s[z-1]);
                    assert((Q-qlo)%8==0 && Q>=qlo && (Q-qlo)/8<wq);
                    if(p<=127){
                        int q=0;auto g=[&](int x){return s[(x+p)%p]==1?1:-1;};
                        for(int j=0;j<p;j++)q+=g(j)*g(j-1)*g(j-a)*g(j-z);
                        assert(Q==q);
                    }
                    h.add(k*wq+(Q-qlo)/8);
                }
            }
            r.row(y,a);
            if constexpr(quartic) h.row(y,a);
        }
        r.block(t,y);
        if constexpr(quartic) h.block(t,y);
    }
    assert(total==(ll)(p-2)*(p-3));
    cout<<"p "<<p<<" total "<<total<<" first range "<<lo<<" "<<hi<<"\n";
    r.report();
    if constexpr(quartic) {cout<<"with quartic\n"; h.report();}
    cout<<flush;
}
int main(int argc,char**argv) {
    for(int i=1;i<argc;i++){
        int p=stoi(argv[i]);
        if (p < -131071) throw invalid_argument("size");
        if(p<0) check<false>(-p); else check<true>(p);
    }
}

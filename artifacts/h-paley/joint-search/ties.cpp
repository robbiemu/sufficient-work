// Full extension collisions for three and four fixed Paley anchors.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Int = std::int64_t;
using Labels = std::vector<int>;
using Key = std::array<int,5>;
void check(bool pass) {
    if (!pass) throw std::logic_error("census mismatch");
}

template<int Q>
struct Census {
    Labels sign, inv, scale, table;
    std::vector<Key> keys;
    std::vector<Int> records;
    Int triangles = 0;

    // The signed cubic with the three zero entries restored.
    int chi(int a,int b) const {return sign[a+Q-b];}
    int triple(int a,int b,int c) const {
        int d = (Q+b-a)%Q;
        return table[(Int(scale[d])*((Q+c-a)%Q) + (sign[d]<0))%Q];
    }
    int cubic(int a,int b,int c) const {
        int x=chi(a,b), y=chi(a,c), z=chi(b,c);
        return 8*triple(a,b,c) - Q + 6 + x*y - x*z + y*z;
    }
    // Signed core moment on d,a,b,c, with d=0 or 1 and a,b,c>=2.
    int quartic(int d,int a,int b,int c) const {
        int x=chi(a,b), y=chi(a,c), z=chi(b,c);
        int u=sign[a-d], v=sign[b-d], w=sign[c-d];
        int h=cubic(inv[a-d],inv[b-d],inv[c-d]);
        return -u*v*w*(h-1) - 1 - u*x*y + v*x*z - w*y*z;
    }
    int direct(int d,int a,int b,int c) const {
        int sum=0;
        for(int i=0;i<Q;++i) {
            int k=(chi(i,d)>0)+(chi(i,a)>0)+(chi(i,b)>0)+(chi(i,c)>0);
            sum += k%2 ? -1 : 1;
        }
        return sum;
    }
    static Int pack(int a,int b,int c) {return (Int(a)*Q+b)*Q+c;}

    void add(int a,int b,int c) {
        ++triangles;
        int s=quartic(0,a,b,c), t=quartic(1,a,b,c);
        if (Q<=463 || triangles%Q==1)
            check(s==direct(0,a,b,c) && t==direct(1,a,b,c));
        if (s!=t) return;
        Key h = {triple(a,b,c),triple(0,a,b),triple(0,a,c),triple(0,b,c),0};
        int f=Q-10+8*std::accumulate(h.begin(),h.begin()+4,0)-4*(Q-6)+s;
        check(f%16==0);
        h[4]=f/16;
        std::sort(h.begin()+1,h.begin()+4);
        check(keys.size()<32*Q);
        keys.push_back(h);
        records.push_back(pack(a,b,c));
        records.push_back(pack(a,c,b));
        records.push_back(pack(b,c,a));
    }

    void run() {
        static_assert(Q<=524287 && Q%4==3);
        keys.reserve(32*Q);
        records.reserve(96*Q);
        sign.assign(2*Q,-1); inv.resize(Q); scale.resize(Q); table.resize(Q);
        for(int i=1;i<Q;++i) sign[Int(i)*i%Q]=sign[Int(i)*i%Q+Q]=1;
        sign[0]=sign[Q]=0;
        inv[1]=1;
        for(int i=2;i<Q;++i) inv[i]=Q-Int(inv[Q%i])*(Q/i)%Q;
        for(int i=1;i<Q;++i) {
            check(Int(inv[i])*i%Q==1 && sign[Q-i]==-sign[i]);
            scale[i]=sign[i]>0 ? inv[i] : Q-inv[i];
        }
        Labels freq(Q), choices;
        Int edges=0, expected=0;
        // Sum shifted plus indicators just on the common-plus columns of 0,1.
        for(int j=2;j<Q;++j) if(sign[j]>0 && sign[j-1]>0)
            for(int i=2;i<Q;++i) table[i]+=chi(j,i)>0;
        for(int i=2;i<Q;++i) expected+=freq[table[i]]++;
        for(int a=2;a<Q;++a) {
            choices.clear();
            int r=scale[a],s=scale[a-1],u=(sign[a]<0),v=(sign[a-1]<0);
            for(int b=a+1;b<Q;++b)
                if(table[(Int(r)*b+u)%Q]==table[(Int(s)*(b-1)+v)%Q]) choices.push_back(b);
            edges+=choices.size();
            for(size_t i=0;i<choices.size();++i) {
                int b=choices[i];
                r=scale[b]; s=scale[b-1]; u=sign[b]<0; v=sign[b-1]<0;
                for(size_t j=i+1;j<choices.size();++j) {
                    int c=choices[j];
                    if(table[(Int(r)*c+u)%Q]==table[(Int(s)*(c-1)+v)%Q]) add(a,b,c);
                }
            }
        }
        check(edges==expected);
        std::sort(keys.begin(),keys.end());
        Int most=0;
        Key best={};
        for(size_t i=0,j;i<keys.size();i=j) {
            Key h=keys[i];
            j=i+1;
            while(j<keys.size() && keys[j]==h) ++j;
            int m=h[1]==h[3] ? 6 : h[1]==h[2] || h[2]==h[3] ? 2 : 1;
            Int count=Int(j-i)*m;
            if(count>most) {most=count; best=h;}
        }
        std::sort(records.begin(),records.end());
        Int repeated=0, four=0, full=0;
        auto seen=[&](int a,int b,int c){
            return std::binary_search(records.begin(),records.end(),pack(a,b,c));
        };
        for(size_t i=0,j;i<records.size();i=j) {
            int a=records[i]/Q/Q, b=records[i]/Q%Q;
            j=i+1;
            while(j<records.size() && records[j]/Q==records[i]/Q) ++j;
            repeated+=Int(j-i)*(j-i-1);
            // Four tied triangles must contain the two through the lowest pair.
            for(size_t u=i;u<j;++u) {
                int c=records[u]%Q;
                if(c<b) continue;
                for(size_t v=u+1;v<j;++v) {
                    int d=records[v]%Q;
                    if(!seen(a,c,d)||!seen(b,c,d)) continue;
                    ++four;
                    int delta=0;
                    for(int x=0;x<Q;++x) if(chi(x,a)>0 && chi(x,b)>0 && chi(x,c)>0 && chi(x,d)>0)
                        delta+=(chi(x,0)>0)-(chi(x,1)>0);
                    full+=(delta==0);
                    std::cout<<"four "<<Q<<" "<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<delta<<"\n";
                }
            }
        }
        std::cout<<"q "<<Q<<" L "<<*std::max_element(freq.begin(),freq.end())<<" E "<<edges
                 <<" C3 "<<triangles<<" F3 "<<keys.size()<<" D "<<repeated<<" W4 "<<four
                 <<" F4 "<<full<<" B3 "<<most<<" key";
        for(int x:best) std::cout<<" "<<x;
        std::cout<<std::endl;
    }
};

int main(int argc,char**argv){
    const std::string mode = argc==1 ? "small" : argv[1];
    if(argc>2) throw std::invalid_argument("one optional argument");
    if(mode=="controls" || mode=="131063") {
        Census<47>().run();
        Census<191>().run();
        Census<463>().run();
        Census<2039>().run();
        Census<4091>().run();
        Census<8179>().run();
        if(mode=="131063") Census<131063>().run();
        return 0;
    }
    if(mode!="small" && mode!="131071" && mode!="524287")
        throw std::invalid_argument("unknown census");
    Census<31>().run();
    Census<127>().run();
    Census<8191>().run();
    if(mode!="small") Census<131071>().run();
    if(mode=="524287") Census<524287>().run();
}

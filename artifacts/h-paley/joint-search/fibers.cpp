// Direct three-anchor census. Refine only repeated triple profiles by G.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using Labels = std::vector<int>;

void check(bool test, const char* message){
    if(!test) throw std::logic_error(message);
}

struct Field {
    int q, base, width;
    Labels chi, scale, inv, I, S;
    std::vector<Labels> levels;
    explicit Field(int p): q(p), chi(q,-1),scale(q),inv(q),I(q),S(q) {
        chi[0]=0;
        int size=(q+63)/64;
        std::vector<U> mask(2*size+1), common(size);
        for(int j=1;j<q;++j) chi[U(j)*j%q]=1;
        for(int j=0;j<2*q;j++) if(chi[j%q]>0) mask[j/64]|=U(1)<<(j%64);
        for(int j=2;j<q;j++) if(chi[j]>0 && chi[j-1]>0) common[j/64]|=U(1)<<(j%64);
        inv[1]=scale[1]=1;
        for(int z=2;z<q;z++) {
            inv[z]=q-U(q/z)*inv[q%z]%q;
            check(U(z)*inv[z]%q==1 && chi[z]==-chi[q-z],"prime field");
            scale[z]=chi[z]==1 ? inv[z] : q-inv[z];
            int t=(q-z)/64, b=(q-z)%64;
            for(int i=0;i<size;i++){
                U row=mask[i+t]>>b;
                if(b) row|=mask[i+t+1]<<(64-b);
                I[z]+=__builtin_popcountll(row & common[i]);
            }
            S[z]=8*I[z]-q+7-4*(chi[z]<0 && chi[z-1]>0);
        }
        base=*std::min_element(I.begin()+2,I.end());
        width=1+*std::max_element(I.begin()+2,I.end())-base;
        levels.resize(width);
        for(int z=2;z<q;z++) levels[I[z]-base].push_back(z);
    }
    int normalize(int a,int b,int z) const {
        int d=(q+b-a)%q;
        return (U(scale[d])*((q+z-a)%q)+(chi[d]<0))%q;
    }
    int fourth(int a,int z) const {
        int d=(q+z-a)%q;
        int x=U(1+q-a)*z%q*inv[d]%q;
        return -1+chi[d]*S[x]+chi[a]*chi[z]-chi[a-1]*chi[z-1]
               +chi[d]*(chi[a]*chi[a-1]-chi[z]*chi[z-1]);
    }
    void balanced() const {
        const int t=(q-7)/8;
        Labels C;
        for(int a=2;a<q;++a)if(I[a]==t)C.push_back(a);
        std::cout<<"central "<<q<<" "<<C.size();
        for(int a:C)for(int z:C)if(a<z && I[normalize(0,a,z)]==t
                && I[normalize(1,a,z)]==t && fourth(a,z)==-1)
            std::cout<<" "<<a<<" "<<z;
        std::cout<<"\n";
    }
    // A stabilizer permutes fibers within an existing representative.
    void emit(int a,const Labels &fiber) const {
        Labels seen, out;
        for(auto [u,v,w] : {std::array<int,3>{0,1,a},{0,a,1},{1,a,0}}) {
            int c=normalize(u,v,w);
            if(std::find(seen.begin(),seen.end(),c)!=seen.end())continue;
            seen.push_back(c);
            out.clear();
            for(int x:fiber)out.push_back(normalize(u,v,x));
            std::sort(out.begin(),out.end());
            std::cout<<"fiber "<<q<<" "<<c;
            for(int x:out)std::cout<<" "<<x;
            std::cout<<"\n";
        }
    }
template<int Fixed=0>
    void run(int minimum) const {
        const int p=Fixed ? Fixed : q;
        check(p==q,"field");
        std::vector<std::uint16_t> table(q);
        check(width<=512,"profile range");
        for(int z=2;z<q;z++)table[z]=I[z]-base;
        Labels head(width*width),next(q),used(q),multi(q),group,subset;
        U pairs=0,triples=0,fours=0, mass=0, triplePairs=0;
        int largest=1;
        for(int a=2;a<q;a++){
            int b=normalize(0,a,1),c=normalize(1,a,0);
            if(a>b || a>c)continue;
            int weight=1+(b!=a)+(c!=a && c!=b);
            mass+=weight;
            U s=scale[a],t=scale[a-1];
            int i=chi[a]<0, j=chi[a-1]<0;
            for(const auto &list:levels) {
                int n=0,m=0;
                for(int z:list)if(z!=a) {
                    int u=table[(s*z+i)%p], v=table[(t*(z-1)+j)%p];
                    int k=u*width+v, prior=head[k];
                    if(!prior)used[n++]=k;
                    else if(!next[prior])multi[m++]=k;
                    next[z]=prior;
                    head[k]=z;
                }
                for(int l=0;l<m;l++){
                    group.clear();
                    for(int z=head[multi[l]];z;z=next[z]) group.push_back(z);
                    U count=group.size();
                    triplePairs+=count*(count-1)/2*weight;
                    while(!group.empty()){
                        int z=group.back();
                        group.pop_back();
                        int g=fourth(a,z);
                        subset.assign(1,z);
                        for(std::size_t h=0;h<group.size();){
                            int y=group[h];
                            if(fourth(a,y)==g) {
                                subset.push_back(y);
                                group[h]=group.back();
                                group.pop_back();
                            }else ++h;
                        }
                        U r=subset.size();
                        largest=std::max(largest,int(r));
                        if(r>=2)pairs+=weight*r*(r-1)/2;
                        if(r>=3)triples+=weight*r*(r-1)*(r-2)/6;
                        if(r>=4)fours+=weight*r*(r-1)*(r-2)*(r-3)/24;
                        if(int(r)>=minimum)emit(a,subset);
                    }
                }
                for(int l=0;l<n;l++)head[used[l]]=0;
            }
        }
        check(mass==U(q-2),"normalization count");
        std::cout<<"summary "<<q<<" "<<triplePairs<<" "<<pairs<<" "<<triples<<" "<<fours<<" "<<largest<<std::endl;
    }
};

int main(int argc,char**argv){
    if(argc<2) throw std::invalid_argument("supply primes, --sweep lo hi or --central lo hi");
    bool central=std::string(argv[1])=="--central";
    bool sweep=central || std::string(argv[1])=="--sweep";
    if(sweep && argc!=4)throw std::invalid_argument("sweep range");
    int first=sweep ? std::stoi(argv[2]) : 1, end=sweep ? std::stoi(argv[3]) : argc;
    if(sweep)check(7<=first && first<end && end<=524288,"range");
    for(int x=first;x<end;++x){
        int p=sweep ? x : std::stoi(argv[x]);
        if(sweep && p%4!=3)continue;
        if(central && p%16!=15)continue;
        check(p>=7 && p<=524287 && p%4==3,"prime size");
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;
        if(sweep && !prime)continue;
        check(prime,"composite");
        Field f(p);
        if(central)f.balanced();
        else if(p==524287)f.run<524287>(3);
        else if(p==131071)f.run<131071>(3);
        else f.run(sweep ? 4 : 3);
    }
}

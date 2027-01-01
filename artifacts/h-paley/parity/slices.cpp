// Restricted tests of exact, unsigned histories.
#include "panel.hpp"

struct Slice : Field {
    using Field::Field;

    // Select row pairs a,z with matching or reflected common-positive counts I.
    void endpoints(int minimum, std::string mode) const {
        bool nearest = mode=="nearest";
        bool opposite = mode=="opposite";
        check(mode=="twin" || nearest || opposite, "unknown slice");
        std::vector<std::uint16_t> table(q);
        for(int z=2;z<q;z++) table[z]=I[z]-base;
        Labels head(width*width),next(q),used(q),multi(q),group,subset;
        U scanned=0, pairs=0,triples=0,fours=0;
        int largest=0;
        for(int r=0;r<width;r++){
            if(nearest && std::abs(8*(r+base)+7-q)>4)continue;
            int other = opposite ? (q-7)/4-2*base-r : r;
            if(other<0 || other>=width)continue;
            for(int a:levels[r]){
                U s=scale[a],t=scale[a-1];
                int i=chi[a]<0, j=chi[a-1]<0;
                int n=0,m=0;
                for(int z:levels[other])if(z!=a){
                    int u=table[(s*z+i)%q];
                    int v=table[(t*(z-1)+j)%q];
                    int k=u*width+v, prior=head[k];
                    if(!prior)used[n++]=k;
                    else if(!next[prior])multi[m++]=k;
                    next[z]=prior;
                    head[k]=z;
                }
                scanned+=levels[other].size()-(other==r);
                if(n>0) largest=std::max(1,largest);
                for(int l=0;l<m;l++){
                    group.clear();
                    for(int z=head[multi[l]];z;z=next[z]) group.push_back(z);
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
                        U count=subset.size();
                        largest=std::max(largest,int(count));
                        if(count>=2)pairs+=count*(count-1)/2;
                        if(count>=3)triples+=count*(count-1)*(count-2)/6;
                        if(count>=4)fours+=count*(count-1)*(count-2)*(count-3)/24;
                        if(int(count)>=minimum){
                            std::sort(subset.begin(),subset.end());
                            std::cout<<"fiber "<<q<<" "<<a;
                            for(int y:subset)std::cout<<" "<<y;
                            std::cout<<"\n";
                        }
                    }
                }
                for(int l=0;l<n;l++)head[used[l]]=0;
            }
        }
        std::cout<<"summary "<<q<<" "<<scanned<<" "<<pairs<<" "<<triples<<" "<<fours<<" "<<largest<<std::endl;
    }

    // Hold a fixed, and vary z such that T(01a), T(0az), T(1az)
    // all have one absolute restored value, or all lie close to zero.
    void triples(int minimum, const std::string &mode) const {
        const bool any = mode=="three";
        const int limit = 8;
        check(any || mode=="near","mode");
        std::vector<int> magnitude(q,q+100);
        for(int i=2;i<q;i++) magnitude[i]=std::abs(8*I[i]+7-q);
        U scanned=0,matched=0,pairs=0,triples=0,fours=0;
        int largest=0;
        std::vector<std::array<int,5>> choices;
        for(int r=0;r<width;r++) {
            int goal=std::abs(8*(r+base)+7-q);
            if(!any && goal>limit)continue;
            Labels candidates;
            for(int h=0;h<width;h++){
                int m=std::abs(8*(h+base)+7-q);
                if(any ? m==goal : m<=limit)
                    candidates.insert(candidates.end(),levels[h].begin(),levels[h].end());
            }
            for(int a:levels[r]) {
                choices.clear();
                // u=normalize(0,a,z), v=normalize(1,a,z);
                // z = b*u+d and v=s*u+t modulo q.
                U b=chi[a]>0 ? a : q-a, d=chi[a]>0 ? 0 : a;
                U s=U(scale[a-1])*b%q;
                U t=(U(scale[a-1])*(q+d-1)+(chi[a-1]<0))%q;
                scanned+=candidates.size();
                for(int u:candidates) {
                    int v=(s*u+t)%q;
                    if(any ? magnitude[v]!=goal : magnitude[v]>limit)continue;
                    int z=(b*u+d)%q;
                    check(z>1 && z!=a && normalize(0,a,z)==u && normalize(1,a,z)==v,"anchor transport");
                    choices.push_back({I[z],I[u],I[v],fourth(a,z),z});
                }
                matched+=choices.size();
                std::sort(choices.begin(),choices.end());
                for(std::size_t i=0;i<choices.size();) {
                    std::size_t j=i+1;
                    while(j<choices.size() && std::equal(choices[i].begin(),choices[i].begin()+4,
                                                        choices[j].begin()))++j;
                    U n=j-i;
                    largest=std::max(largest,int(n));
                    if(n>=2)pairs+=n*(n-1)/2;
                    if(n>=3)triples+=n*(n-1)*(n-2)/6;
                    if(n>=4)fours+=n*(n-1)*(n-2)*(n-3)/24;
                    if(int(n)>=minimum){
                        std::cout<<"fiber "<<q<<" "<<a;
                        for(auto k=i;k<j;k++)std::cout<<" "<<choices[k][4];
                        std::cout<<"\n";
                    }
                    i=j;
                }
            }
        }
        std::cout<<"summary "<<q<<" "<<scanned<<" "<<pairs<<" "<<triples<<" "<<fours<<" "<<largest<<" "<<matched<<std::endl;
    }
};
int main(int argc,char**argv){
    if(argc!=5) throw std::invalid_argument("supply twin/opposite/nearest/three/near minimum lo hi");
    int minimum=std::stoi(argv[2]), first=std::stoi(argv[3]), end=std::stoi(argv[4]);
    check(minimum>=2 && 7<=first && first<end && end<=524288,"range");
    for(int p=first;p<end;++p){
        if(p%4!=3)continue;
        bool prime=true;
        for(int i=2;i*i<=p;i++)if(p%i==0)prime=false;
        if(!prime)continue;
        Slice f(p);
        std::string mode=argv[1];
        if(mode=="near" || mode=="three") f.triples(minimum,mode);
        else f.endpoints(minimum,mode);
    }
}

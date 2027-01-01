// Shared Paley tables. Compute one cubic sum per anharmonic orbit.
// The definitions of I, normalize, and fourth match ../joint-search/fibers.cpp.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using Labels = std::vector<int>;

inline void check(bool test, const char* message){
    if(!test) throw std::logic_error(message);
}

struct Field {
    int q, base, width;
    Labels chi, scale, inv, I, S;
    std::vector<Labels> levels;
    explicit Field(int p): q(p), chi(q,-1),scale(q),inv(q),I(q,-1),S(q) {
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
        }
        for(int z=2;z<q;z++) {
            if(I[z]>=0) continue;
            I[z]=0;
            int t=(q-z)/64, b=(q-z)%64;
            for(int i=0;i<size;i++){
                U row=mask[i+t]>>b;
                if(b) row|=mask[i+t+1]<<(64-b);
                I[z]+=__builtin_popcountll(row & common[i]);
            }
            S[z]=8*I[z]-q+7-4*(chi[z]<0 && chi[z-1]>0);
            // S(1-z)=-S(z), S(1/z)=chi(z) S(z).
            auto save = [&](int a,int value) {
                int total = q-7+value+4*(chi[a]<0 && chi[a-1]>0);
                check(total>=0 && total%8==0,"twist");
                S[a]=value;
                I[a]=total/8;
            };
            for(int a:{z,q+1-z}){
                int val = a==z ? S[z] : -S[z];
                save(a,val);
                save(inv[a],chi[a]*val);
                save(q+1-inv[a],-chi[a]*val);
            }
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
};

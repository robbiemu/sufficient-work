// Exact longest-rank-edge tetrahedron test on one disclosed prefix only.
// Integer coefficients come from binary64 values scaled by one power of two per mode.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
using Word = std::uint64_t;
using Wide = __int128;
using Point = std::array<Word,4>;
struct Vertex {
    Point w;
    Word bits[2][64];
};
using Cell = std::array<const Vertex*,4>;
constexpr int depth_cap = 44;
constexpr Word unit = Word(1) << depth_cap;
constexpr int visit_cap = 262143;
int n, limit, visits, evaluations, largest = -1, peak, splits, bound;
Wide scores[2][64][4];
Point witness;
std::string tree;

int bits(Word b) {
    return __builtin_popcountll(b);
}

int examine(Vertex& v) {
    ++evaluations;
    for (int mode = 0; mode < 2; ++mode) {
        std::array<Wide,64> values;
        std::array<int,64> order;
        for (int i=0; i<n; ++i) {
            order[i]=i;
            values[i]=0;
            for (int j=0; j<4; ++j) values[i]+=scores[mode][i][j]*v.w[j];
        }
        std::sort(order.begin(),order.begin()+n,[&](int i,int j) {
            return values[i]==values[j] ? i<j : values[i]>values[j];
        });
        Word seen=0;
        for (int a=0; a<n; ++a) {
            int i=order[a];
            v.bits[mode][i]=seen & (~Word(0)<<i);
            seen|=Word(1)<<i;
        }
    }
    int count=0;
    for (int i=0; i<n; ++i) count+=bits(v.bits[0][i]^v.bits[1][i]);
    if (count>largest) {
        largest=count;
        witness=v.w;
    }
    return count;
}

int upper(const Cell& c) {
    int count=0;
    for (int i=0; i<n; ++i) {
        Word h1=c[0]->bits[0][i],h0=h1,f1=c[0]->bits[1][i],f0=f1;
        for (int k=1; k<4; ++k) {
            h1|=c[k]->bits[0][i];
            h0&=c[k]->bits[0][i];
            f1|=c[k]->bits[1][i];
            f0&=c[k]->bits[1][i];
        }
        count+=bits((h1 & ~f0) | (f1 & ~h0));
    }
    return count;
}

std::pair<int,int> choose(const Cell& c) {
    int best=-1;
    Wide length=0;
    std::pair<int,int> edge{0,1};
    for (int a=0; a<4; ++a) for (int b=a+1; b<4; ++b) {
        int distance=0;
        for (int m=0; m<2; ++m) for (int i=0; i<n; ++i)
            distance+=bits(c[a]->bits[m][i]^c[b]->bits[m][i]);
        Wide d=0;
        for (int j=0; j<4; ++j) {
            Wide x=Wide(c[a]->w[j])-Wide(c[b]->w[j]);
            d+=x*x;
        }
        if (distance>best || (distance==best && d>length)) {
            best=distance;
            length=d;
            edge={a,b};
        }
    }
    return edge;
}

std::string descend(Cell cell,int depth) {
    if (visits==visit_cap) return "cells";
    ++visits;
    peak=std::max(peak,depth);
    if (largest>limit) {
        tree+='x';
        return "violation";
    }
    int u=upper(cell);
    if (u<=limit) {
        tree+='.';
        bound=std::max(bound,u);
        return "pass";
    }
    if (depth==depth_cap) {
        tree+='?';
        return "depth";
    }
    ++splits;
    auto [i,j]=choose(cell);
    tree+='+';
    Vertex middle;
    for (int a=0; a<4; ++a) {
        Word x=cell[i]->w[a]+cell[j]->w[a];
        assert((x&1)==0);
        middle.w[a]=x/2;
    }
    examine(middle);
    auto saved=cell[i];
    cell[i]=&middle;
    auto first=descend(cell,depth+1);
    if (first!="pass") return first;
    cell[i]=saved;
    cell[j]=&middle;
    return descend(cell,depth+1);
}

Wide parse(const std::string& s) {
    bool neg=s.at(0)=='-';
    Wide x=0;
    assert(s.size()>unsigned(neg));
    for (size_t j=neg; j<s.size(); ++j) {
        assert(s[j]>='0' && s[j]<='9');
        x=x*10+(s[j]-'0');
        assert(x<(Wide(1)<<76));
    }
    return neg ? -x : x;
}

int main() {
    int q;
    if (!(std::cin>>n>>limit>>q)) return 1;
    assert(n>0 && n<=64 && q>=0 && q<=4 && limit>=0 && limit<=2016);
    for (int m=0; m<2; ++m) for (int i=0; i<n; ++i) for (auto& x:scores[m][i]) {
        std::string value;
        if (!(std::cin>>value)) return 2;
        x=parse(value);
    }
    Vertex input[4];
    Cell c;
    for (int a=0; a<4; ++a) {
        for (int j=0; j<4; ++j) input[a].w[j]=unit*(4-q+4*q*(a==j));
        examine(input[a]);
        c[a]=&input[a];
    }
    std::string answer=descend(c,0);
    assert(evaluations==4+splits && tree.size()==unsigned(visits));
    std::cout<<answer<<" "<<visits<<" "<<evaluations<<" "<<peak<<" "<<bound<<" "<<largest;
    for (auto x:witness) std::cout<<" "<<x;
    std::cout<<"\n"<<tree<<"\n";
}

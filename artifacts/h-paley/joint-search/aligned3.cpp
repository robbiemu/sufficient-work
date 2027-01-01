// Search triple-count matches with three fixed positions and two increasing moves.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Labels = std::vector<int>;
struct Move { int from, to; };

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
void search(Count triangles) {
    std::bitset<Q> square;
    for (int i=1; i<Q; ++i) square[Count(i)*i%Q] = true;
    auto both = square & ((square<<1) | (square>>(Q-1)));
    Labels scale(Q), offset(Q), raw(Q);
    for (int i=2; i<Q; ++i) raw[i] = (both & ((square<<i) | (square>>(Q-i)))).count();
    auto bounds = std::minmax_element(raw.begin()+2,raw.end());
    int width = 1 + *bounds.second - *bounds.first;
    check(width <= 256,"count range");
    std::vector<std::uint8_t> table(Q);
    std::vector<Labels> lists(width);
    for (int i=2; i<Q; ++i) {
        table[i] = raw[i] - *bounds.first;
        lists[table[i]].push_back(i);
    }
    scale[1] = 1;
    for (int i=2; i<Q; ++i) scale[i] = Q-Count(Q/i)*scale[Q%i]%Q;
    for (int i=1; i<Q; ++i) {
        check(Count(i)*scale[i]%Q == 1 && square[i] != square[Q-i], "orientation");
        if (!square[i]) {
            scale[i] = Q-scale[i];
            offset[i] = 1;
        }
    }
    auto image = [&](int i,int j,int z) {
        int d = (Q+j-i)%Q;
        return int((Count(scale[d])*((Q+z-i)%Q)+offset[d])%Q);
    };
    auto T = [&](int i,int j,int z) { return table[image(i,j,z)]; };
    auto compatible = [&](int r, Move p, Move t) {
        return T(r,p.from,t.from) == T(r,p.to,t.to);
    };
    Count normalized = 0, reps = 0, ties = 0, tests = 0, pairs = 0;
    Count fixed = 0, increasing = 0, decreasing = 0;
    Labels head(width*width), next(Q);
    std::vector<Move> moves;
    for (int a=2; a<Q; ++a) {
        int b = image(0,a,1), c = image(1,a,0);
        if (a>b || a>c) continue;
        int weight = 1 + (b!=a) + (c!=a && c!=b);
        normalized += weight;
        ++reps;
        moves.clear();
        for (const auto &list : lists) {
            auto key = [&](int z) { return T(0,a,z)*width + T(1,a,z); };
            for (int z : list) if (z != a) {
                int k = key(z);
                for (int x=head[k]; x; x=next[x]) moves.push_back({x,z});
                next[z] = head[k];
                head[k] = z;
            }
            for (int z : list) if (z != a) head[key(z)] = 0;
        }
        ties += weight*moves.size();
        tests += moves.size()*(moves.size()-1)/2;
        for (std::size_t i=0; i<moves.size(); ++i) {
            Move p = moves[i];
            Count s = scale[p.from], t = scale[p.to];
            int u = offset[p.from], v = offset[p.to];
            for (std::size_t j=i+1; j<moves.size(); ++j) {
                Move r = moves[j];
                if (table[(s*r.from+u)%Q] != table[(t*r.to+v)%Q]) continue;
                if (p.from==r.from || p.to==r.to) continue;
                if (!compatible(1,p,r) || !compatible(a,p,r)) continue;
                ++pairs;
                auto extend = [&](Move z) {
                    if (z.from==p.from || z.from==r.from || z.to==p.to || z.to==r.to) return;
                    for (int f : {0,1,a})
                        if (!compatible(f,p,z) || !compatible(f,r,z)) return;
                    if (T(p.from,r.from,z.from) != T(p.to,r.to,z.to)) return;
                    auto &n = z.from==z.to ? fixed : (z.from<z.to ? increasing : decreasing);
                    if (++n == 1)
                        std::cout << "six " << Q << " 0 1 " << a << " " << p.from << ' ' << r.from
                                  << ' ' << z.from << " -> " << p.to << ' ' << r.to << ' ' << z.to << '\n';
                };
                for (int z=2; z<Q; ++z) if (z!=a) extend({z,z});
                for (auto z : moves) {
                    extend(z);
                    extend({z.to,z.from});
                }
            }
        }
    }
    check(normalized == Q-2 && ties == 3*triangles, "census");
    std::cout << "core " << Q << " representatives " << reps << " ties " << ties
              << " tests " << tests << " pairs " << pairs << " fixed " << fixed
              << " increasing " << increasing << " decreasing " << decreasing << std::endl;
}

int main(int argc,char **argv) {
    search<31>(153);
    search<127>(2036);
    search<8191>(1447867);
    if (argc==1) return 0;
    if (argc!=2 || std::string(argv[1])!="131071") throw std::invalid_argument("optional size 131071");
    search<131071>(98318513);
}

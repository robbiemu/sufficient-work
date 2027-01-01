// Exact normalized three-anchor list census, one counter plane per first count.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Labels = std::vector<int>;

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
void census(Count triangles = 0) {
    static_assert(Q > 3 && Q % 4 == 3 && Q <= 524287);
    std::bitset<Q> square;
    for (int x=1; x<Q; ++x) square[Count(x)*x%Q] = true;
    auto row = [&](int r) { return (square << r) | (square >> (Q-r)); };
    auto both = square & row(1);
    Labels inverse(Q), shift(Q);
    inverse[1] = 1;
    for (int x=2; x<Q; ++x) inverse[x] = Q-Count(Q/x)*inverse[Q%x]%Q;
    for (int x=1; x<Q; ++x) {
        check(Count(x)*inverse[x]%Q == 1 && square[x] != square[Q-x], "field");
        if (!square[x]) {
            shift[x] = 1;
            inverse[x] = Q-inverse[x];
        }
    }
    auto image = [&](int d, int z) { return int((Count(inverse[d])*z+shift[d])%Q); };
    Labels raw(Q);
    std::vector<std::uint16_t> table(Q);
    for (int z=2; z<Q; ++z) raw[z] = (both & row(z)).count();
    auto bounds = std::minmax_element(raw.begin()+2, raw.end());
    int base = *bounds.first, width = *bounds.second + 1 - base;
    check(width <= 512, "count range");
    std::vector<Labels> lists(width);
    for (int z=2; z<Q; ++z) {
        table[z] = raw[z]-base;
        lists[table[z]].push_back(z);
    }
    int L = 0, at = 0;
    for (int t=0; t<width; ++t) if (int(lists[t].size()) > L) {
        L = int(lists[t].size());
        at = t;
    }
    std::cout << "core " << Q << " L " << L << " at " << base+at << std::endl;

    // ge[m] counts nonempty groups with at least m members across all a.
    std::vector<Count> ge(L+2);
    Labels maxima(L+1), counters(width*width), touched(L);
    int rho = 0, third = 0, reps = 0, most_at = 0;
    Count pairs = 0, most = 0;
    std::array<int,3> key{};
    for (int a=2; a<Q; ++a) {
        // All normalized images of this unordered triple.
        std::array<int,3> orbit{a, image(a,1), image(a-1,Q-1)};
        if (a > std::min(orbit[1],orbit[2])) continue;
        ++reps;
        std::sort(orbit.begin(),orbit.end());
        int weight = int(std::unique(orbit.begin(),orbit.end())-orbit.begin());
        int best = 0;
        Count ties = 0;
        auto s = Count(inverse[a]), t = Count(inverse[a-1]);
        int b = shift[a], c = shift[a-1];
        for (int i=0; i<width; ++i) {
            int n = 0;
            for (int z : lists[i]) if (z != a) {
                int u = table[(s*z+b)%Q], v = table[(t*(z-1)+c)%Q];
                int k = width*u+v;
                touched[n++] = k;
                int m = ++counters[k];
                ties += m-1;
                ge[m] += weight;
                if (m > best) {
                    best = m;
                    if (best > rho) {
                        rho = best;
                        third = a;
                        key = {i+base,u+base,v+base};
                    }
                }
            }
            for (int j=0; j<n; ++j) counters[touched[j]] = 0;
        }
        maxima[best] += weight;
        pairs += Count(weight)*ties;
        if (ties > most) { most = ties; most_at = a; }
        if (a == 2 || weight == 1)
            std::cout << "special " << a << " orbit " << weight << " max "
                      << best << " ties " << ties << '\n';
    }
    check(std::accumulate(maxima.begin(),maxima.end(),0) == Q-2, "orbit weights");
    check(std::accumulate(ge.begin(),ge.end(),Count(0)) == Count(Q-2)*(Q-3), "mass");
    check(pairs%3 == 0 && (!triangles || pairs == 3*triangles), "triangles");
    std::cout << "representatives " << reps << " maxima";
    for (int m=1; m<=rho; ++m) if (maxima[m]) std::cout << ' ' << m << ':' << maxima[m];
    std::cout << "\ngroups";
    for (int m=1; m<=rho; ++m) std::cout << ' ' << m << ':' << ge[m]-ge[m+1];
    std::cout << "\nties " << pairs << " most " << most << " at " << most_at
              << "\nrho " << rho << " third " << third << " vector "
              << key[0] << ' ' << key[1] << ' ' << key[2] << " labels";
    auto r = row(third), r1 = row(1);
    int hits = 0;
    for (int z : lists[key[0]-base]) if (z != third) {
        auto rz = row(z);
        if (int((square & r & rz).count()) == key[1] && int((r1 & r & rz).count()) == key[2]) {
            ++hits;
            std::cout << ' ' << z;
        }
    }
    std::cout << std::endl;
    check(hits == rho, "direct witness");
}

int main(int argc, char **argv) {
    census<31>(153);
    census<127>(2036);
    census<463>();
    census<8191>(1447867);
    if (argc == 1) return 0;
    if (argc != 2) throw std::invalid_argument("one optional size");
    std::string q(argv[1]);
    if (q == "131071") census<131071>(98318513);
    else if (q == "131063") census<131063>();
    else if (q == "524287") census<524287>(831801181);
    else throw std::invalid_argument("unknown size");
}

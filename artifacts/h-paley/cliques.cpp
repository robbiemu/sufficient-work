// Count all cliques for one possible transposition, without a quadratic graph.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <deque>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Labels = std::vector<int>;
using Counts = std::vector<Count>;

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
struct Census {
    using Mask = std::bitset<Q>;
    Mask square;
    std::vector<std::uint32_t> table;
    Labels scale, shift, chosen, witness;
    std::deque<Labels> pool;
    Counts counts;

    // For four aligned labels, standardize one of their six pairs to {0,1}.
    // Store the other anchors, then the images of the disputed endpoints.
    using Tie = std::array<int,4>;
    std::vector<Tie> ties;
    void save_four() {
        for (int a : chosen) for (int b : chosen) {
            int d = (Q+b-a)%Q;
            if (!square[d]) continue;
            auto z = [&](int x) { return int(Count((Q+x-a)%Q)*scale[d]%Q); };
            int low = Q, high = 0;
            for (int r : chosen) if (r != a && r != b) {
                low = std::min(low, z(r));
                high = std::max(high, z(r));
            }
            ties.push_back({low, high, std::min(z(0),z(1)), std::max(z(0),z(1))});
        }
    }

    void align_four() {
        std::sort(ties.begin(), ties.end());
        check(ties.size() == 6*855345 &&
              std::adjacent_find(ties.begin(), ties.end()) == ties.end(), "four-anchor ties");
        auto triple = [&](int x, int y, int z) {
            int d = (Q+y-x)%Q;
            return table[(Count(scale[d])*((Q+z-x)%Q)+shift[d])%Q];
        };
        int most = 0, pairs = 0, passed = 0;
        for (size_t i=0; i<ties.size(); ++i) {
            auto [a,b,x,y] = ties[i];
            int n = 1;
            for (size_t j=i+1; j<ties.size() && ties[j][0]==a && ties[j][1]==b; ++j) {
                ++n;
                ++pairs;
                auto [other_a,other_b,u,v] = ties[j];
                check(x!=u && x!=v && y!=u && y!=v, "ties share an endpoint");
                Tie fixed{0,1,a,b};
                bool ok = true;
                for (int r : fixed)
                    if (triple(r,x,u)!=triple(r,y,v) || triple(r,x,v)!=triple(r,y,u))
                        ok = false;
                passed += ok;
            }
            most = std::max(most,n);
        }
        check(most == 2 && pairs == 1542 && passed == 0, "four-anchor census");
        std::cout << "four anchors, max ties " << most << " pairs " << pairs
                  << " compatible " << passed << std::endl;
    }

    Mask row(int i) const {
        return (square << i) | (square >> (Q-i));
    }

    void visit(size_t k) {
        if (pool.size() <= k+1) pool.emplace_back();
        auto &choices = pool[k];
        if (counts.size() == k) {
            counts.push_back(0);
            witness = chosen;
        }
        ++counts[k];
        if constexpr (Q == 131071) if (k == 4) save_four();
        if (k == 5) {
            std::cout << "five " << Q;
            for (int v : chosen) std::cout << ' ' << v;
            std::cout << '\n';
        }
        auto &next = pool[k+1];
        for (size_t i=0; i<choices.size(); ++i) {
            int a = choices[i];
            auto s = Count(scale[a]), t = Count(scale[a-1]);
            int u = shift[a], v = shift[a-1];
            next.clear();
            for (size_t j=i+1; j<choices.size(); ++j) {
                int b = choices[j];
                if (table[(s*b+u)%Q] == table[(t*(b-1)+v)%Q]) next.push_back(b);
            }
            chosen.push_back(a);
            visit(k+1);
            chosen.pop_back();
        }
    }

    void run(const Counts &expected) {
        static_assert(Q <= 524287 && Q % 4 == 3);
        for (int i=1; i<Q; ++i) square[Count(i)*i%Q] = true;
        scale.resize(Q);
        shift.resize(Q);
        table.resize(Q);
        scale[1] = 1;
        for (int d=2; d<Q; ++d) scale[d] = Q-Count(Q/d)*scale[Q%d]%Q;
        for (int d=1; d<Q; ++d) {
            check(Count(d)*scale[d]%Q == 1 && square[d] != square[Q-d], "orientation");
            if (!square[d]) {
                shift[d] = 1;
                scale[d] = Q-scale[d];
            }
        }

        Mask both = square & row(1);
        check(both.count() == Q/4, "pair weight");
        Labels freq(Q);
        Count pairs = 0;
        for (int i=2; i<Q; ++i) {
            table[i] = (both & row(i)).count();
            pairs += freq[table[i]]++;
        }
        pool.emplace_back(Q-2);
        std::iota(pool[0].begin(), pool[0].end(), 2);
        std::cout << "core " << Q << " L " << *std::max_element(freq.begin(), freq.end())
                  << " edges " << pairs << std::endl;
        visit(0);
        check(pairs == counts.at(2), "edge double count");

        std::cout << "cliques";
        for (auto c : counts) std::cout << ' ' << c;
        std::cout << " 0\nwitness";
        for (int a : witness) {
            std::cout << ' ' << a;
            for (int b : witness) if (a < b) {
                Mask r = row(a) & row(b);
                check((r & square).count() == (r & row(1)).count(), "witness");
            }
        }
        std::cout << std::endl;
        check(counts == expected, "clique counts");
        if constexpr (Q == 131071) align_four();
    }
};

int main(int argc, char **argv) {
    Census<31>().run({1,29,138,153,35});
    Census<127>().run({1,125,1467,2036,327,5});
    Census<8191>().run({1,8189,840873,1447867,47344,34});
    if (argc == 1) return 0;
    if (argc != 2 || (std::string(argv[1]) != "131071" && std::string(argv[1]) != "524287")) {
        std::cerr << "usage: cliques [131071|524287]\n";
        return 1;
    }
    Census<131071>().run({1,131069,54913224,98318513,855345,36});
    if (std::string(argv[1]) == "524287")
        Census<524287>().run({1,524285,447743406,831801181,3813935,45});
}

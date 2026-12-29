// Enumerate competing Paley labels using only common-plus triple counts.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Counts = std::vector<Count>;

struct Pair {
    int x, y;
};

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
struct Search {
    std::array<int,Q> slope{}, flip{}, rank{}, value{};
    std::vector<Pair> panel, witness;
    Counts counts;
    Count tests = 0;
    bool emit = false;
    int root;

    // Normalize an ordered pair to (0,1) or (1,0) by a square-affine map.
    int index(int i, int j, int k) const {
        int d = (Q+j-i)%Q;
        return (slope[d]*(Q+k-i)+flip[d])%Q;
    }

    void prepare() {
        std::bitset<Q> square;
        for (int d=1; d<Q; ++d) square[d*d%Q] = true;
        auto common = square & ((square << 1) | (square >> (Q-1)));
        slope[1] = 1;
        for (int d=2; d<Q; ++d) slope[d] = Q-(Q/d)*slope[Q%d]%Q;
        for (int d=1; d<Q; ++d) {
            check(slope[d]*d%Q == 1 && square[d] != square[Q-d], "orientation");
            if (!square[d]) {
                slope[d] = Q-slope[d];
                flip[d] = 1;
            }
        }
        for (int z=2; z<Q; ++z) {
            // The other two possible choices of the unordered first pair.
            rank[z] = std::min({z, index(0,z,1), index(1,z,0)});
            value[z] = int((common & ((square << z) | (square >> (Q-z)))).count());
        }
        int base = *std::min_element(value.begin()+2, value.end());
        for (int z=2; z<Q; ++z) {
            value[z] -= base;
            check(value[z] < 64, "key width");
        }
    }

    // A triple of smaller rank on either side has to match by a square-affine
    // map in the given order. Its two normalized third labels are u and v.
    bool allowed(Pair p, Pair s, int u, int v) const {
        if (rank[u] >= root && rank[v] >= root) return true;
        return u == v && flip[(Q+s.x-p.x)%Q] == flip[(Q+s.y-p.y)%Q];
    }

    void record() {
        if (panel.size()-3 == counts.size()) {
            counts.push_back(0);
            witness = panel;
        }
        ++counts.at(panel.size()-3);
        if (emit && panel.size() == 7) {
            std::cout << "seven";
            for (auto [x,y] : panel) std::cout << ' ' << x << ' ' << y;
            std::cout << '\n';
        }
    }

    // Each choice already works separately. Only triples containing both
    // s and a later t are new. Test the one through (0,e) first.
    void visit(const std::vector<Pair> &choices) {
        std::vector<Pair> next;
        int e = panel[0].y;
        for (std::size_t i=0; i<choices.size(); ++i) {
            Pair s = choices[i];
            panel.push_back(s);
            record();
            next.clear();
            int a = slope[s.x], b = slope[s.y-e];
            int h = flip[s.x], l = flip[s.y-e];
            tests += choices.size()-i-1;
            for (std::size_t j=i+1; j<choices.size(); ++j) {
                Pair t = choices[j];
                int u = (a*t.x+h)%Q, v = (b*(t.y-e)+l)%Q;
                if (value[u] != value[v] || s.x == t.x || s.y == t.y) continue;
                if (!allowed(panel[0],s,u,v)) continue;
                bool ok = true;
                for (std::size_t k=1; k+1<panel.size(); ++k) {
                    Pair p = panel[k];
                    u = index(p.x,s.x,t.x);
                    v = index(p.y,s.y,t.y);
                    if (value[u] != value[v] || !allowed(p,s,u,v)) {
                        ok = false;
                        break;
                    }
                }
                if (ok) next.push_back(t);
            }
            if (!next.empty()) visit(next);
            panel.pop_back();
        }
    }

    struct Entry {
        int i, w, u, v;
    };

    // The labels b in a bucket share T(0,1,b). Index (b,w) by the three
    // remaining counts, retaining the normalized labels for the rank test.
    void bucket(const std::vector<int> &labels) {
        int n = int(labels.size());
        auto key = [&](int z, int u, int v) {
            return (64*value[z]+value[u])*64+value[v];
        };
        std::vector<std::vector<Entry>> table(64*64*64);
        for (int i=0; i<n; ++i) {
            int b = labels[i];
            for (int w=2; w<Q; ++w) if (w != b) {
                int u = index(0,b,w), v = index(1,b,w);
                table[key(w,u,v)].push_back({i,w,u,v});
            }
        }
        std::vector<std::vector<Pair>> choices(n);
        for (int a : labels) if (rank[a] == a) for (int e=0; e<=1; ++e) {
            root = a;
            panel = {{0,e},{1,1-e},{a,0}};
            auto start = [&](int b) { return rank[b] >= a && (e || b != a); };
            for (int z=2; z<Q; ++z) if (z != a) {
                int u = index(0,a,z), v = index(1,a,z);
                for (auto [i,w,h,l] : table[e ? key(z,v,u) : key(z,u,v)]) {
                    int b = labels[i];
                    if (!start(b)) continue;
                    Pair third{a,b};
                    if (allowed(panel[0],panel[1],z,w) &&
                        allowed(panel[0],third,u,e ? l : h) &&
                        allowed(panel[1],third,v,e ? h : l)) choices[i].push_back({z,w});
                }
            }
            for (int i=0; i<n; ++i) {
                int b = labels[i];
                if (!start(b)) continue;
                panel[2].y = b;
                record();
                visit(choices[i]);
                choices[i].clear();
            }
        }
    }

    void run(Counts expected, Count expected_tests, bool print_seven = false) {
        emit = print_seven;
        prepare();
        std::map<int,std::vector<int>> groups;
        for (int z=2; z<Q; ++z) groups[value[z]].push_back(z);
        for (const auto &g : groups) bucket(g.second);
        std::cout << "core " << Q << " triples";
        for (auto c : counts) std::cout << ' ' << c;
        std::cout << " 0 tests " << tests << "\nwitness";
        for (auto [x,y] : witness) std::cout << ' ' << x << '/' << y;
        std::cout << std::endl;
        check(counts == expected && tests == expected_tests, "triple census");
    }
};

int main(int argc, char **argv) {
    Search<31>().run({133,1622,1526,176,17}, 24669);
    Search<127>().run({1107,34597,10356,575,38}, 1264377);
    if (argc == 1) return 0;
    bool print_seven = argc == 3 && std::string(argv[2]) == "seven";
    if ((argc != 2 && !print_seven) || std::string(argv[1]) != "8191") {
        std::cerr << "usage: triples [8191 [seven]]\n";
        return 1;
    }
    Search<8191>().run({569167,153748611,2114822,48141,66}, 47433684107, print_seven);
}

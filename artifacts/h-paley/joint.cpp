// Full Paley pattern counts. Join four-row matches before extending the panels.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using Label = std::uint16_t;
using Count = std::uint64_t;
using Counts = std::vector<Count>;

struct Pair {
    Label x, y;
};

struct Extension {
    std::uint32_t key;
    Label index, extra;
};

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q>
struct Joint {
    using Mask = std::bitset<Q>;
    using Short = std::bitset<Q/4>;
    std::vector<Mask> row;
    std::vector<Short> both;
    std::array<int,Q> scale{}, shift{}, table{};
    std::vector<Pair> panel;
    Counts counts;
    std::vector<std::vector<Pair>> witness;
    bool emit = false;
    Count weight = 0;

    // The unordered pair u,x goes to 0,1 in its unique square orientation.
    int triple(int u, int x, int y) const {
        int d = (Q+x-u)%Q;
        return table[((Q+y-u)*scale[d]+shift[d])%Q];
    }

    void prepare() {
        Mask square;
        for (int i=1; i<Q; ++i) square[i*i%Q] = true;
        row.resize(Q);
        both.resize(Q);
        auto common = square & ((square << 1) | (square >> (Q-1)));
        check(common.count() == Q/4, "pair weight");
        for (int i=0; i<Q; ++i) {
            row[i] = (square << i) | (square >> (Q-i));
            shift[i] = !square[i];
            if (i) check(square[i] != square[Q-i], "orientation");
            int k = 0;
            for (int j=0; j<Q; ++j) if (common[j])
                both[i][k++] = row[i][j];
            table[i] = int(both[i].count());
        }
        scale[1] = 1;
        for (int i=2; i<Q; ++i) scale[i] = Q-(Q/i)*scale[Q%i]%Q;
        for (int i=1; i<Q; ++i) {
            check(scale[i]*i%Q == 1, "prime modulus");
            if (shift[i]) scale[i] = Q-scale[i];
        }
    }

    // Look for a pattern of unequal multiplicity, stopping at the first one.
    bool same(int n, const Mask &x, const Mask &y) const {
        if (!n) return x.count() == y.count();
        auto [i,j] = panel[n-1];
        return same(n-1, x & row[i], y & row[j]) &&
               same(n-1, x & ~row[i], y & ~row[j]);
    }

    void record() {
        if (counts.size() == panel.size()-3) {
            counts.push_back(0);
            witness.push_back(panel);
        }
        counts.at(panel.size()-3) += weight;
        if (emit && panel.size() == 6) {
            std::cout << "six";
            for (auto [x,y] : panel) std::cout << ' ' << x << ' ' << y;
            std::cout << '\n';
        }
    }

    void extend(const std::vector<Pair> &edges) {
        // Each edge already passed the complete histogram test on its own.
        std::vector<Pair> next;
        for (size_t i=0; i<edges.size(); ++i) {
            Pair p = edges[i];
            panel.push_back(p);
            record();
            next.clear();
            for (size_t j=i+1; j<edges.size(); ++j) {
                Pair r = edges[j];
                if (p.x == r.x || p.y == r.y) continue;
                bool ok = true;
                for (size_t k=0; k+1<panel.size(); ++k) {
                    auto [a,b] = panel[k];
                    if (triple(a,p.x,r.x) != triple(b,p.y,r.y)) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) continue;
                panel.push_back(r);
                if (same(int(panel.size()), ~Mask{}, ~Mask{})) next.push_back(r);
                panel.pop_back();
            }
            if (!next.empty()) extend(next);
            panel.pop_back();
        }
    }

    // The anchor labels a have one common T(0,1,a). Join extensions by
    // the other three triple counts and the all-positive fourfold count.
    void bucket(const std::vector<int> &anchors) {
        int m = int(anchors.size());
        std::vector<Extension> left, right;
        left.reserve(size_t(m)*(Q-3));
        right.reserve(size_t(m)*(Q-3));
        int minimum = *std::min_element(table.begin()+2, table.end());
        auto pack = [&](int t, int u, int v, int w) {
            check(t >= minimum && u >= minimum && v >= minimum &&
                  t-minimum < 64 && u-minimum < 64 && v-minimum < 64, "triple width");
            return std::uint32_t(((w*64+t-minimum)*64+u-minimum)*64+v-minimum);
        };
        for (int i=0; i<m; ++i) {
            int a = anchors[i];
            for (int z=2; z<Q; ++z) if (z != a) {
                int t = table[z], u = triple(0,a,z), v = triple(1,a,z);
                int w = int((both[a] & both[z]).count());
                left.push_back({pack(t,u,v,w), Label(i), Label(z)});
                right.push_back({pack(t,v,u,w), Label(i), Label(z)});
            }
        }
        auto order = [](Extension a, Extension b) { return a.key < b.key; };
        std::sort(left.begin(), left.end(), order);
        std::sort(right.begin(), right.end(), order);
        for (int flip=0; flip<=1; ++flip) {
            std::vector<std::vector<Pair>> by_pair(m*m);
            const auto &other = flip ? right : left;
            size_t j = 0;
            for (const auto &x : left) {
                while (j < other.size() && other[j].key < x.key) ++j;
                for (size_t k=j; k<other.size() && other[k].key == x.key; ++k) {
                    auto y = other[k];
                    if (x.index < y.index || (flip && x.index == y.index))
                        by_pair[x.index*m+y.index].push_back({x.extra, y.extra});
                }
            }
            for (int i=0; i<m; ++i) for (int k=i+1-flip; k<m; ++k) {
                panel = {{0, Label(flip)}, {1, Label(1-flip)},
                         {Label(anchors[i]), Label(anchors[k])}};
                weight = i == k ? 1 : 2;
                record();
                extend(by_pair[i*m+k]);
            }
        }
    }

    void run(Counts expected, bool print_six = false) {
        emit = print_six;
        prepare();
        std::map<int,std::vector<int>> groups;
        for (int i=2; i<Q; ++i) groups[table[i]].push_back(i);
        for (auto &g : groups) bucket(g.second);
        std::cout << "core " << Q << " joint";
        for (auto c : counts) std::cout << ' ' << c;
        std::cout << " 0\nwitness";
        for (auto [x,y] : witness.back()) std::cout << ' ' << x << '/' << y;
        std::cout << std::endl;
        check(counts == expected, "joint counts");
    }
};

int main(int argc, char **argv) {
    Joint<31>().run({581,16076,12012,796,86});
    Joint<127>().run({5993,297578,32319,416,64});
    if (argc == 1) return 0;
    bool print_six = argc == 3 && std::string(argv[2]) == "six";
    if ((argc != 2 && !print_six) || std::string(argv[1]) != "8191") {
        std::cerr << "usage: joint [8191 [six]]\n";
        return 1;
    }
    Joint<8191>().run({3371681,212355086,2805585,1152}, print_six);
}

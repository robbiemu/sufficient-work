// Exact list sizes and extension thresholds in three prime Paley cores.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

using Labels = std::vector<int>;
using Counts = std::vector<std::uint64_t>;
using Frequencies = std::map<int, int>;
using Later = std::map<int, std::array<int, 3>>;

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

struct Census {
    Counts counts;
    Labels witness;

    void add(const Labels &anchors) {
        if (anchors.size() == counts.size()) {
            counts.push_back(0);
            witness = anchors;
        }
        ++counts[anchors.size()];
    }

    void print(const char *name) const {
        std::cout << name;
        for (auto c : counts) std::cout << ' ' << c;
        std::cout << " witness";
        for (int i : witness) std::cout << ' ' << i;
        std::cout << '\n';
    }
};

template<int Q>
struct Search {
    using Mask = std::bitset<Q>;
    std::vector<Mask> row, higher;
    Mask x, y;
    Labels anchors, inv;
    Census triples, full;
    std::map<Labels, Labels> ties;

    // Change from a fixed confused pair to an anchor set containing {0,1}.
    // Save both endpoints of each tied pair. Its order does not matter.
    void record_ties() {
        for (int i : anchors) for (int j : anchors) {
            int d = (Q+j-i) % Q;
            if (!row[0][d]) continue;
            auto image = [&](int z) { return (Q+z-i)*inv[d] % Q; };
            Labels key;
            for (int a : anchors) key.push_back(image(a));
            std::sort(key.begin(), key.end());
            auto &endpoints = ties[key];
            endpoints.push_back(image(0));
            endpoints.push_back(image(1));
        }
    }

    Later later_lists() const {
        Later summary;
        for (const auto &[key, endpoints] : ties) {
            auto &[ambiguous, pairs, width] = summary[int(key.size())];
            ++ambiguous;
            pairs = std::max(pairs, int(endpoints.size()/2));
            for (int z : endpoints) {
                int degree = int(std::count(endpoints.begin(), endpoints.end(), z));
                width = std::max(width, degree+1);
            }
        }
        for (const auto &[k, stats] : summary)
            std::cout << "anchors " << k << " ambiguous " << stats[0] << " most pairs "
                      << stats[1] << " largest list " << stats[2] << '\n';
        return summary;
    }

    // Recursively partition the two disagreement halves by their anchor signs.
    bool balanced(const Mask &u, const Mask &v, int n) const {
        if (u.count() != v.count()) return false;
        if (n == 0) return true;
        const auto &r = row[anchors[n-1]];
        return balanced(u & r, v & r, n-1) && balanced(u & ~r, v & ~r, n-1);
    }

    void visit(const Labels &choices, bool compatible) {
        triples.add(anchors);
        if (compatible) full.add(anchors);
        if (anchors.size() >= 4) record_ties();
        Labels next;
        for (std::size_t i = 0; i < choices.size(); ++i) {
            int a = choices[i];
            next.clear();
            for (std::size_t j = i+1; j < choices.size(); ++j)
                if (higher[a][choices[j]]) next.push_back(choices[j]);
            anchors.push_back(a);
            visit(next, compatible && balanced(x, y, int(anchors.size())));
            anchors.pop_back();
        }
    }

    void run(int expected_l, const Frequencies &expected_maxima,
             const Counts &expected_triples, const Counts &expected_full,
             const Later &expected_later) {
        Mask square;
        for (int i = 1; i < Q; ++i) square[i*i % Q] = true;
        row.resize(Q);
        higher.resize(Q);
        for (int r = 0; r < Q; ++r) row[r] = (square << r) | (square >> (Q-r));
        x = row[0] & ~row[1];
        y = row[1] & ~row[0];

        // Normalize an unordered pair to {0,1}, reversing a nonsquare step.
        Labels table(Q);
        inv.resize(Q);
        inv[1] = 1;
        for (int d = 2; d < Q; ++d) inv[d] = Q - (Q/d)*inv[Q%d] % Q;
        for (int d = 1; d < Q; ++d)
            check(d*inv[d] % Q == 1 && square[d] != square[Q-d], "normalization");
        std::uint64_t edges = 0, triangles_marked = 0;
        Labels sizes(Q);
        for (int z = 2; z < Q; ++z) {
            table[z] = int((row[0] & row[1] & row[z]).count());
            edges += sizes[table[z]]++;
        }
        auto largest = std::max_element(sizes.begin(), sizes.end());
        auto bounds = std::minmax_element(table.begin()+2, table.end());
        int base = *bounds.first, width = *bounds.second - base + 1;
        check(width <= 64, "counter table size");
        auto value = [&](int step, int offset) {
            int z = inv[step]*offset % Q;
            return table[square[step] ? z : Q+1-z] - base;
        };

        // One counter per possible shifted count vector, reset for each a.
        Labels buckets(width*width*width);
        Frequencies maxima;
        int rho = 0, third = 0, key = 0;
        for (int a = 2; a < Q; ++a) {
            std::fill(buckets.begin(), buckets.end(), 0);
            int best = 0;
            for (int z = 2; z < Q; ++z) if (z != a) {
                int u = value(a, z), v = value(a-1, z-1);
                if (a < z && u == v) higher[a].set(z);
                int k = ((table[z]-base)*width + u)*width + v;
                triangles_marked += buckets[k];
                best = std::max(best, ++buckets[k]);
                if (best > rho) {
                    rho = best;
                    third = a;
                    key = k;
                }
            }
            ++maxima[best];
        }
        std::cout << "q " << Q << " L " << *largest << " at " << largest-sizes.begin() << " maxima";
        for (auto [m, n] : maxima) std::cout << ' ' << m << ':' << n;
        std::cout << "\nrho " << rho << " third " << third << " vector "
                  << key/width/width+base << ' ' << key/width%width+base << ' '
                  << key%width+base << " labels";
        int hits = 0;
        for (int z = 2; z < Q; ++z) if (z != third) {
            auto direct = [&](int i, int j) {
                return int((row[i] & row[j] & row[z]).count()) - base;
            };
            if ((direct(0,1)*width + direct(0,third))*width + direct(1,third) == key) {
                ++hits;
                std::cout << ' ' << z;
            }
        }
        std::cout << '\n';
        check(hits == rho, "list witness");

        Labels choices(Q-2);
        std::iota(choices.begin(), choices.end(), 2);
        visit(choices, true);
        triples.print("triples");
        full.print("full");
        check(later_lists() == expected_later, "later lists");
        check(edges == triples.counts.at(2), "pair double count");
        check(triangles_marked == 3*triples.counts.at(3), "triple double count");
        check(*largest == expected_l && maxima == expected_maxima, "list sizes");
        check(triples.counts == expected_triples && full.counts == expected_full, "cliques");
    }
};

int main() {
    Search<31>().run(13, {{3,17}, {4,9}, {5,3}}, {1,29,138,153,35},
                     {1,29,138,100,6}, {{4,{136,6,3}}});
    Search<127>().run(30, {{3,33}, {4,68}, {5,24}}, {1,125,1467,2036,327,5},
                      {1,125,1467,777}, {{4,{1752,5,2}}, {5,{50,1,2}}});
    Search<8191>().run(318, {{3,2385}, {4,5417}, {5,366}, {6,21}},
                       {1,8189,840873,1447867,47344,34}, {1,8189,840873,94433,6},
                       {{4,{282666,3,2}}, {5,{340,1,2}}});
}

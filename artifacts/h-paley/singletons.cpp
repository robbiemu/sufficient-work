// Exact singleton counts for dephased Paley cores at q = 31, 127.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

using Count = std::uint64_t;

constexpr Count choose(int n, int k) {
    Count c = 1;
    for (int i = 1; i <= k; ++i) c = (c * (n + 1 - i)) / i;
    return c;
}

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q, int K = 8>
struct Search {
    static_assert(Q <= 127 && K >= 4 && K <= 8);
    using Panel = std::array<int, K>;
    using Histogram = std::array<Count, Q+1>;
    using Codes = std::array<unsigned char, Q>;
    using Mask = std::bitset<Q>;

    Codes row[Q]{};
    int stabilizer[Q]{};
    unsigned char orbit[Q][Q][Q]{};
    Panel panel{}, witness{};
    int minimum = Q+1;
    Mask differences[choose(Q,2)];
    int distance = Q+1, left = 0, right = 0;
    Panel distance_witness{};
    bool distances, sample;
    Count leaves = 0, tested = 0;
    Histogram total{}, freq[choose(K,3)+1]{};

    Search(bool distances, bool sample) : distances(distances), sample(sample) {
        bool square[Q]{};
        for (int i = 1; i < Q; ++i) square[i*i % Q] = true;
        for (int i = 1; i < Q; ++i) check(square[i] != square[Q-i], "square cosets");
        for (int r = 0; r < Q; ++r)
            for (int j = 0; j < Q; ++j) row[r][j] = square[(Q+j-r) % Q];

        int d = 0;
        for (int i = 0; i < Q; ++i)
            for (int j = i+1; j < Q; ++j) {
                auto &mask = differences[d++];
                for (int c = 0; c < Q; ++c) mask[c] = row[i][c] != row[j][c];
                check(mask.count() == (Q+1)/2, "full row distance");
            }

        // Label sorted triples by the least t with {0,1,t} in their orbit.
        for (int t = 2; t < Q; ++t) {
            if (orbit[0][1][t]) continue;
            for (int a = 1; a < Q; ++a) if (square[a])
                for (int b = 0; b < Q; ++b) {
                    std::array<int,3> p = {b, (a+b)%Q, (a*t+b)%Q};
                    std::sort(p.begin(), p.end());
                    if (p == std::array<int,3>{0,1,t}) ++stabilizer[t];
                    auto &id = orbit[p[0]][p[1]][p[2]];
                    check(!id || id == t, "overlapping orbits");
                    id = t;
                }
        }
        for (int i = 0; i < Q; ++i)
            for (int j = i+1; j < Q; ++j)
                for (int k = j+1; k < Q; ++k) check(orbit[i][j][k], "missing orbit");
    }

    void measure(const Mask &singletons) {
        ++tested;
        int best = distance;
        for (const auto &diff : differences)
            best = std::min(best, int((diff & singletons).count()));
        if (best == distance) return;
        // Recover a witnessing pair only on an improvement.
        int h = 0;
        for (int i = 0; i < Q; ++i)
            for (int j = i+1; j < Q; ++j) {
                int d = (differences[h++] & singletons).count();
                if (d == best) {
                    distance = d;
                    left = i;
                    right = j;
                    distance_witness = panel;
                    return;
                }
            }
    }

    // Candidate rows are in increasing order. Every candidate extends the
    // current panel without introducing an orbit smaller than panel[2].
    // ties[r] counts triples completed by r in that first orbit.
    template<int N>
    void extend(const Codes &prefix, int multiplicity, const int *candidates,
                int size, const int *ties) {
        for (int i = 0; i <= size-(K-N); ++i) {
            int r = candidates[i];
            if (N == 3 && sample && r > 4) break;
            panel[N] = r;
            int m = multiplicity + ties[r];
            if constexpr (N+1 == K) {
                unsigned char count[1<<K]{};
                for (int j = 0; j < Q; ++j)
                    ++count[2*prefix[j]+row[r][j]];
                int s = std::count(count, count+(1<<K), 1);
                ++freq[m][s];
                ++leaves;
                // Any pair agrees on at most (Q-1)/2 singleton columns.
                if (distances && s - (Q-1)/2 < distance) {
                    Mask mask;
                    for (int j = 0; j < Q; ++j) mask[j] = count[2*prefix[j]+row[r][j]] == 1;
                    measure(mask);
                }
                if (s < minimum) {
                    minimum = s;
                    witness = panel;
                }
            } else {
                int next[Q], new_ties[Q], n = 0;
                for (int j = i+1; j < size; ++j) {
                    int u = candidates[j], hits = ties[u];
                    bool ok = true;
                    for (int k = 0; k < N; ++k) {
                        int t = orbit[panel[k]][r][u];
                        if (t < panel[2]) { ok = false; break; }
                        hits += (t == panel[2]);
                    }
                    if (ok) {
                        next[n++] = u;
                        new_ties[u] = hits;
                    }
                }
                if (n < K-N-1) continue;
                Codes codes;
                for (int j = 0; j < Q; ++j) codes[j] = 2*prefix[j]+row[r][j];
                extend<N+1>(codes, m, next, n, new_ties);
            }
        }
    }

    void run() {
        for (int t = 2; t < Q; ++t) if (stabilizer[t]) {
            if (sample && t > 2) break;
            panel = {0,1,t};
            Codes codes;
            for (int j = 0; j < Q; ++j) codes[j] = 4*row[0][j]+2*row[1][j]+row[t][j];
            int candidates[Q], ties[Q], n = 0;
            // Any smaller extra label u would give orbit[0][1][u] <= u < t.
            for (int u = t+1; u < Q; ++u) {
                int a = orbit[0][1][u], b = orbit[0][t][u], c = orbit[1][t][u];
                if (std::min({a,b,c}) >= t) {
                    candidates[n++] = u;
                    ties[u] = (a == t) + (b == t) + (c == t);
                }
            }
            extend<3>(codes, 1, candidates, n, ties);

            // Convert counts anchored at one triple to counts anchored at {0,1}.
            // The partial sample reports raw frequencies instead.
            for (Count m = 1; m <= choose(K,3); ++m)
                for (int s = 0; s <= Q; ++s) {
                    Count num = freq[m][s]*choose(K,2);
                    Count den = stabilizer[t]*m;
                    if (sample) total[s] += freq[m][s];
                    else {
                        check(num % den == 0, "nonintegral frequency");
                        total[s] += num/den;
                    }
                    freq[m][s] = 0;
                }
        }
        Count sum = 0;
        if (sample) std::cout << "sample only, raw frequencies\n";
        for (int s = 0; s <= Q; ++s) if (total[s]) {
            std::cout << s << " " << total[s] << '\n';
            sum += total[s];
        }
        Count expected = sample ? choose(Q-4,K-4)+choose(Q-5,K-4) : choose(Q-2,K-2);
        check(sum == expected, "wrong panel total");
        std::cout << "q " << Q << " k " << K << " total " << sum << " leaves " << leaves
                  << " minimum " << minimum << " rows";
        for (int r : witness) std::cout << " " << r;
        std::cout << '\n';
        if (distances) {
            std::cout << "distance " << distance << " pair " << left << " " << right
                      << " tested " << tested << " rows";
            for (int r : distance_witness) std::cout << " " << r;
            std::cout << '\n';
        }
    }
};

template<int Q, int K = 8>
void run(bool distances, bool sample = false) {
    static Search<Q,K> search(distances, sample);
    search.run();
}

int main(int argc, char **argv) {
    std::string q = argc >= 2 ? argv[1] : "";
    std::string mode = argc >= 3 ? argv[2] : "";
    bool valid = argc == 2 || (argc == 3 && (mode == "distance" || mode == "sample"));
    if (q == "31" && valid) run<31>(mode == "distance", mode == "sample");
    else if (q == "127" && valid) run<127>(mode == "distance", mode == "sample");
    else if (argc == 3 && q == "127" && mode == "seven") run<127,7>(true);
    else {
        std::cerr << "usage: singletons 31|127 [distance|sample] or singletons 127 seven\n";
        return 1;
    }
}

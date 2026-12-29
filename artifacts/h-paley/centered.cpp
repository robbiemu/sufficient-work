// Replay the singleton histogram by centered moments. Test only unseen pairs.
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
    for (int i = 1; i <= k; ++i) c = c * (n+1-i) / i;
    return c;
}

void check(bool ok, const char *why) {
    if (!ok) throw std::logic_error(why);
}

template<int Q, int K>
struct Replay {
    using Panel = std::array<int, K>;
    using Mask = std::bitset<Q>;
    using Codes = std::array<unsigned char, Q>;
    struct Pair { unsigned char x, y; };
    static constexpr int half = (Q-1)/2;
    static_assert((Q == 31 || Q == 127) && 6 <= K && K <= 8);

    Mask row[Q]{};
    Codes bit[K][Q]{};
    Pair last[Q][Q][3]{};
    Panel panel{};
    Count leaves[3]{}, freq[Q+1]{};
    int distance = Q;

    Replay() {
        for (int r = 0; r < Q; ++r)
            for (int i = 1; i < Q; ++i) {
                int c = (r+i*i)%Q;
                row[r].set(c);
                for (int p = 0; p < K; ++p) bit[p][r][c] = 1 << p;
            }
        for (int x = 0; x < Q; ++x)
            for (int y = x+1; y < Q; ++y) {
                check((row[x]^row[y]).count() == half+1, "full distance");
                // Index by the required prefix moments and final moment t-1.
                for (int t = 0; t < 3; ++t) {
                    int s = (2*Q-x-y)%Q, h = (2*Q*Q+t-1-x*x-y*y)%Q;
                    Pair &slot = last[s][h][t];
                    check(!slot.y, "nonunique ending");
                    slot = {static_cast<unsigned char>(x), static_cast<unsigned char>(y)};
                }
            }
    }

    int minimum(const Panel &rows, Mask columns, bool unseen) const {
        Mask restricted[Q];
        int n = 0;
        for (int r = 0; r < Q; ++r) {
            if (unseen && std::find(rows.begin(), rows.end(), r) != rows.end()) continue;
            restricted[n++] = row[r] & columns;
        }
        check(n == (unseen ? Q-K : Q), "row count");
        int best = Q;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < i; ++j)
                best = std::min(best, int((restricted[i]^restricted[j]).count()));
        return best;
    }

    void visit(int t) {
        ++leaves[t];
        Codes code{};
        for (int p = 0; p < K; ++p)
            for (int c = 0; c < Q; ++c) code[c] |= bit[p][panel[p]][c];

        // Two bitmaps mark patterns seen at least once and at least twice.
        constexpr int words = (1 << K)/64;
        Count seen[words]{}, repeated[words]{};
        for (int x : code) {
            Count b = Count(1) << (x%64);
            repeated[x/64] |= seen[x/64] & b;
            seen[x/64] |= b;
        }
        int s = 0;
        for (int i = 0; i < words; ++i)
            s += std::bitset<64>(seen[i]^repeated[i]).count();
        freq[s] += t == 1 ? 1 : half;
        if (distance == 0 || s-half >= distance) return;

        Mask columns;
        for (int c = 0; c < Q; ++c) {
            int x = code[c];
            columns[c] = !(repeated[x/64] & (Count(1) << (x%64)));
        }
        check(int(columns.count()) == s, "singleton mask");
        distance = std::min(distance, minimum(panel, columns, true));
    }

    void extend(int pos, int begin, int sum, int squares) {
        for (int r = begin; r <= Q-K+pos; ++r) {
            panel[pos] = r;
            int s = (sum+r)%Q, h = (squares+r*r)%Q;
            if (pos < K-3) extend(pos+1, r+1, s, h);
            else for (int t = 0; t < 3; ++t) {
                auto [x,y] = last[s][h][t];
                if (x <= r) continue; // also skips missing endings (0,0)
                panel[K-2] = x;
                panel[K-1] = y;
                visit(t);
            }
        }
    }

    // Direct witnesses use pairwise column comparisons instead of pattern codes.
    void witness(Panel rows, int i, int j, int singles, int d, int all, int stabilizer) const {
        Mask columns;
        columns.set();
        for (int a = 0; a < Q; ++a)
            for (int b = 0; b < a; ++b)
                if (std::all_of(rows.begin(), rows.end(),
                        [&](int r) { return row[r][a] == row[r][b]; })) {
                    columns.reset(a);
                    columns.reset(b);
                }
        check(int(columns.count()) == singles, "witness singleton count");
        check(i != j && std::find(rows.begin(), rows.end(), i) == rows.end()
                     && std::find(rows.begin(), rows.end(), j) == rows.end(), "unseen pair");
        Mask diff = (row[i]^row[j]) & columns;
        check(int(diff.count()) == d && minimum(rows, columns, true) == d, "unseen distance");
        check(minimum(rows, columns, false) == all, "all-pair distance");
        std::cerr << "pair " << i << ' ' << j << " differs on";
        for (int c = 0; c < Q; ++c) if (diff[c]) std::cerr << ' ' << c;
        std::cerr << '\n';
        if (!stabilizer) return;
        int fixes = 0;
        for (int a = 1; a < Q; ++a) if (row[0][a])
            for (int b = 0; b < Q; ++b) {
                Panel image{};
                for (int p = 0; p < K; ++p) image[p] = (a*rows[p]+b)%Q;
                std::sort(image.begin(), image.end());
                fixes += image == rows;
            }
        check(fixes == stabilizer, "stabilizer order");
    }

    void run() {
        extend(0, 0, 0, 0);
        Count total = 0;
        int least = Q;
        for (int s = 0; s <= Q; ++s) if (freq[s]) {
            least = std::min(least, s);
            total += Q*freq[s];
            Count num = freq[s]*choose(K,2);
            check(num % half == 0, "nonintegral frequency");
            freq[s] = num/half;
            std::cout << s << ' ' << freq[s] << '\n';
        }
        check(total == choose(Q,K), "panel count");
        std::cerr << "q " << Q << " k " << K << " leaves " << leaves[0] << ' '
                  << leaves[1] << ' ' << leaves[2] << " minimum " << least
                  << " unseen distance " << distance << '\n';
        if constexpr (Q == 31) {
            check(least == 25 && distance == 10, "order 32");
            witness({0,1,2,3,4,9,10,20}, 19,27, 25,10,10,0);
        } else if constexpr (K == 6) {
            check(least == 2 && distance == 0, "six rows");
            witness({0,1,2,18,30,120}, 3,4, 2,0,0,0);
        } else if constexpr (K == 7) {
            check(least == 15 && distance == 2, "seven rows");
            witness({0,1,2,12,22,24,105}, 4,9, 15,2,2,0);
        } else {
            check(least == 43 && distance == 12 && freq[43] == 4+4+28, "eight rows");
            witness({0,1,2,4,8,16,32,64}, 19,126, 43,13,13,7);
            witness({0,3,6,12,24,48,65,96}, 23,79, 43,12,12,7);
            witness({0,1,2,3,19,43,87,111}, 16,92, 43,12,8,1);
        }
    }
};

int main(int argc, char **argv) {
    std::string arg = argc == 3 ? std::string(argv[1])+" "+argv[2] : "";
    if (arg == "31 8") Replay<31,8>().run();
    else if (arg == "127 6") Replay<127,6>().run();
    else if (arg == "127 7") Replay<127,7>().run();
    else if (arg == "127 8") Replay<127,8>().run();
    else {
        std::cerr << "usage: centered 31 8 | centered 127 6|7|8\n";
        return 1;
    }
}

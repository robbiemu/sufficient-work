// Integer replay for the 32-of-64 Kendall pilot after deleting twelve rows.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

using namespace std;
using Count = int64_t;
using Wide = __int128_t;
constexpr int N = 52, BUDGET = 187, R = 12;
constexpr int K2(int i) { return i * (i - 1) / 2; }
constexpr int threshold(int r, int k) { return 32 * r - K2(r + 1) - 57 + K2(k); }

Count cc[65][65];
Count C(int n, int k) { return k < 0 || k > n ? 0 : cc[n][min(k, n - k)]; }
Count up(Wide x, int d) {
    assert(x >= 0 && d > 0 && x / d < INT64_MAX);
    return Count((x + d - 1) / d);
}

using Row = array<Count, K2(9) + R + 1>;
Row table[10][4][53][53];
bool built[10][4][53][53];

// Sum of (r i - k j - threshold + s)_+ over ordinary samples,
// where i and j count hits in two disjoint sets of sizes p and q.
const Row& full(int r, int k, int p, int q) {
    assert(r >= 2 && k >= 0 && k <= 3 && r+k <= 9);
    assert(p >= 0 && q >= 0 && p + q <= N);
    Row& row = table[r][k][p][q];
    if (built[r][k][p][q]) return row;
    built[r][k][p][q] = true;
    const int size = 32 - r - k;
    Count total = 0;
    for (int i = 0; i <= p; ++i) {
        for (int j = max(0, size - i - N + p + q); j <= min(q, size - i); ++j) {
            Count v = C(p, i) * C(q, j) * C(N - p - q, size - i - j);
            int z = r * i - k * j - threshold(r, k);
            total += v;
            for (int s = max(1 - z, 0); s <= K2(r + k) + R; ++s)
                row[s] += (z + s) * v;
        }
    }
    assert(total == C(N, size));
    return row;
}

// Interpolate in the two totals. The denominator is r max(1,k).
Row hinges(int r, int k, int a, int d) {
    Row row{};
    const int l = max(1, k);
    for (int i = 0; i <= 1; ++i) {
        int x = i ? a % r : r - a % r;
        for (int j = 0; j <= 1; ++j) {
            int y = j ? d % l : l - d % l;
            if (!x || !y) continue;
            const Row& h = full(r, k, a / r + i, d / l + j);
            for (int s = 1; s <= K2(r + k) + R; ++s)
                row[s] += x * y * h[s];
        }
    }
    return row;
}

using Tail = array<Count, 11>;
Tail exact[4][31][11];
bool done[4][31][11];

// Maximize the counts at thresholds -3,...,7 for signed weights in [-k,2].
// Cancellation reduces both positive and negative totals by the same amount.
const Tail& small(int k, int a, int d) {
    assert(0 <= a && a <= 30 && 0 <= d && d <= 10);
    Tail& ans = exact[k][a][d];
    if (done[k][a][d]) return ans;
    done[k][a][d] = true;
    if (a && d) ans = small(k, a - 1, d - 1);
    for (int h = 0; h <= (k == 3 ? d / 3 : 0); ++h)
    for (int i = 0; i <= (k >= 2 ? (d - 3*h) / 2 : 0); ++i)
    for (int x = 0; x <= a / 2; ++x) {
        // Counts of -3,-2,-1,2,1,0 are h,i,j,x,y,n.
        int j = d - 3*h - 2*i, y = a - 2*x, n = N - h - i - j - x - y;
        assert(n >= 0);
        Tail tab{};
        Count total = 0;
        for (int u = 0; u <= h; ++u)
        for (int v = 0; v <= i; ++v)
        for (int w = 0; w <= j; ++w)
        for (int s = 0; s <= x; ++s)
        for (int t = 0; t <= y; ++t) {
            Count ways = C(h,u)*C(i,v)*C(j,w)*C(x,s)*C(y,t)*C(n,30-k-u-v-w-s-t);
            total += ways;
            int val = 2*s + t - 3*u - 2*v - w;
            if (val >= -3) tab[min(10,val + 3)] += ways;
        }
        assert(total == C(N, 30-k));
        for (int t = 9; t >= 0; --t) tab[t] += tab[t+1];
        for (int t = 0; t <= 10; ++t) ans[t] = max(ans[t], tab[t]);
    }
    return ans;
}

Tail tails[4][105][157];
bool filled[4][105][157];

// Index m is the number of missing pairs within the marked sample.
const Tail& pair_tail(int k, int a, int d) {
    assert(0 <= a && a <= 104 && 0 <= d && d <= 52*k);
    Tail& out = tails[k][a][d];
    if (filled[k][a][d]) return out;
    filled[k][a][d] = true;
    if ((!k && a <= 30) || (a <= 15 && d <= 10)) {
        const Tail& vals = small(k,a,d);
        for (int m = 0; m <= K2(k+2); ++m) out[m] = vals[threshold(2,k) - m + 3];
    } else {
        auto row = hinges(2,k,a,d);
        for (int m = 0; m <= K2(k+2); ++m) {
            out[m] = C(N,30-k);
            for (int s = 1; s <= R; ++s)
                out[m] = min(out[m], up(row[m+s], 2 * max(1,k) * s));
        }
    }
    return out;
}

// A nondecreasing affine majorant at average cost budget/36.
Count envelope(const vector<Count>& f, int budget) {
    vector<pair<int,Count>> hull;
    Count peak = 0;
    for (int x = 0; x < int(f.size()); ++x) {
        peak = max(peak, f[x]);
        while (hull.size() >= 2) {
            auto [i,a] = hull[hull.size()-2];
            auto [j,b] = hull.back();
            if (Wide(b-a)*(x-j) > Wide(peak-b)*(j-i)) break;
            hull.pop_back();
        }
        hull.emplace_back(x,peak);
    }
    for (size_t z = 1; z < hull.size(); ++z) {
        auto [i,a] = hull[z-1];
        auto [j,b] = hull[z];
        if (budget > 36*j) continue;
        assert(b >= a && budget >= 36*i);
        for (int x = 0; x < int(f.size()); ++x)
            assert(Wide(f[x]-a)*(j-i) <= Wide(b-a)*(x-i));
        return 36*a + up(Wide(b-a)*(budget-36*i), j-i);
    }
    return 36*peak;
}

Count two(int b, int c, int d, int budget, int flags) {
    int limit = min(2*(N-d), budget), g = __builtin_popcount(flags);
    vector<Count> f(limit+15);
    for (int a = 0; a <= limit; ++a) {
        const auto& none = pair_tail(0,a,0);
        const auto& B = pair_tail(1,a,b);
        const auto& F = pair_tail(1,a,c);
        const auto& D = pair_tail(1,a,d);
        const auto& BF = pair_tail(2,a,b+c);
        const auto& BD = pair_tail(2,a,b+d);
        const auto& FD = pair_tail(2,a,c+d);
        const auto& all = pair_tail(3,a,b+c+d);
        for (int e = 0; e <= 1; ++e)
        for (int x = 0; x <= 2; ++x)
        for (int y = 0; y <= 2; ++y)
        for (int z = 0; z <= 2; ++z) {
            Count sum = none[e] + B[e+x] + F[e+y] + D[e+z]
                      + BF[e+x+y+(flags&1)] + BD[e+x+z+((flags>>1)&1)]
                      + FD[e+y+z+((flags>>2)&1)] + all[e+x+y+z+g];
            int cost = a + x + y + z + 8*e;
            f[cost] = max(f[cost],sum);
        }
    }
    return envelope(f,8*budget);
}

using Profile = vector<tuple<int,int,int>>;
map<tuple<int,int,int,int>,Profile> profile_cache;
map<tuple<int,int,int,int,int>,Count> high_cache;
vector<int> masks[10];

// The largest ordinary missing count is at most cap. Each doubled
// internal contribution is at most r-1+2k. Both vectors are concentrated.
const Profile& profile(int r, int k, int cap, int budget, int u) {
    // The outer loop clears both maps whenever cap changes.
    auto& out = profile_cache[{r,k,budget,u}];
    if (!out.empty()) return out;
    array<int,9> x{}, y{};
    int m = r-1+2*k;
    for (int i = 0; i < 9; ++i) {
        x[i] = clamp(budget-u-i*cap, 0, cap);
        y[i] = clamp(2*u-i*m, 0, m);
    }
    map<pair<int,int>,int> cnt;
    for (int mask : masks[r]) {
        int a = 0, h = 0;
        for (int i = 0; i < 9; ++i) if (mask & (1<<i)) {
            a += x[i];
            h += y[i];
        }
        ++cnt[{a,h}];
    }
    for (auto [p,mult] : cnt) out.emplace_back(p.first,p.second,mult);
    return out;
}

Count many(int r, int k, int d, int cap, int budget, int w) {
    int limit = K2(r+k) - K2(k);
    if (min(budget, r*cap+limit) + w < threshold(r,k)) return 0;
    auto [it, inserted] = high_cache.try_emplace(make_tuple(r,k,d,budget,w), 0);
    if (!inserted) return it->second;
    Count worst = 0;
    // u accounts for all nine rows, including omitted rows.
    int all_rows = (9*(r-1+2*k)+1)/2;
    for (int u = 0; u <= min(budget,all_rows); ++u) {
        if (min(budget-u, r*cap) + w + min(u,limit) < threshold(r,k)) continue;
        array<Wide,R+1> z{};
        for (auto [a,h,mult] : profile(r,k,cap,budget,u)) {
            Row vals = hinges(r,k,a,d);
            for (int s = 1; s <= R; ++s)
                z[s] += Wide(mult)*(vals[s+w+h/2] + vals[s+w+(h+1)/2]);
        }
        Count best = C(9,r)*C(N,32-r-k);
        for (int s = 1; s <= R; ++s)
            best = min(best,up(z[s], 2*r*max(k,1)*s));
        worst = max(worst,best);
    }
    return it->second = worst;
}

Count bound(int b, int c, int d, int budget, int flags) {
    Count ans = C(55,32) + 9*C(55,31) + two(b,c,d,budget,flags);
    for (int r = 3; r <= 9; ++r) {
        for (int mask = 0; mask < 8; ++mask) {
            int k = __builtin_popcount(mask);
            if (r+k > 9) continue;
            int v = (mask&1 ? b : 0) + (mask&2 ? c : 0) + (mask&4 ? d : 0);
            int w = ((mask&3) == 3 && (flags&1))
                  + ((mask&5) == 5 && (flags&2))
                  + ((mask&6) == 6 && (flags&4));
            ans += many(r,k,v,N-d,budget,w);
        }
    }
    return ans;
}

// Direct enumeration on twelve ordinary IDs with nonzero weights.
// The other forty ordinary IDs can be selected in any combination.
void sample_check() {
    Count direct = 0;
    // Three sampled core rows and one specified auxiliary row.
    // Every core row misses ordinary IDs 0,...,9. The auxiliary row
    // meets 9,10,11. Each of the nine core-auxiliary pairs is missing.
    // Also omit all eight core pairs involving core row zero.
    for (int core : masks[3]) {
        int missing = 3 + ((core&1) ? 2 : 0);
        for (int sub = 0; sub < 4096; ++sub) {
            int score = 3*__builtin_popcount(sub&1023) - __builtin_popcount(sub&3584);
            if (score + missing >= threshold(3,1))
                direct += C(40,28-__builtin_popcount(sub));
        }
    }
    Count check = many(3,1,3,10,90+9+8,0);
    assert(direct > 0 && direct <= check);
    cout << "direct check " << direct << " <= " << check << "\n";
}

int main() {
    for (int n = 0; n <= 64; ++n) {
        cc[n][0] = 1;
        for (int k = 1; k <= min(n/2,32); ++k) cc[n][k] = C(n-1,k-1) + C(n-1,k);
    }
    assert(C(64,32) == 1832624140942590534LL);
    for (int m = 0; m < 512; ++m) masks[__builtin_popcount(m)].push_back(m);
    sample_check();
    assert(32*10 - K2(11) - BUDGET > 57);
    Count worst = 0;
    int profiles = 0, refined = 0;
    int bx=0,cx=0,dx=0;
    for (int d = 0; d <= N; ++d) {
        profile_cache.clear();
        high_cache.clear();
        for (int c = 0; c <= d; ++c)
        for (int b = 0; b <= c; ++b) {
            int t = BUDGET - 3*N + b+c+d;
            if (t > 9*(N-d) + K2(12)) continue;
            ++profiles;
            Count v = bound(b,c,d,t,7);
            if (10000*Wide(v) >= 475 * Wide(C(64,32))) {
                ++refined;
                v = 0;
                for (int a = 0; a < 8; ++a) v = max(v,bound(b,c,d,t-__builtin_popcount(a),a));
            }
            if (v > worst) { worst=v; bx=b;cx=c;dx=d; }
        }
    }
    cout << "missing budget " << BUDGET << " profiles " << profiles
         << " refined " << refined << "\n";
    cout << "largest upper count " << worst << " of " << C(64,32)
         << " at " << bx << " " << cx << " " << dx << "\n";
    assert(20*Wide(worst) < C(64,32));
    cout << "denominator minus 20 times upper count " << C(64,32)-20*worst << "\n";
}

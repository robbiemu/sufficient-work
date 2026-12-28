// Integer replay for nine marked rows with a residual graph of low maximum degree.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using namespace std;
using Count = int64_t;
using Wide = __int128_t;
constexpr Count S = 100000;
constexpr int cutoff = 24;
Count cc[65][65];

Count C(int n, int k) {
    return k < 0 || k > n ? 0 : cc[n][min(k,n-k)];
}

Count upper(Wide x, Wide y) {
    assert(x >= 0 && y > 0 && x/y < INT64_MAX);
    return Count((x+y-1)/y);
}

int incident_limit(int m) {
    int best = 0;
    for (int d = 1; d <= m-5; ++d) {
        int a = d*(d-1) + 4*(m-d) + (m-d)*(m-d-1);
        best = max(best, min(a,2*m*(d-1)));
    }
    return best;
}

// Encode counts of forced vertices with weights 0,1,2 as base-eight digits.
int unit(int label) { return 1 << (3*label); }
struct Pattern { int first, second, both; };
vector<Pattern> patterns[2];
Count ways[257][cutoff+1];

bool feasible(int code, int a, int w) {
    return code%8 <= 55-a+w && code/8%8 <= a-2*w && code/64 <= w;
}

// a is the total of the two missing counts, w the size of their intersection.
// ways[code][i] counts samples of total weight i containing fixed endpoints.
void populate(int a, int w) {
    for (int x = 0; x <= 4; ++x)
    for (int y = 0; y <= 4-x; ++y)
    for (int z = 0; z <= 4-x-y; ++z) {
        int code = x + 8*y + 64*z;
        fill(ways[code],ways[code]+a+1,0);
        if (!feasible(code,a,w)) continue;
        int n0 = 55-a+w-x, n1 = a-2*w-y, n2 = w-z;
        Count total = 0;
        for (int i = 0; i <= n1; ++i)
        for (int j = 0; j <= n2; ++j) {
            int weight = i + 2*j + y + 2*z;
            Count v = C(n2,j)*C(n1,i)*C(n0,30-x-y-z-i-j);
            ways[code][weight] += v;
            total += v;
        }
        assert(total == C(55-x-y-z,30-x-y-z));
    }
}

// Sum the square bound using a maximum over the labels on two residual edges.
Count square_bound(int a, int w, int m, int cap, int t, const int lambda[]) {
    Wide base = 0, single[257]{}, joint[257]{};
    for (int i = t; i <= a; ++i) {
        Count l = lambda[i-t], b = S+l*(i-t);
        base += Wide(b)*b*ways[0][i];
        for (int x = 0; x <= 4; ++x)
        for (int y = 0; y <= 4-x; ++y)
        for (int z = 0; z <= 4-x-y; ++z) {
            int code = x + 8*y + 64*z;
            Wide n = ways[code][i];
            if (x+y+z == 2) single[code] += n*l*(l-2*b);
            if (x+y+z >= 3) joint[code] += n*l*l;
        }
    }
    int pairs = m*(m-1);
    Wide peak[2];
    for (int h = 0; h < 2; ++h) {
        bool any = false;
        for (auto [i,j,k] : patterns[h]) if (feasible(k,a,w)) {
            Wide v = m*(single[i]+single[j]) + 2*pairs*joint[k];
            if (!any || v > peak[h]) peak[h] = v;
            any = true;
        }
        assert(any);
    }
    Wide num = 2*pairs*base + cap*max(peak[0],peak[1]) + (pairs-cap)*peak[1];
    return min(C(55,30), upper(num,2*Wide(pairs)*S*S));
}

Count pair_count[56][56], gain;

// Take the best square separately for each overlap before maximizing over it.
void prepare(int m, int cap) {
    Count prefix[2][cutoff+1][cutoff/2+1]{};
    for (int t = 3; t <= 4; ++t)
    for (int a = t; a <= cutoff; ++a)
    for (int w = 0; w <= a/2; ++w) {
        populate(a,w);
        Count best = C(55,30);
        for (int alpha = 6; alpha <= 9; ++alpha)
        for (int beta = 12; beta <= 52; beta += 4) {
            int lambda[cutoff+1]{};
            for (int j = 0; j <= a-t; ++j) {
                int d = max(0,alpha*m-25*j);
                lambda[j] = int(25*S*d/(d*d+beta*m*m));
                assert(lambda[j] >= 0 && lambda[j] <= S);
            }
            best = min(best,square_bound(a,w,m,cap,t,lambda));
        }
        auto& p = prefix[4-t][a];
        p[w] = w ? max(best,p[w-1]) : best;
    }
    gain = 0;
    for (int i = 0; i <= 55; ++i)
    for (int j = 0; j <= i; ++j) {
        int a = i+j;
        Count common = a > cutoff ? C(55,30) : prefix[0][a][j];
        Count missing = a > cutoff ? C(55,30) : prefix[1][a][j];
        pair_count[i][j] = common;
        gain = max(gain,missing-common);
    }
}

Count memo[56][29][20][4];

// For three marked rows discard the residual edges and nest their missing sets.
Count triple(int a, int b, int c, int u) {
    assert(a >= b && b >= c && a+b+c <= 57);
    Count& stored = memo[a][b][c][u];
    if (stored) return stored-1;
    Count best = C(55,29);
    for (int s = 1; s <= 12; ++s) {
        Wide sum = 0;
        for (int x = 0; x <= c; ++x)
        for (int y = 0; y <= b-c; ++y)
        for (int z = 0; z <= a-b; ++z) {
            int v = max(3*x+2*y+z-33+u+s,0);
            sum += Wide(v)*C(c,x)*C(b-c,y)*C(a-b,z)*C(55-a,29-x-y-z);
        }
        best = min(best,upper(sum,s));
    }
    stored = best+1;
    return best;
}

Count top, profiles;
array<int,9> path, maximizer;
int best_u;

// Fill a sorted profile from largest to smallest, charging each pair once.
void visit(int rem, int n, int previous, Count score, int u) {
    if (n) {
        for (int x = (rem+n-1)/n; x <= min(previous,rem); ++x) {
            Count next = score;
            for (int j = n; j < 9; ++j) next += pair_count[path[j]][x];
            path[n-1] = x;
            visit(rem-x,n-1,x,next,u);
        }
        return;
    }
    assert(rem == 0);
    ++profiles;
    score += u*gain;
    for (int i = 8; i >= 2; --i) {
        if (path[i]+path[i-1]+path[i-2] < 30) break;
        for (int j = i-1; j >= 1; --j) {
            if (path[i]+path[j]+path[j-1] < 30) break;
            for (int k = j-1; k >= 0; --k) {
                if (path[i]+path[j]+path[k] < 30) break;
                score += triple(path[i],path[j],path[k],min(u,3));
            }
        }
    }
    if (score > top) { top = score; maximizer = path; best_u = u; }
}

// Six disjoint ordinary edges alongside two groups of marked rows.
void example(Count first_bound) {
    Count total = 0, pass = 0;
    for (int x = 0; x <= 4; ++x)
    for (int y = 0; y <= 5; ++y)
    for (int i = 0; i <= 3; ++i)
    for (int j = 0; j <= 1; ++j)
    for (int p = 0; p <= 6; ++p)
    for (int q = 0; q <= 6-p; ++q) {
        int r = x+y, n = 32-r-i-j;
        Count choices = C(4,x)*C(5,y)*C(3,i)*C(6,p)*C(6-p,q)*(1<<q)*C(39,n-2*p-q);
        int count = r*(r-1)/2 + x*j + r*n + p;
        total += choices;
        if (count <= 57) pass += choices;
    }
    assert(total == C(64,32));
    assert(pass <= first_bound + C(55,32) + 9*C(55,31));
    cout << "example passes " << pass << " of " << total << "\n";
}

int main() {
    for (int i = 0; i <= 64; ++i) {
        cc[i][0] = 1;
        for (int j = 1; j <= i/2; ++j) cc[i][j] = C(i-1,j-1)+C(i-1,j);
    }
    assert(C(64,32) == 1832624140942590534LL);
    for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b)
    for (int c = 0; c < 3; ++c) {
        int i = unit(a)+unit(b);
        patterns[0].push_back({i,unit(a)+unit(c),i+unit(c)});
        for (int d = 0; d < 3; ++d) {
            int j = unit(c)+unit(d);
            patterns[1].push_back({i,j,i+j});
        }
    }
    Count largest = 0, total = 0, first_bound = 0;
    cout << "edges incident_limit profiles upper_count missing_marked_pairs ordinary_counts\n";
    for (int m = 6; m <= 31; ++m) {
        int t = m+26, cap = incident_limit(m);
        prepare(m,cap);
        top = profiles = 0;
        for (int u = 0; u <= min(t,36); ++u) visit(t-u,9,55,0,u);
        Count value = top + C(55,32) + 9*C(55,31);
        if (m == 6) first_bound = top;
        total += profiles;
        largest = max(largest,value);
        cout << m << " " << cap << " " << profiles << " " << value << " " << best_u;
        for (int x : maximizer) cout << " " << x;
        cout << "\n";
    }
    assert(20*Wide(largest) < C(64,32));
    cout << "profiles " << total << " maximum " << largest << " of " << C(64,32) << "\n";
    example(first_bound);
}

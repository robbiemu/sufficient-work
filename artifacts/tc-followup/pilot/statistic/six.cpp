// Six universal vertices. Certify the residual 31-of-58 count bound.
// Floating point proposes test parameters and split order. Only integer
// comparisons certify an interval or discard an impossible profile.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <vector>

#ifdef NDEBUG
#error Run this certificate with assertions enabled
#endif

namespace {
using Wide = __int128;
using Count = std::int64_t;
using std::vector;
constexpr int N = 58, M = 142, K = 31, cutoff = 26, max_bins = 8;
constexpr Wide scale = 100000;
constexpr int target = 4411, unit = 10000;
Count choose[N+1][N+1]{};
long long nodes = 0, verified = 0, rejected = 0, small = 0, cells = 0;
double largest = 0;

struct Bin {
    int size, lo, hi;
};
using Bins = vector<Bin>;
using Values = std::array<double, max_bins>;
struct Sample {
    double anchor;
    Count ways;
    std::array<int, max_bins> count;
};
struct Edge {
    int i, j, capacity;
    Wide weight;
};

void draws(const Bins& bins, const Values& degrees, vector<Sample>& samples,
           int i, int n, int k, Sample s) {
    if (i == int(bins.size())) {
        assert(n == 0 && k == 0);
        samples.push_back(s);
        return;
    }
    int c = bins[i].size;
    for (int j = std::max(0, k-n+c); j <= std::min(c, k); ++j) {
        Sample child = s;
        child.anchor += double(K-1)/(N-2)*j*degrees[i];
        child.ways *= choose[c][j];
        child.count[i] = j;
        draws(bins, degrees, samples, i+1, n-c, k-j, child);
    }
}

// Center the degree midpoints and try a radius maximizing a piecewise
// quadratic approximation to the slack. The integer check accepts any
// positive radius and any tangent points within the arithmetic limits.
int propose(const Bins& bins, vector<Sample>& samples) {
    Values degrees{};
    double lo = -N, hi = N;
    for (int z = 0; z < 24; ++z) {
        double shift = (lo+hi)/2, sum = 0;
        for (int i = 0; i < int(bins.size()); ++i) {
            Bin b = bins[i];
            degrees[i] = std::clamp((b.hi+b.lo)*.5+shift, double(b.lo), double(b.hi));
            sum += degrees[i]*b.size;
        }
        if (sum < 2*M) lo = shift;
        else hi = shift;
    }
    double mean = double(M)*choose[K][2]/choose[N][2];
    double offset = mean-cutoff-double(K-1)/(N-2)*K*(2*M)/N;
    draws(bins, degrees, samples, 0, N, K, {offset, 1, {}});
    cells += samples.size();
    std::sort(samples.begin(), samples.end(), [](const Sample& a, const Sample& b) {
        return a.anchor < b.anchor;
    });
    double a = double(target)/unit, b = 0, c = 0, last = 0;
    double best = -1, radius = 0;
    auto try_radius = [&](double x) {
        double value = a*x*x+2*b*x-c;
        if (value > best) {
            best = value;
            radius = x;
        }
    };
    for (const auto& s : samples) {
        double x = std::max(s.anchor, 0.);
        if (a < 0 && -b/a >= last && -b/a <= x) try_radius(-b/a);
        try_radius(x);
        double p = double(s.ways)/choose[N][K];
        a -= p;
        b += p*x;
        c += p*x*x;
        last = x;
    }
    if (a < 0 && -b/a >= last) try_radius(-b/a);
    if (radius < 1) radius = 20;
    return int(std::lround(std::min(radius, 128.)*double(scale)));
}

// Fill the highest coefficients first. The two uses relax compatibility
// between edge counts and bin degree totals.
Wide fill(vector<std::pair<Wide, int>>& items, int remaining) {
    std::sort(items.begin(), items.end(), std::greater<std::pair<Wide, int>>{});
    Wide value = 0;
    for (auto [coefficient, cap] : items) {
        int used = std::min(remaining, cap);
        value += coefficient*used;
        remaining -= used;
        if (!remaining) break;
    }
    assert(remaining == 0);
    return value;
}

Wide optimize(const Bins& bins, const vector<Edge>& edges, Wide required) {
    int groups = int(bins.size());
    std::array<Wide, max_bins> price{};
    for (auto e : edges) {
        if (e.j == groups-1) price[e.i] = e.weight;
    }
    Wide shift = price[groups-1]/2;
    for (auto& p : price) p -= shift;

    Wide mass = scale*scale*choose[N][K];
    vector<std::pair<Wide, int>> items;
    auto upper = [&]() {
        items.clear();
        for (auto e : edges) {
            items.emplace_back(e.weight-price[e.i]-price[e.j], e.capacity);
        }
        Wide result = fill(items, M);
        int remaining = 2*M;
        items.clear();
        for (int i = 0; i < groups; ++i) {
            assert(-2000*mass <= price[i] && price[i] <= 2000*mass);
            Bin b = bins[i];
            result += price[i]*b.size*b.lo;
            remaining -= b.size*b.lo;
            items.emplace_back(price[i], b.size*(b.hi-b.lo));
        }
        return result+fill(items, remaining);
    };
    Wide value = upper();
    for (int u : {1000, 400, 100, 30, 10, 3, 1}) {
        if (value <= required) break;
        for (int i = 0; i < groups; ++i) {
            Wide original = price[i], best = original;
            for (int j = -3; j <= 3; ++j) {
                if (!j) continue;
                price[i] = original+mass/1000*u*j;
                Wide test = upper();
                if (test < value) {
                    value = test;
                    best = price[i];
                }
            }
            price[i] = best;
        }
    }
    assert(upper() == value);
    return value;
}

bool certify(const Bins& bins) {
    int groups = int(bins.size());
    assert(0 < groups && groups <= max_bins);
    vector<Sample> samples;
    Wide t = propose(bins, samples);
    assert(0 < t && t <= 128*scale);
    Wide a = t+cutoff*scale;
    Wide sq = scale*scale;
    Wide total = choose[N][K], pairs = choose[N-2][K-2];
    Wide triples = choose[N-3][K-3], fours = choose[N-4][K-4];
    Wide slope = sq*(triples-fours);
    Wide base = total*a*a+M*pairs*scale*(scale-2*a)
              + M*(M-1)*fours*sq-2*M*slope;

    vector<Edge> edges;
    for (int i = 0; i < groups; ++i) {
        Bin b = bins[i];
        base -= slope*b.size*b.lo*b.hi;
        for (int j = i; j < groups; ++j) {
            int cap = i == j ? b.size*(b.size-1)/2 : b.size*bins[j].size;
            if (cap) edges.push_back({i, j, cap, 0});
        }
    }
    Count mass = 0;
    for (const auto& s : samples) {
        mass += s.ways;
        Wide x = std::lround(s.anchor*double(scale));
        assert(-256*scale <= x && x <= 256*scale);
        if (0 < x && x < t) continue;
        Wide tangent = 2*(x-t);
        Wide g = (x-t)*(x-t)-(x <= 0 ? t*t : 0);
        base += (tangent*(x+cutoff*scale)-g)*s.ways;
        Wide cost = scale*tangent*s.ways;
        for (auto& e : edges) {
            e.weight -= cost*s.count[e.i]*(s.count[e.j]-(e.i == e.j));
        }
    }
    assert(mass == choose[N][K]);
    for (auto& e : edges) {
        Bin i = bins[e.i], j = bins[e.j];
        int den = i.size*(j.size-(e.i == e.j));
        assert(e.weight % den == 0);
        e.weight = e.weight/den + slope*(i.lo+i.hi+j.lo+j.hi);
    }
    Wide denom = total*t*t;
    Wide bound = base+optimize(bins, edges, (target*denom)/unit-base);
    if (unit*bound > target*denom) return false;
    largest = std::max(largest, double(bound)/double(denom));
    return true;
}

// Reject impossible degree intervals. An unresolved profile has the stated
// deletion lower bounds and its degree square sum exceeds 3419.
bool still_needed(const Bins& bins) {
    std::array<int, N> low{}, high{};
    int size = 0, least = 0, most = 0, previous = 48;
    for (Bin b : bins) {
        assert(0 <= b.lo && b.lo <= b.hi && b.hi < previous);
        previous = b.lo;
        for (int j = 0; j < b.size; ++j) {
            low[size] = b.lo;
            high[size] = b.hi;
            ++size;
            least += b.lo;
            most += b.hi;
        }
    }
    assert(size == N);
    if (least > 2*M || most < 2*M) return false;
    int slack = 2*M-least, prefix = 0, squares = 0;
    for (int i = 0; i < N; ++i) {
        prefix += low[i];
        int extra = std::min(slack, high[i]-low[i]);
        slack -= extra;
        int d = low[i]+extra;
        squares += d*d;
        if (i < 20) {
            int cap = i < 3 ? M-32 : i < 6 ? M-3 : M;
            if (prefix > cap+i*(i+1)/2) return false;
            int outside = 0;
            for (int j = i+1; j < N; ++j) outside += std::min(high[j], i+1);
            if (prefix > outside+i*(i+1)) return false;
        }
    }
    assert(slack == 0);
    if (squares < 3420) {
        ++small;
        return false;
    }
    return true;
}

void visit_profile(const Bins& bins, int depth = 0) {
    if (!still_needed(bins)) {
        ++rejected;
        return;
    }
    ++nodes;
    if (certify(bins)) {
        ++verified;
        return;
    }
    int split = -1;
    double best = 0;
    for (int i = 0; i < int(bins.size()); ++i) {
        Bin b = bins[i];
        double priority = std::pow(double(b.size), .62)*(b.hi-b.lo)*(b.hi-b.lo)
                          *(b.lo ? 1. : .22);
        if (priority > best) {
            best = priority;
            split = i;
        }
    }
    assert(split >= 0 && depth < 4);
    Bin b = bins[split];
    int mid = (b.lo+b.hi)/2;
    for (int count = 0; count <= b.size; ++count) {
        Bins child = bins;
        child.erase(child.begin()+split);
        if (b.size-count) child.insert(child.begin()+split, {b.size-count, b.lo, mid});
        if (count) child.insert(child.begin()+split, {count, mid+1, b.hi});
        visit_profile(child, depth+1);
    }
}

void initialize(const vector<int>& cuts, int i, int n, Bins& bins) {
    int hi = cuts[i]-1, lo = cuts[i+1];
    if (lo == 0) {
        if (n) bins.push_back({n, lo, hi});
        visit_profile(bins);
        if (n) bins.pop_back();
        return;
    }
    for (int c = 0; c <= std::min(n, 2*M/lo); ++c) {
        if (c) bins.push_back({c, lo, hi});
        initialize(cuts, i+1, n-c, bins);
        if (c) bins.pop_back();
    }
}

void small_bound() {
    Wide count = choose[N][K], first = M*choose[N-2][K-2];
    Wide second = first + Wide(M)*(M-1)*choose[N-4][K-4]
                  + (3419-2*M)*Wide(choose[N-3][K-3]-choose[N-4][K-4]);
    assert(count % 4 == 0 && first % 4 == 0 && second % 4 == 0);
    count /= 4;
    first /= 4;
    second /= 4;
    Wide var = second*count-first*first, gap = first-cutoff*count;
    assert(gap > 0 && var >= 0);
    assert(Wide(unit-target)*var <= Wide(target)*gap*gap);
}
} // namespace

int main() {
    for (int n = 0; n <= N; ++n) {
        for (int k = 0; k <= n; ++k) {
            choose[n][k] = k == 0 ? 1 : choose[n-1][k]+choose[n-1][k-1];
        }
    }
    small_bound();
    Bins bins;
    initialize({48, 34, 18, 6, 0}, 0, N, bins);
    std::printf("screened profiles %lld including small square sums %lld\n", rejected, small);
    std::printf("profiles tested %lld certified %lld count vectors %lld\n",
                nodes, verified, cells);
    std::printf("largest upper bound on certified profiles %.10f\n", largest);
    std::printf("residual risk at most %d/%d\n", target, unit);
    Wide num = unit*Wide(choose[N][32])+6*target*Wide(choose[N][31]);
    // C(64,32) from the already computed binomial table.
    Wide den = 0;
    for (int j = 0; j <= 6; ++j) den += Wide(choose[6][j])*choose[N][32-j];
    assert(num*13496250 == unit*den*674801 && 20*num < unit*den);
    std::puts("pilot risk at most 674801/13496250");
}

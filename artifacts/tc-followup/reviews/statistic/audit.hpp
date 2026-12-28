// Included in a temporary copy of six.cpp. Keep only the proposed prices,
// sample profiles and radii as inputs to a second calculation of each bound.
std::array<Wide, max_bins> prices;
Wide histograms = 0;
int checked = 0, screened = 0;

Wide hist(int n, int width) {
    Wide count = 1;
    for (int i = 1; i <= width; ++i) count = count * (n+i) / i;
    return count;
}

void leaf(const Bins& bins) {
    Wide count = 1;
    for (Bin b : bins) count *= hist(b.size, b.hi-b.lo);
    histograms += count;
}

void screen(const Bins& bins) {
    leaf(bins);
    ++screened;
    vector<int> lo, hi;
    int l = 0, u = 0;
    for (Bin b : bins) {
        lo.insert(lo.end(), b.size, b.lo);
        hi.insert(hi.end(), b.size, b.hi);
        l += b.size*b.lo;
        u += b.size*b.hi;
    }
    if (l > 284 || u < 284) return;
    int left = 0, right = 0, prev = 0, squares = 0;
    for (int h = 1; h <= 58; ++h) {
        left += lo[h-1];
        right += hi[h-1];
        int min_sum = std::max(left, 284-(u-right));
        int max_sum = std::min(right, 284-(l-left));
        int crossing = 0;
        for (int j = h; j < 58; ++j) crossing += std::min(h, hi[j]);
        int outside = h <= 3 ? 32 : h <= 6 ? 3 : 0;
        if (min_sum > h*(h-1) + crossing ||
            min_sum > 142 - outside + h*(h-1)/2) return;
        squares += (max_sum-prev)*(max_sum-prev);
        prev = max_sum;
    }
    assert(squares <= 3419);
}

struct Term { Wide cost; int low, high; };

// Any threshold gives an upper bound by pricing the fixed mass and
// maximizing each excess separately. Try every cost as a threshold.
Wide dual(const vector<Term>& terms, int mass) {
    Wide best = Wide(1) << 125;
    for (auto p : terms) {
        Wide value = p.cost*mass;
        for (auto q : terms) {
            value += (q.cost-p.cost)*(q.cost > p.cost ? q.high : q.low);
        }
        best = std::min(best, value);
    }
    return best;
}

void audit(const Bins& bins, const vector<Sample>& samples, Wide t, Wide expected) {
    leaf(bins);
    ++checked;
    int n = int(bins.size());
    Wide q = scale*scale, gap = choose[54][28]*q;
    Wide total = 142*141*Wide(choose[54][27])*q - 284*gap;
    Wide weights[max_bins][max_bins]{};
    for (const auto& s : samples) {
        Wide a = std::lround(s.anchor*double(scale));
        Wide center = 26*scale + (a <= 0 ? a : std::max(a, t));
        total += s.ways*(center*center + (a <= 0 ? t*t : 0));
        Wide linear = scale*(scale-2*center);
        Count ways = 1;
        for (int i = 0; i < n; ++i) ways *= choose[bins[i].size][s.count[i]];
        assert(ways == s.ways);
        for (int i = 0; i < n; ++i) {
            Count first = ways*s.count[i];
            assert(first % bins[i].size == 0);
            Count one = first/bins[i].size;
            for (int j = i; j < n; ++j) {
                int available = bins[j].size - (i == j);
                if (!available) continue;
                Count num = one*(s.count[j] - (i == j));
                assert(num % available == 0);
                weights[i][j] += linear*(num/available);
            }
        }
    }
    vector<Term> edges, degrees;
    for (int i = 0; i < n; ++i) {
        Bin b = bins[i];
        total -= b.size*b.lo*b.hi*gap;
        degrees.push_back({prices[i], b.size*b.lo, b.size*b.hi});
        for (int j = i; j < n; ++j) {
            Bin c = bins[j];
            int cap = i == j ? choose[b.size][2] : b.size*c.size;
            Wide cost = weights[i][j] + (b.lo+b.hi+c.lo+c.hi)*gap;
            if (cap) edges.push_back({cost-prices[i]-prices[j], 0, cap});
        }
    }
    total += dual(edges, 142) + dual(degrees, 284);
    assert(total == expected && 10000*total <= 4411*t*t*choose[58][31]);
}

void audit_finish() {
    Wide initial = 0;
    for (int a = 0; a <= 8; ++a)
        for (int b = 0; b <= 15; ++b)
            for (int c = 0; c <= std::min(47, 58-a-b); ++c)
                initial += hist(a, 13)*hist(b, 15)*hist(c, 11)*hist(58-a-b-c, 5);
    assert(histograms == initial && checked == 13112 && screened == 10010);
    std::printf("square and dual checks %d screened %d histogram totals agree\n",
                checked, screened);
}

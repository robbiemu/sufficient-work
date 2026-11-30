#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <limits>
#include <vector>

using Clock = std::chrono::steady_clock;
using Wide = __int128;
using Values = std::array<int64_t, 10>;
using Masks = std::array<uint64_t, 10>;
struct Row { uint64_t mask; int y; };
struct Query {
    Row row;
    Values u;
    int64_t normalizer;
    int64_t lo, hi, tail_lo, tail_hi;
    std::array<int, 10> order;
};
struct Cache { std::vector<Values> raw; std::vector<int64_t> totals; };

int64_t head(uint64_t mask, uint64_t prototype) {
    // Input validation checks all dataset Hamming distances before timing.
    return int64_t(1) << (32 - __builtin_popcountll(mask ^ prototype));
}
int64_t elapsed_ns(Clock::time_point start) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count();
}
Cache make_cache(const std::vector<Row>& data, const Masks& centers) {
    Cache cache;
    for (const Row& row : data) {
        Values raw{};
        int64_t sum = 0;
        for (int j = 0; j < 10; ++j) {
            if (__builtin_popcountll(row.mask ^ centers[j]) > 32) std::abort();
            raw[j] = head(row.mask, centers[j]);
            sum += raw[j];
        }
        cache.raw.push_back(raw);
        cache.totals.push_back(sum);
    }
    return cache;
}
std::vector<Query> prepare(const std::vector<Row>& probes, const Masks& centers) {
    auto cache = make_cache(probes, centers);
    std::vector<Query> queries;
    for (size_t i = 0; i < probes.size(); ++i) {
        Query q{};
        q.row = probes[i];
        q.u = cache.raw[i];
        q.normalizer = cache.totals[i];
        q.u[q.row.y] -= q.normalizer;
        q.order[0] = q.row.y;
        int best = q.row.y == 0 ? 1 : 0;
        for (int j = 0; j < 10; ++j) {
            if (j != q.row.y && q.u[j] > q.u[best]) best = j;
        }
        q.order[1] = best;
        int pos = 2;
        for (int j = 0; j < 10; ++j) {
            if (j != q.row.y && j != best) q.order[pos++] = j;
        }
        auto full_extrema = std::minmax_element(q.u.begin(), q.u.end());
        q.lo = *full_extrema.first;
        q.hi = *full_extrema.second;
        q.tail_lo = q.tail_hi = q.u[q.order[2]];
        for (int r = 3; r < 10; ++r) {
            q.tail_lo = std::min(q.tail_lo, q.u[q.order[r]]);
            q.tail_hi = std::max(q.tail_hi, q.u[q.order[r]]);
        }
        queries.push_back(q);
    }
    return queries;
}

enum class Mode { full_raw, initial_raw, screen_raw, full_cached, initial_cached,
                  screen_with_z, screen_all_cached };
template <Mode M>
void evaluate(std::vector<uint8_t>& output, const std::vector<Row>& data, const Masks& centers,
              const Cache& cache, const std::vector<Query>& queries, int scaled_cutoff) {
    constexpr bool caching = M == Mode::full_cached || M == Mode::initial_cached ||
                             M == Mode::screen_all_cached;
    constexpr bool knows_z = caching || M == Mode::screen_with_z;
    constexpr bool initial = M != Mode::full_raw && M != Mode::full_cached;
    constexpr bool partial = M == Mode::screen_raw || M == Mode::screen_with_z ||
                             M == Mode::screen_all_cached;
    size_t out = 0;
    for (const auto& q : queries) {
        for (size_t i = 0; i < data.size(); ++i) {
            const auto& row = data[i];
            const int64_t h = 1 + __builtin_popcountll(row.mask & q.row.mask);
            const int64_t shift = h * q.u[row.y] + scaled_cutoff * q.normalizer;
            if constexpr (initial) {
                if (h * q.lo >= shift || h * q.hi <= shift) {
                    output[out++] = h * q.lo >= shift && h * q.hi > shift;
                    continue;
                }
            }
            auto value = [&](int j) -> int64_t {
                if constexpr (caching) return cache.raw[i][j];
                else return head(row.mask, centers[j]);
            };
            Wide dot = 0;
            int64_t mass = 0;
            if constexpr (partial) {
                for (int r = 0; r < 2; ++r) {
                    int j = q.order[r];
                    int64_t v = value(j);
                    mass += v;
                    dot += Wide(v) * q.u[j];
                }
                const Wide prefix = h * dot - Wide(shift) * mass;
                const int64_t lo = h * q.tail_lo - shift;
                const int64_t hi = h * q.tail_hi - shift;
                if constexpr (knows_z) {
                    int64_t tail_mass = cache.totals[i] - mass;
                    Wide lower = prefix + Wide(tail_mass) * lo;
                    Wide upper = prefix + Wide(tail_mass) * hi;
                    if (lower > 0 || (lower == 0 && hi > lo && tail_mass > 0)) {
                        output[out++] = 1;
                        continue;
                    }
                    if (upper <= 0) {
                        output[out++] = 0;
                        continue;
                    }
                } else {
                    if (lo >= 0 && (prefix > 0 || (prefix == 0 && hi > 0))) {
                        output[out++] = 1;
                        continue;
                    }
                    if (hi <= 0 && prefix <= 0) {
                        output[out++] = 0;
                        continue;
                    }
                }
            }
            for (int r = partial ? 2 : 0; r < 10; ++r) {
                int j = partial ? q.order[r] : r;
                int64_t v = value(j);
                if constexpr (!knows_z) mass += v;
                dot += Wide(v) * q.u[j];
            }
            if constexpr (knows_z) mass = cache.totals[i];
            output[out++] = h * dot > Wide(shift) * mass;
        }
    }
}

using Runner = void (*)(std::vector<uint8_t>&, const std::vector<Row>&, const Masks&,
                        const Cache&, const std::vector<Query>&, int);
int main(int argc, char** argv) {
    if (argc != 3 && argc != 4) return 1;
    size_t n = 0, q = 0;
    FILE* input = std::fopen(argv[1], "r");
    if (!input || std::fscanf(input, "%zu %zu", &n, &q) != 2) return 2;
    if (n == 0 || q == 0 || n > std::numeric_limits<size_t>::max() / q) return 2;
    Masks centers;
    for (auto& c : centers) {
        unsigned long long h;
        if (std::fscanf(input, "%llx", &h) != 1) return 3;
        c = h;
    }
    std::vector<Row> data(n), probes(q);
    for (auto* v : {&data, &probes}) {
        for (auto& r : *v) {
            unsigned long long h;
            if (std::fscanf(input, "%llx%d", &h, &r.y) != 2 || r.y < 0 || r.y >= 10) return 4;
            r.mask = h;
        }
    }
    std::fclose(input);
    int rounds = std::atoi(argv[2]);
    if (rounds < 1) return 1;
    auto start = Clock::now();
    Cache cache = make_cache(data, centers);
    std::cout << "data preparation ms " << elapsed_ns(start) / 1.e6 << '\n';
    start = Clock::now();
    auto queries = prepare(probes, centers);
    std::cout << "query preparation ms " << elapsed_ns(start) / 1.e6 << '\n';
    const std::array<Runner, 7> methods = {evaluate<Mode::full_raw>, evaluate<Mode::initial_raw>,
        evaluate<Mode::screen_raw>, evaluate<Mode::full_cached>, evaluate<Mode::initial_cached>,
        evaluate<Mode::screen_with_z>, evaluate<Mode::screen_all_cached>};
    const std::array<const char*, 7> names = {"full_raw", "initial_raw", "screen_raw",
        "full_cached", "initial_cached", "screen_with_z", "screen_all_cached"};
    std::vector<uint8_t> reference(n * q), observed(n * q);
    for (int cutoff : {0, 1, 4}) {
        methods[0](reference, data, centers, cache, queries, cutoff);
        if (argc == 4) {
            std::string name = std::string(argv[3]) + "-" + std::to_string(cutoff) + ".mask";
            FILE* expected = std::fopen(name.c_str(), "wb");
            if (!expected || std::fwrite(reference.data(), 1, reference.size(), expected)
                             != reference.size()) return 6;
            std::fclose(expected);
        }
        std::array<std::vector<double>, 7> times;
        for (int run = -1; run < rounds; ++run) {
            for (int step = 0; step < 7; ++step) {
                const int m = (run + 7 + step) % 7;
                start = Clock::now();
                methods[m](observed, data, centers, cache, queries, cutoff);
                const double ms = elapsed_ns(start) / 1.e6;
                if (observed != reference) return 5;
                if (run >= 0) times[m].push_back(ms);
            }
        }
        std::cout << "cutoff " << cutoff << "/64 accepted "
                  << std::count(reference.begin(), reference.end(), 1) << '\n';
        for (int m = 0; m < 7; ++m) {
            auto& t = times[m];
            std::sort(t.begin(), t.end());
            std::cout << names[m] << " median_ms " << t[t.size()/2] << " min_ms " << t.front()
                      << " max_ms " << t.back() << '\n';
        }
    }
}

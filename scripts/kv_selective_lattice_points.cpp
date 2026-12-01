// Exact represented lattice coordinates for the 79-byte replay.
// Build: c++ -O3 -std=c++17 -shared -fPIC kv_selective_lattice_points.cpp -o points.so
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <vector>

namespace {

using Int = int64_t;
using Word = uint32_t;
constexpr Word low12 = 4095;
constexpr Int infinity = std::numeric_limits<Int>::max();

struct GolayTables {
    std::array<Word, 4096> from_low{};
    std::array<std::vector<Word>, 4096> leaders{};

    GolayTables() {
        constexpr Word generator = (1u << 11) | (1u << 9) | (1u << 7) | (1u << 6) | (1u << 5) | 3u;
        for (Word info = 0; info < 4096; ++info) {
            Word word = 0;
            for (int i = 0; i < 12; ++i)
                if ((info >> i) & 1u) word ^= generator << i;
            word |= static_cast<Word>(__builtin_parity(word)) << 23;
            // The generator's low bit is one. The first twelve bits are an
            // invertible triangular linear function of the information bits.
            from_low[word & low12] = word;
        }
        // A small Hamming-distance seed supplies an incumbent. A missing
        // leader would only mean a slower exhaustive branch-and-bound search.
        auto add = [&](Word pattern) {
            auto &list = leaders[(pattern ^ from_low[pattern & low12]) >> 12];
            if (list.empty() || __builtin_popcount(pattern) == __builtin_popcount(list[0]))
                list.push_back(pattern);
        };
        add(0);
        for (int a = 0; a < 24; ++a) add(1u << a);
        for (int a = 0; a < 24; ++a)
            for (int b = 0; b < a; ++b) add((1u << a) | (1u << b));
        for (int a = 0; a < 24; ++a)
            for (int b = 0; b < a; ++b)
                for (int c = 0; c < b; ++c) add((1u << a) | (1u << b) | (1u << c));
        for (int a = 0; a < 24; ++a)
            for (int b = 0; b < a; ++b)
                for (int c = 0; c < b; ++c)
                    for (int d = 0; d < c; ++d)
                        add((1u << a) | (1u << b) | (1u << c) | (1u << d));
    }
};

const GolayTables tables;

struct Coordinate {
    Int cost, penalty;
    int y, parity, step;
};

int floor_div(Int x, Int d) {
    return static_cast<int>(x / d - (x % d < 0));
}

Coordinate coordinate(Int x, Int d, int residue, int origin, Int origin_error) {
    // Round to residue+4*t, breaking midpoint ties upward, as nearest_block.
    const int t = floor_div(x - d * residue + 2 * d, 4 * d);
    const int y = residue + 4 * t;
    const Int r = x - d * y;
    // Subtract the same squared error at origin from each candidate, then
    // divide by positive d. This keeps all comparisons and ties integral.
    const int delta = y - origin;
    const Int relative_cost = delta * (d * delta - 2 * origin_error);
    return {relative_cost, 16 * d - 8 * std::abs(r), y, t & 1, r > 0 ? 4 : -4};
}

struct GolaySearch {
    const std::array<std::array<Coordinate, 2>, 24> &options;
    Int best;
    Word best_word = std::numeric_limits<Word>::max();
    std::array<Int, 24> gap{};
    struct Change { Int price; Word mask; };
    std::array<Change, 12> changes{};
    Word preferred = 0, parity_mask = 0;
    int required_parity;
    Int base = 0;

    GolaySearch(const std::array<std::array<Coordinate, 2>, 24> &values, int parity, Int cutoff)
        : options(values), best(cutoff), required_parity(parity) {
        for (int i = 0; i < 24; ++i) {
            const auto &a = options[i][0], &b = options[i][1];
            const int bit = b.cost < a.cost;
            base += bit ? b.cost : a.cost;
            preferred |= static_cast<Word>(bit) << i;
            gap[i] = std::abs(a.cost - b.cost);
            required_parity ^= a.parity;
            parity_mask |= static_cast<Word>(a.parity ^ b.parity) << i;
            if (i < 12) changes[i] = {gap[i], 1u << i};
        }
    }

    void check(Word word, Int cost, Word remaining_differences) {
        while (remaining_differences && cost <= best) {
            const int bit = __builtin_ctz(remaining_differences);
            cost += gap[bit];
            remaining_differences &= remaining_differences - 1;
        }
        if (cost > best) return;
        if (__builtin_parity(word & parity_mask) != required_parity) {
            Int penalty = infinity;
            for (int i = 0; i < 24; ++i)
                penalty = std::min(penalty, options[i][(word >> i) & 1u].penalty);
            cost += penalty;
        }
        if (cost < best || (cost == best && word < best_word)) {
            best = cost;
            best_word = word;
        }
    }

    void visit(int begin, Word low_bits, Int cost) {
        // Every subset of changed low bits determines one complete codeword.
        // Remaining changes and the parity correction have nonnegative cost.
        const Word word = tables.from_low[low_bits];
        check(word, cost, (word ^ preferred) & ~low12);
        for (int i = begin; i < 12; ++i) {
            const Int next = cost + changes[i].price;
            if (next > best) break;
            visit(i + 1, low_bits ^ changes[i].mask, next);
        }
    }

    void run() {
        if (base > best) return;
        const Word syndrome = (preferred ^ tables.from_low[preferred & low12]) >> 12;
        for (Word error : tables.leaders[syndrome]) check(preferred ^ error, base, error);
        std::sort(changes.begin(), changes.end(),
                  [](const Change &a, const Change &b) { return a.price < b.price; });
        visit(0, preferred & low12, base);
    }
};

bool block_points(const uint16_t *words, int length, int mantissa, int exponent, int16_t *out) {
    std::array<Int, 24> target{};
    int fraction_bits = 0;
    for (int i = 0; i < length; ++i) {
        const int w = words[i] & 32767;
        if (w >= 32640) return false;
        if (!w) continue;
        const int e = std::max(1, w >> 7) - 134;
        fraction_bits = std::max(fraction_bits, exponent - 15 - e);
    }
    // d <= 2 * 111 * 255 * 2^32 in Leech coordinates. Input pairs
    // have |x| < 624*d by the scale construction. The 24 relative costs
    // and correction are < 24*32*d + 16*d in magnitude, within int64.
    if (fraction_bits > 32) return false;
    Int d = (Int(111) * mantissa) << fraction_bits;
    for (int i = 0; i < length; ++i) {
        const int w = words[i] & 32767;
        if (!w) continue;
        const int e = std::max(1, w >> 7) - 134;
        const int bits = e + 15 - exponent + fraction_bits;
        const int m = (w & 127) + ((w >> 7) ? 128 : 0);
        if (bits < 0 || bits > 53) return false;
        target[i] = static_cast<Int>(m) << bits;
        if (words[i] & 32768) target[i] = -target[i];
    }
    const bool leech = length == 24;
    if (leech) {
        for (int i = 0; i < 24; i += 2) {
            const Int a = target[i], b = target[i + 1];
            target[i] = a + b;
            target[i + 1] = a - b;
        }
        d *= 2;
    }
    Int best = infinity;
    std::array<int, 24> answer{};
    for (int odd = 0; odd <= 1; ++odd) {
        std::array<std::array<Coordinate, 2>, 24> options{};
        const int residue = leech ? odd : 2 * odd;
        for (int i = 0; i < length; ++i) {
            const Int x = target[i];
            const int origin = 4 * floor_div(x + 2 * d, 4 * d);
            const Int origin_error = x - d * origin;
            options[i][0] = coordinate(x, d, residue, origin, origin_error);
            if (leech) options[i][1] = coordinate(x, d, residue + 2, origin, origin_error);
        }
        Word mask = 0;
        if (leech) {
            GolaySearch search(options, odd, best);
            search.run();
            if (search.best >= best) continue;
            mask = search.best_word;
        }
        Int cost = 0, smallest_penalty = infinity;
        int first = 0, parity = leech ? odd : 0;
        for (int i = 0; i < length; ++i) {
            const auto &c = options[i][(mask >> i) & 1u];
            cost += c.cost;
            parity ^= c.parity;
            if (c.penalty < smallest_penalty) { smallest_penalty = c.penalty; first = i; }
        }
        if (parity) cost += smallest_penalty;
        // The first parity class and first correcting coordinate win ties.
        if (cost >= best) continue;
        best = cost;
        for (int i = 0; i < length; ++i) answer[i] = options[i][(mask >> i) & 1u].y;
        if (parity) answer[first] += options[first][(mask >> first) & 1u].step;
    }
    if (leech) {
        for (int i = 0; i < length; i += 2) {
            out[i] = static_cast<int16_t>(answer[i] + answer[i + 1]);
            out[i + 1] = static_cast<int16_t>(answer[i] - answer[i + 1]);
        }
    } else {
        for (int i = 0; i < length; ++i) out[i] = static_cast<int16_t>(answer[i]);
    }
    return true;
}

}  // namespace

extern "C" void represented_points(const uint16_t *words, const uint16_t *codes, size_t rows,
                                   int16_t *points, uint8_t *fallback) {
    for (size_t row = 0; row < rows; ++row) {
        const int code = codes[row];
        if (code == 0) {
            std::fill_n(points + 128 * row, 128, 0);
            continue;
        }
        const int mantissa = 128 + (code - 1) % 128;
        const int exponent = (code - 1) / 128 - 140;
        for (int start = 0; start < 128; start += 24) {
            if (!block_points(words + 128 * row + start, std::min(24, 128 - start),
                              mantissa, exponent, points + 128 * row + start)) {
                fallback[row] = 1;
                break;
            }
        }
    }
}

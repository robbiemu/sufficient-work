// Fixed-width, little-endian 79-byte lattice records, in kv_lattice_finite.py order.
// Link with GMP and kv_selective_lattice_points.cpp. The Python module gives a build command.
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern "C" void represented_points(const uint16_t *, const uint16_t *, size_t, int16_t *, uint8_t *);

namespace {
using Limb = mp_limb_t;
static_assert(GMP_NUMB_BITS == 64, "requires 64-bit GMP limbs");
using Big = std::array<Limb, 10>;   // 614-bit product cardinality, 616-bit wire field
using Small = std::array<Limb, 3>; // largest single shell requires 134 bits
#ifndef KV79_CHECKPOINT_STRIDE
#define KV79_CHECKPOINT_STRIDE 32
#endif
constexpr int limit = 3018, stride = KV79_CHECKPOINT_STRIDE, width = 128, bytes = 79, heads = 6;
static_assert(stride > 0 && stride <= limit, "invalid shell checkpoint stride");

template<class A> int used(const A &x) {
    int i = static_cast<int>(x.size());
    while (i && !x[i - 1]) --i;
    return i;
}
bool less(const Small &a, const Small &b) {
    return a[2] != b[2] ? a[2] < b[2] : a[1] != b[1] ? a[1] < b[1] : a[0] < b[0];
}
void add(Small &a, const Small &b) {
    using Double = unsigned __int128;
    Double lo = Double(a[0]) + b[0];
    Double mid = Double(a[1]) + b[1] + (lo >> 64);
    Double hi = Double(a[2]) + b[2] + (mid >> 64);
    a = {Limb(lo), Limb(mid), Limb(hi)};
    if (hi >> 64) throw std::overflow_error("coordinate count");
}
void subtract(Small &a, const Small &b) {
    using Double = unsigned __int128;
    Double lo = Double(a[0]) - b[0];
    Double mid = Double(a[1]) - b[1] - ((lo >> 64) & 1);
    Double hi = Double(a[2]) - b[2] - ((mid >> 64) & 1);
    a = {Limb(lo), Limb(mid), Limb(hi)};
    if (hi >> 64) throw std::logic_error("negative coordinate rank");
}
Small times_word(const Small &a, Limb word) {
    Small result;
    if (mpn_mul_1(result.data(), a.data(), 3, word)) throw std::overflow_error("component size");
    return result;
}
// Accumulate into ten limbs. The nonnegative partial sums are bounded by the
// product ball size. Check that bound also when the tables are constructed.
void product_add(Big &acc, const Small &a, const Big &b, int nb) {
    const int na = used(a);
    for (int i = 0; i < na; ++i) {
        if (nb == 0 || !a[i]) continue;
        if (i + nb > 10) throw std::overflow_error("product term");
        Limb carry = mpn_addmul_1(acc.data() + i, b.data(), nb, a[i]);
        int next = i + nb;
        while (carry && next < 10) {
            Limb old = acc[next];
            acc[next++] = old + carry;
            carry = old + carry < old;
        }
        if (carry) throw std::overflow_error("product sum");
    }
}
template<class A> Small divide(A &number, const A &denominator) {
    // Replace the numerator by its remainder; the quotient is a block rank
    // or a Golay word index. GMP accepts the full-size, unnormalized divisor.
    const int nn = used(number), nd = used(denominator);
    if (!nd) throw std::logic_error("zero denominator");
    Small result{};
    if (nn < nd || (nn == nd && mpn_cmp(number.data(), denominator.data(), nn) < 0)) return result;
    std::array<Limb, 10> q{};
    A remainder{};
    mpn_tdiv_qr(q.data(), remainder.data(), 0, number.data(), nn, denominator.data(), nd);
    if (used(q) > 3) throw std::overflow_error("block rank");
    std::copy_n(q.begin(), 3, result.begin());
    number = remainder;
    return result;
}

enum Digit { square, shifted, odd_cost, half };
int cost(Digit digit, int t) {
    switch (digit) {
        case square: return t * t;
        case shifted: return t * (t + 1);
        case odd_cost: return t * (2 * t + 1);
        case half: return t * (t + 1) / 2;
    }
    throw std::logic_error("invalid digit");
}
struct Table {
    std::vector<Small> values;
    bool half_counts = false;
    const Small &get(int k, int parity) const {
        static const Small zero{};
        if (k < 0 || static_cast<size_t>(k) >= values.size() || (!half_counts && (k & 1) != parity))
            return zero;
        return values[k];
    }
};
struct Component {
    bool odd;
    int shifted_count;
    std::vector<uint32_t> words;
    std::vector<Digit> digits;
    std::vector<const Table *> tails;
    std::vector<Small> counts, ends;
};
struct Product {
    std::vector<Big> suffix;
    std::vector<uint8_t> limbs;
    std::vector<size_t> base;
    std::vector<Limb> checkpoints;
    int slots = 0;
    const Limb *checkpoint(int remaining, int step) const {
        return checkpoints.data() + base[remaining] + size_t(step) * slots;
    }
};
struct Index {
    std::array<std::vector<std::pair<int, int>>, 4> choices;
    std::map<std::vector<Digit>, Table> tables;
    std::array<std::vector<Component>, 2> groups; // Leech, E8
    std::array<std::vector<Small>, 2> shells;
    std::array<Product, 7> product;
    std::vector<uint32_t> golay;
    size_t table_bytes = 0;

    Table &build_table(const std::vector<Digit> &digits) {
        auto [it, inserted] = tables.try_emplace(digits);
        Table &self = it->second;
        if (!inserted) return self;
        if (digits.empty()) {
            self.values.push_back({1, 0, 0});
            return self;
        }
        self.half_counts = std::any_of(digits.begin(), digits.end(),
                                         [](Digit d) { return d == shifted || d == half; });
        bool pure = std::all_of(digits.begin(), digits.end(), [&](Digit d) { return d == digits.front(); });
        int bound = pure && (digits[0] == square || digits[0] == odd_cost) ? 2 * limit : limit;
        self.values.resize(bound + 1);
        const auto &previous = build_table({digits.begin() + 1, digits.end()}).values;
        for (const auto &[value, t] : choices[digits[0]]) {
            if (value > bound) break;
            size_t n = std::min(previous.size(), size_t(bound + 1 - value));
            for (size_t i = 0; i < n; ++i) add(self.values[i + value], previous[i]);
        }
        return self;
    }
    static int energy(int kind, const Component &c, int shell) {
        if (kind == 1) return c.odd ? shell - 1 : 2 * shell;
        return c.odd ? 2 * shell - 3 : shell - c.shifted_count / 4;
    }
    void component(int kind, bool odd, int nshifted, std::vector<uint32_t> words, std::vector<Digit> digits) {
        Component c{odd, nshifted, std::move(words), std::move(digits), {}, {}, {}};
        for (size_t j = 0; j <= c.digits.size(); ++j)
            c.tails.push_back(&build_table({c.digits.begin() + j, c.digits.end()}));
        groups[kind].push_back(std::move(c));
    }
    Index() {
        for (Digit d : {square, shifted, odd_cost, half}) {
            for (int t = -112; t <= 112; ++t)
                if (cost(d, t) <= 2 * limit) choices[d].emplace_back(cost(d, t), t);
            std::sort(choices[d].begin(), choices[d].end());
        }
        constexpr uint32_t poly = (1u << 11) | (1u << 9) | (1u << 7) | (1u << 6) | (1u << 5) | 3u;
        for (int i = 0; i < 4096; ++i) {
            uint32_t w = 0;
            for (int j = 0; j < 12; ++j) if ((i >> j) & 1) w ^= poly << j;
            golay.push_back(w | (uint32_t(__builtin_parity(w)) << 23));
        }
        std::sort(golay.begin(), golay.end());
        for (int weight : {0, 8, 12, 16, 24}) {
            std::vector<uint32_t> words;
            for (auto w : golay) if (__builtin_popcount(w) == weight) words.push_back(w);
            std::vector<Digit> digits(24, square);
            std::fill(digits.end() - weight, digits.end(), shifted);
            component(0, false, weight, std::move(words), std::move(digits));
        }
        component(0, true, 0, golay, std::vector<Digit>(24, odd_cost));
        component(1, false, 0, {0}, std::vector<Digit>(8, square));
        component(1, true, 0, {0}, std::vector<Digit>(8, half));
        // A shifted t -> -t-1 exchanges the two parities at equal energy.
        for (auto &[digits, table] : tables) {
            if (!table.half_counts) continue;
            for (auto &v : table.values) {
                if (v[0] & 1) throw std::logic_error("asymmetric parity count");
                v = {(v[0] >> 1) | (v[1] << 63), (v[1] >> 1) | (v[2] << 63), v[2] >> 1};
            }
        }
        for (int kind = 0; kind < 2; ++kind) {
            shells[kind].resize(limit + 1);
            for (auto &c : groups[kind]) {
                for (int i = 0; i <= limit; ++i) {
                    Small n = c.tails[0]->get(energy(kind, c, i), kind == 0 && c.odd);
                    c.counts.push_back(n);
                    add(shells[kind][i], times_word(n, c.words.size()));
                    c.ends.push_back(shells[kind][i]);
                }
            }
        }
        for (auto &p : product) {
            p.suffix.resize(limit + 1);
            p.limbs.resize(limit + 1);
            p.base.resize(limit + 1);
        }
        for (int k = 0; k <= limit; ++k) {
            product[6].suffix[k][0] = 1;
            product[6].limbs[k] = 1;
            Big cumulative{};
            if (k) cumulative = product[5].suffix[k - 1];
            product_add(cumulative, shells[1][k], product[6].suffix[k], 1);
            product[5].suffix[k] = cumulative;
            product[5].limbs[k] = used(cumulative);
        }
        // Only remaining=limit can be requested on block zero. One checkpoint
        // stores the sum BEFORE its shell. The last E8 block uses its own CDF.
        constexpr int widths[] = {10, 9, 7, 5, 3}; // checked against every cumulative sum
        for (int b = 4; b >= 0; --b) {
            auto &p = product[b];
            p.slots = widths[b];
            const auto &next = product[b + 1];
            const int first = b ? 0 : limit;
            size_t slots = 0;
            for (int k = first; k <= limit; ++k) slots += (k / stride + 1) * p.slots;
            p.checkpoints.reserve(slots);
            for (int k = first; k <= limit; ++k) {
                p.base[k] = p.checkpoints.size();
                Big total{};
                for (int j = 0; j <= k; ++j) {
                    if (j % stride == 0)
                        p.checkpoints.insert(p.checkpoints.end(), total.begin(), total.begin() + p.slots);
                    product_add(total, shells[0][j], next.suffix[k - j], next.limbs[k - j]);
                }
                p.suffix[k] = total;
                p.limbs[k] = used(total);
                if (p.limbs[k] > p.slots) throw std::overflow_error("checkpoint truncated");
            }
        }
        for (const auto &[digits, t] : tables) table_bytes += t.values.capacity() * sizeof(Small);
        for (const auto &p : product)
            table_bytes += p.suffix.capacity() * sizeof(Big) + p.limbs.capacity()
                + p.base.capacity() * sizeof(size_t) + p.checkpoints.capacity() * sizeof(Limb);
        for (int kind = 0; kind < 2; ++kind) {
            table_bytes += shells[kind].capacity() * sizeof(Small);
            for (const auto &c : groups[kind])
                table_bytes += (c.counts.capacity() + c.ends.capacity()) * sizeof(Small)
                    + c.words.capacity() * sizeof(uint32_t) + c.digits.capacity() * sizeof(Digit)
                    + c.tails.capacity() * sizeof(const Table *);
        }
        for (const auto &v : choices) table_bytes += v.capacity() * sizeof(v[0]);
        table_bytes += golay.capacity() * sizeof(uint32_t);
    }
    void to_integers(int kind, const int16_t *point, int &odd, uint32_t &word, int *values) const {
        word = 0;
        if (kind) {
            odd = (point[0] & 3) / 2;
            for (int i = 0; i < 8; ++i) values[i] = (point[i] - 2 * odd) / 4;
            return;
        }
        int y[24];
        for (int i = 0; i < 24; i += 2) {
            y[i] = (point[i] + point[i + 1]) / 2;
            y[i + 1] = (point[i] - point[i + 1]) / 2;
        }
        odd = y[0] & 1;
        for (int i = 0; i < 24; ++i) word |= uint32_t(((y[i] - odd) & 3) / 2) << i;
        int shifted_index = 24 - __builtin_popcount(word), plain = 0;
        for (int i = 0; i < 24; ++i) {
            int bit = (word >> i) & 1;
            if (odd) values[i] = ((1 - 2 * bit) * y[i] - 1) / 4;
            else values[bit ? shifted_index++ : plain++] = (y[i] - 2 * bit) / 4;
        }
    }
    void to_point(int kind, bool odd, uint32_t word, const int *values, int16_t *point) const {
        if (kind) {
            for (int i = 0; i < 8; ++i) point[i] = 4 * values[i] + 2 * odd;
            return;
        }
        int y[24], shifted_index = 24 - __builtin_popcount(word), plain = 0;
        for (int i = 0; i < 24; ++i) {
            int bit = (word >> i) & 1;
            if (odd) y[i] = (1 - 2 * bit) * (1 + 4 * values[i]);
            else y[i] = 2 * bit + 4 * values[bit ? shifted_index++ : plain++];
        }
        for (int i = 0; i < 24; i += 2) {
            point[i] = y[i] + y[i + 1];
            point[i + 1] = y[i] - y[i + 1];
        }
    }
    template<bool encoding>
    void shell_point(int kind, int shell, Small &rank, int16_t *point) const {
        int values[24], odd = 0;
        uint32_t word = 0;
        if constexpr (encoding) to_integers(kind, point, odd, word, values);
        Small previous{};
        for (const auto &c : groups[kind]) {
            const auto &end = c.ends[shell];
            if constexpr (encoding) {
                if (odd != c.odd || (!kind && !odd && __builtin_popcount(word) != c.shifted_count)) {
                    previous = end;
                    continue;
                }
                auto it = std::lower_bound(c.words.begin(), c.words.end(), word);
                if (it == c.words.end() || *it != word) throw std::logic_error("invalid residue");
                rank = previous;
                add(rank, times_word(c.counts[shell], it - c.words.begin()));
            } else {
                if (!less(rank, end)) { previous = end; continue; }
                subtract(rank, previous);
                auto index = divide(rank, c.counts[shell]);
                word = c.words.at(index[0]);
            }
            int k = energy(kind, c, shell), parity = !kind && c.odd;
            for (size_t i = 0; i < c.digits.size(); ++i) {
                bool found = false;
                const auto &tail = *c.tails[i + 1];
                for (const auto &[weight, t] : choices[c.digits[i]]) {
                    if (weight > k) break;
                    const auto &n = tail.get(k - weight, parity ^ (t & 1));
                    if constexpr (encoding) {
                        if (values[i] != t) { add(rank, n); continue; }
                        if (!(n[0] | n[1] | n[2])) throw std::logic_error("impossible coordinate");
                    } else {
                        if (!less(rank, n)) { subtract(rank, n); continue; }
                        values[i] = t;
                    }
                    k -= weight;
                    parity ^= t & 1;
                    found = true;
                    break;
                }
                if (!found) throw std::logic_error("coordinate outside block shell");
            }
            if (k || parity) throw std::logic_error("incomplete shell");
            if constexpr (!encoding) to_point(kind, c.odd, word, values, point);
            return;
        }
        throw std::logic_error("no residue in block shell");
    }
    template<bool encoding>
    void traverse(Big &rank, int16_t *points) const {
        int remaining = limit;
        for (int b = 0; b < 6; ++b) {
            const int kind = b == 5;
            const auto &p = product[b], &next = product[b + 1];
            int shell = 0;
            Big prefix{};
            int16_t *point = points + 24 * b;
            if constexpr (encoding) {
                int norm2 = 0;
                for (int i = 0; i < (kind ? 8 : 24); ++i) norm2 += int(point[i]) * point[i];
                shell = norm2 / 32;
                if (norm2 % 32 || shell > remaining) throw std::logic_error("point outside product shell");
            }
            if (kind) {
                if constexpr (!encoding) {
                    // The cumulative E8 ball at the largest shell fits in 53 bits.
                    auto end = std::upper_bound(p.suffix.begin(), p.suffix.begin() + remaining + 1, rank[0],
                        [](Limb r, const Big &entry) { return r < entry[0]; });
                    shell = int(end - p.suffix.begin());
                }
                if (shell) prefix = p.suffix[shell - 1];
            } else {
                int step = shell / stride;
                if constexpr (!encoding) {
                    int lo = 0, hi = remaining / stride + 1;
                    while (lo + 1 < hi) {
                        int mid = (lo + hi) / 2;
                        if (mpn_cmp(p.checkpoint(remaining, mid), rank.data(), p.slots) <= 0) lo = mid;
                        else hi = mid;
                    }
                    step = lo;
                }
                std::copy_n(p.checkpoint(remaining, step), p.slots, prefix.begin());
                for (int j = step * stride; j <= (encoding ? shell - 1 : remaining); ++j) {
                    if constexpr (encoding) {
                        product_add(prefix, shells[0][j], next.suffix[remaining - j], next.limbs[remaining - j]);
                    } else {
                        Big after = prefix;
                        product_add(after, shells[0][j], next.suffix[remaining - j], next.limbs[remaining - j]);
                        if (mpn_cmp(rank.data(), after.data(), p.slots) < 0) { shell = j; break; }
                        prefix = after;
                    }
                }
            }
            remaining -= shell;
            Small local{};
            if constexpr (encoding) {
                shell_point<true>(kind, shell, local, point);
                if (mpn_add_n(rank.data(), rank.data(), prefix.data(), 10)) throw std::overflow_error("rank");
                product_add(rank, local, next.suffix[remaining], next.limbs[remaining]);
            } else {
                if (mpn_sub_n(rank.data(), rank.data(), prefix.data(), 10)) throw std::logic_error("negative rank");
                local = divide(rank, next.suffix[remaining]);
                shell_point<false>(kind, shell, local, point);
            }
        }
    }
};

const Index &index() { static const Index value; return value; }

uint16_t scale(const uint16_t *words) {
    // Every finite BF16 is an integer multiple of 2^-133. Accumulate squares
    // in those units, then extract floor(2^14 S / 2^(2*octave)) exactly.
    Big sum{};
    for (int i = 0; i < width; ++i) {
        const unsigned w = words[i] & 32767u, e = w >> 7;
        if (e == 255) throw std::invalid_argument("nonfinite BF16 word");
        unsigned m = (w & 127u) + (e ? 128u : 0u);
        if (!m) continue;
        unsigned bit = e ? 2 * (e - 1) : 0, shift = bit % 64, slot = bit / 64;
        Limb value = m * m;
        mpn_add_1(sum.data() + slot, sum.data() + slot, 10 - slot, value << shift);
        if (shift && value >> (64 - shift))
            mpn_add_1(sum.data() + slot + 1, sum.data() + slot + 1, 9 - slot, value >> (64 - shift));
    }
    const int n = used(sum);
    if (!n) return 0;
    const int octave = (64 * (n - 1) + 63 - __builtin_clzll(sum[n - 1])) / 2;
    int bit = 2 * octave - 14;
    Limb top;
    if (bit < 0) top = sum[0] << -bit;
    else {
        top = sum[bit / 64] >> (bit % 64);
        if (bit % 64) top |= sum[bit / 64 + 1] << (64 - bit % 64);
    }
    int m = int(std::sqrt(double(top)));
    while (Limb(m * m) > top) --m;
    while (Limb((m + 1) * (m + 1)) <= top) ++m;
    if (octave > 264 || m < 128 || m > 255) throw std::logic_error("BF16 scale outside format");
    return uint16_t(1 + 128 * octave + m - 128);
}

// A block that spans too many BF16 exponents for the archived int64 fast
// kernel uses exact GMP integers. Enumerate all Golay words in reference
// order, with three byte summaries per word and no floating-point rounding.
struct WideChoice { mpz_class distance, penalty; int y, parity, step; };
struct WideByte { mpz_class distance, penalty; int parity = 0; };
void wide_block(const uint16_t *words, int size, int mantissa, int exponent, int16_t *point) {
    const bool leech = size == 24;
    int bits = 0;
    for (int i = 0; i < size; ++i) {
        int w = words[i] & 32767;
        if (w) bits = std::max(bits, exponent - 15 - (std::max(1, w >> 7) - 134));
    }
    mpz_class d = mpz_class(111 * mantissa) << bits;
    std::array<mpz_class, 24> x;
    for (int i = 0; i < size; ++i) {
        int w = words[i] & 32767;
        if (!w) continue;
        const int shift = std::max(1, w >> 7) - 134 + 15 - exponent + bits;
        x[i] = mpz_class((w & 127) + ((w >> 7) ? 128 : 0)) << shift;
        if (words[i] & 32768) x[i] = -x[i];
    }
    if (leech) {
        d *= 2;
        for (int i = 0; i < size; i += 2) {
            mpz_class a = x[i], b = x[i + 1];
            x[i] = a + b;
            x[i + 1] = a - b;
        }
    }
    mpz_class best, divisor = 4 * d;
    int answer[24]{};
    bool have_best = false;
    const std::vector<uint32_t> singleton{0};
    const auto &words_to_try = leech ? index().golay : singleton;
    for (int odd = 0; odd <= 1; ++odd) {
        WideChoice options[24][2];
        for (int i = 0; i < size; ++i) for (int bit = 0; bit < (leech ? 2 : 1); ++bit) {
            int residue = (leech ? odd : 2 * odd) + 2 * bit;
            mpz_class numerator = x[i] + (2 - residue) * d, q;
            mpz_fdiv_q(q.get_mpz_t(), numerator.get_mpz_t(), divisor.get_mpz_t());
            int t = int(q.get_si()), y = residue + 4 * t;
            mpz_class r = x[i] - d * y;
            options[i][bit] = {r * r, 16 * d * d - 8 * d * abs(r), y, t & 1, r > 0 ? 4 : -4};
        }
        std::array<std::array<WideByte, 256>, 3> table;
        for (int block = 0; block < size / 8; ++block)
            for (int mask = 0; mask < (leech ? 256 : 1); ++mask) {
                auto &entry = table[block][mask];
                for (int j = 0; j < 8; ++j) {
                    const auto &c = options[8 * block + j][(mask >> j) & 1];
                    entry.distance += c.distance;
                    entry.parity ^= c.parity;
                    if (!j || c.penalty < entry.penalty) entry.penalty = c.penalty;
                }
            }
        for (auto word : words_to_try) {
            const auto &a = table[0][word & 255];
            mpz_class value = a.distance;
            const mpz_class *penalty = &a.penalty;
            int flip = a.parity ^ (leech ? odd : 0);
            for (int block = 1; block < size / 8; ++block) {
                const auto &other = table[block][(word >> (8 * block)) & 255];
                value += other.distance;
                if (other.penalty < *penalty) penalty = &other.penalty;
                flip ^= other.parity;
            }
            if (flip) value += *penalty;
            if (have_best && value >= best) continue;
            have_best = true;
            best = value;
            int first = -1;
            for (int i = 0; i < size; ++i) {
                const auto &c = options[i][(word >> i) & 1];
                answer[i] = c.y;
                if (flip && first < 0 && c.penalty == *penalty) first = i;
            }
            if (flip) answer[first] += options[first][(word >> first) & 1].step;
        }
    }
    if (leech) {
        for (int i = 0; i < size; i += 2) {
            point[i] = answer[i] + answer[i + 1];
            point[i + 1] = answer[i] - answer[i + 1];
        }
    } else {
        std::copy_n(answer, size, point);
    }
}

void put_rank(uint8_t *out, const Big &rank) {
    for (int j = 0; j < 77; ++j) out[j] = uint8_t(rank[j / 8] >> (8 * (j % 8)));
}
uint16_t unpack(const uint8_t *row, int16_t *points) {
    uint16_t code = uint16_t(row[0]) | (uint16_t(row[1]) << 8);
    Big rank{};
    for (int j = 0; j < 77; ++j) rank[j / 8] |= Limb(row[2 + j]) << (8 * (j % 8));
    if (!code) {
        if (used(rank)) throw std::invalid_argument("noncanonical zero record");
        std::fill_n(points, width, 0);
        return 0;
    }
    if (code > 265 * 128) throw std::invalid_argument("invalid lattice scale");
    const auto &table = index();
    if (mpn_cmp(rank.data(), table.product[0].suffix[limit].data(), 10) >= 0)
        throw std::invalid_argument("rank outside lattice ball");
    table.traverse<false>(rank, points);
    return code;
}
bool closest(const uint16_t *words, uint16_t &code, int16_t *points) {
    code = scale(words);
    if (!code) {
        std::fill_n(points, width, 0);
        return false;
    }
    uint8_t wide = 0;
    represented_points(words, &code, 1, points, &wide);
    if (wide) {
        int m = 128 + (code - 1) % 128, e = (code - 1) / 128 - 140;
        for (int j = 0; j < width; j += 24)
            wide_block(words + j, std::min(24, width - j), m, e, points + j);
    }
    return wide;
}
bool pack(const uint16_t *words, uint8_t *row) {
    uint16_t code;
    int16_t points[width];
    bool wide = closest(words, code, points);
    if (!code) {
        std::memset(row, 0, bytes);
        return false;
    }
    Big rank{};
    index().traverse<true>(rank, points);
    row[0] = uint8_t(code);
    row[1] = uint8_t(code >> 8);
    put_rank(row + 2, rank);
    return wide;
}
void decode(const uint8_t *row, double *out) {
    int16_t points[width];
    const int code = unpack(row, points);
    if (!code) { std::fill_n(out, width, 0.); return; }
    const double scale = std::ldexp(double(111 * (128 + (code - 1) % 128)), (code - 1) / 128 - 155);
    for (int i = 0; i < width; ++i) out[i] = scale * points[i];
}
void bf16_values(const uint16_t *row, double *out) {
    for (int i = 0; i < width; ++i) {
        uint32_t bits = uint32_t(row[i]) << 16;
        float f;
        std::memcpy(&f, &bits, sizeof(f));
        out[i] = f;
    }
}
template<class Source, class Expand>
void weighted(const Source *input, size_t rows, int step, const double *weights, double *out, Expand expand) {
    std::fill_n(out, heads * width, 0.);
    double row[width];
    for (size_t j = 0; j < rows; ++j) {
        expand(input + j * step, row);
        for (int h = 0; h < heads; ++h) {
            const double weight = weights[j * heads + h];
            for (int i = 0; i < width; ++i) out[h * width + i] += weight * row[i];
        }
    }
}

thread_local const char *error = "";
template<class F> int guarded(F f) {
    static thread_local std::string message;
    try { f(); error = ""; return 0; }
    catch (const std::exception &e) { message = e.what(); error = message.c_str(); return 1; }
}
} // namespace

extern "C" {
const char *kv79_error() { return error; }
const char *kv79_compiler() { return __VERSION__; }
const char *kv79_gmp() { return gmp_version; }
int kv79_stride() { return stride; }
int kv79_prepare(size_t *table_bytes, uint8_t *cardinality) {
    return guarded([&] {
        const auto &table = index();
        *table_bytes = table.table_bytes;
        put_rank(cardinality, table.product[0].suffix[limit]);
    });
}
int kv79_pack(const uint16_t *words, size_t rows, uint8_t *out, size_t *wide) {
    return guarded([&] {
        *wide = 0;
        for (size_t i = 0; i < rows; ++i) *wide += pack(words + width * i, out + bytes * i);
    });
}
int kv79_decode(const uint8_t *payload, size_t rows, double *out) {
    return guarded([&] {
        for (size_t i = 0; i < rows; ++i) decode(payload + bytes * i, out + width * i);
    });
}
// Reusable append and transcode interfaces for formats that preserve the same
// exact points but store a different representation of their coordinates.
int kv79_closest_points(const uint16_t *words, size_t rows, uint16_t *codes, int16_t *points) {
    return guarded([&] {
        for (size_t i = 0; i < rows; ++i) closest(words + width * i, codes[i], points + width * i);
    });
}
int kv79_read_points(const uint8_t *payload, size_t rows, uint16_t *codes, int16_t *points) {
    return guarded([&] {
        for (size_t i = 0; i < rows; ++i) codes[i] = unpack(payload + bytes * i, points + width * i);
    });
}
int kv79_rerank(const uint8_t *payload, size_t rows, uint8_t *out) {
    return guarded([&] {
        for (size_t i = 0; i < rows; ++i) {
            const uint8_t *row = payload + bytes * i;
            int16_t points[width];
            unpack(row, points);
            Big rank{};
            index().traverse<true>(rank, points);
            out[bytes * i] = row[0];
            out[bytes * i + 1] = row[1];
            put_rank(out + bytes * i + 2, rank);
        }
    });
}
int kv79_weighted_lattice(const uint8_t *payload, size_t rows, const double *weights, double *out) {
    return guarded([&] { weighted(payload, rows, bytes, weights, out, decode); });
}
int kv79_weighted_bf16(const uint16_t *words, size_t rows, const double *weights, double *out) {
    return guarded([&] { weighted(words, rows, width, weights, out, bf16_values); });
}
int kv79_weighted_decoded(const double *values, size_t rows, const double *weights, double *out) {
    return guarded([&] {
        weighted(values, rows, width, weights, out, [](const double *r, double *d) { std::copy_n(r, width, d); });
    });
}
}

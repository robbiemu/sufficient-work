// Reference append and decode kernels for the packed 66-byte E8 value rows.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace {
constexpr int block_width = 8;
constexpr int blocks = 16;
constexpr int row_words = 33;
constexpr int scale_min_exponent = -160;
constexpr int scale_words = 320 * 128;
using Point = std::array<int, block_width>;

double scale_from_word(uint16_t word) {
    if (!word) return 0.0;
    const int code = word - 1;
    return std::ldexp(128 + code % 128, scale_min_exponent + code / 128 - 7);
}

struct Nearest {
    Point coordinates;
    double error;
};

Nearest nearest_parity(const double* block, int coset, int lower, int upper) {
    Nearest answer{};
    int parity = 0;
    double best_cost = std::numeric_limits<double>::infinity();
    int best_index = 0;
    int best_delta = 0;
    for (int index = 0; index < block_width; ++index) {
        const double target = block[index] - 0.5 * coset;
        const int coord = static_cast<int>(std::floor(std::clamp(target + 0.5, double(lower), double(upper))));
        const double residual = target - coord;
        const int step = coord == upper || (coord != lower && residual < 0.0) ? -1 : 1;
        const double cost = 1.0 - 2.0 * step * residual;
        if (cost < best_cost) {
            best_cost = cost;
            best_index = index;
            best_delta = step;
        }
        answer.error += residual * residual;
        answer.coordinates[index] = coord;
        parity ^= coord & 1;
    }
    if (parity) {
        answer.coordinates[best_index] += best_delta;
        answer.error += best_cost;
    }
    return answer;
}

uint32_t box_word(const double* block) {
    const auto integer = nearest_parity(block, 0, -8, 7);
    const auto half = nearest_parity(block, 1, -8, 7);
    // Binary64 distances can tie even when the exact distances differ.
    const int coset = half.error < integer.error;
    const auto& point = coset ? half.coordinates : integer.coordinates;
    uint32_t word = uint32_t(coset) << 31;
    for (int index = 0; index < 7; ++index) {
        word |= uint32_t(point[index] + 8) << (4 * index);
    }
    return word | (uint32_t((point[7] + 8) >> 1) << 28);
}

int shell_index(const Point& doubled, int coset, const int32_t* arrangement) {
    unsigned key = unsigned(coset) << 16;
    unsigned signs = 0;
    int sign_bit = 0;
    for (int index = 0; index < block_width; ++index) {
        const unsigned magnitude = std::abs(doubled[index]) / 2;
        if (magnitude >= 4) return -1;
        key |= magnitude << (2 * index);
        if ((coset && index < 7) || (!coset && magnitude != 0)) {
            signs |= unsigned(doubled[index] < 0) << sign_bit++;
        }
    }
    const int base = arrangement[key];
    return base < 0 ? -1 : base + int(signs);
}

int shell_word(const double* block, const int32_t* arrangement, const int8_t* patterns, int pattern_count) {
    // The wider parity box covers every table point. If its binary64 winner
    // is absent from the table, scan the magnitude orbits.
    const auto integer = nearest_parity(block, 0, -5, 5);
    const auto half = nearest_parity(block, 1, -5, 5);
    const int coset = half.error < integer.error;
    const auto& coordinates = coset ? half.coordinates : integer.coordinates;
    Point doubled{};
    for (int i = 0; i < block_width; ++i) doubled[i] = 2 * coordinates[i] + coset;
    const int direct = shell_index(doubled, coset, arrangement);
    if (direct >= 0) return direct;

    // For each magnitude orbit the rearrangement inequality gives the best
    // absolute-coordinate ordering. An odd half-coset sign mismatch flips
    // the smallest coordinate at the smallest candidate magnitude.
    std::array<int, block_width> order{};
    int sign_parity = 0;
    for (int i = 0; i < block_width; ++i) {
        const double mag = std::abs(block[i]);
        int j = i;
        while (j > 0 && mag > std::abs(block[order[j - 1]])) {
            order[j] = order[j - 1];
            --j;
        }
        order[j] = i;
        sign_parity ^= std::signbit(block[i]);
    }
    std::array<double, block_width> sorted{};
    for (int i = 0; i < block_width; ++i) sorted[i] = std::abs(block[order[i]]);

    const int8_t* best = patterns;
    double best_score = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < pattern_count; ++i) {
        const auto* pattern = patterns + 10 * i;
        double dot = 0.0;
        for (int j = 0; j < block_width; ++j) dot += sorted[j] * pattern[j];
        if ((pattern[0] & 1) && pattern[9] != sign_parity) {
            dot -= 2.0 * sorted[7] * pattern[7];
        }
        const double score = dot - pattern[8];
        if (score > best_score) {
            best_score = score;
            best = pattern;
        }
    }
    const bool flip = (best[0] & 1) && best[9] != sign_parity;
    for (int i = 0; i < block_width; ++i) {
        const bool negative = std::signbit(block[order[i]]) ^ (i == 7 && flip);
        doubled[order[i]] = negative ? -best[i] : best[i];
    }
    return shell_index(doubled, best[0] & 1, arrangement);
}

template<class Body>
bool encode(const double* source, const double* scales, uint32_t* output, size_t rows, Body body) {
    for (size_t row = 0; row < rows; ++row) {
        const double scale = scales[row];
        for (int block = 0; block < blocks; ++block) {
            uint32_t word = 0;
            if (scale) {
                std::array<double, block_width> normalized{};
                for (int i = 0; i < block_width; ++i) {
                    normalized[i] = source[block_width * block + i] / scale;
                }
                if (!body(normalized, word)) return false;
            }
            output[block] = word;
        }
        source += block_width * blocks;
        output += blocks;
    }
    return true;
}

template<class Body>
bool decode(const uint16_t* source, double* output, size_t rows, Body body) {
    for (size_t row = 0; row < rows; ++row) {
        if (source[0] > scale_words) return false;
        const double scale = 0.5 * scale_from_word(source[0]);
        for (int block = 0; block < blocks; ++block) {
            const uint16_t low = source[2 * block + 1];
            const uint16_t high = source[2 * block + 2];
            if (!body(low, high, scale, output + block_width * block)) return false;
        }
        source += row_words;
        output += block_width * blocks;
    }
    return true;
}
}  // namespace

extern "C" bool kv_e8_box_encode(const double* source, const double* scales, uint32_t* output, size_t rows) {
    return encode(source, scales, output, rows, [](const auto& point, uint32_t& word) {
        word = box_word(point.data());
        return true;
    });
}

extern "C" bool kv_e8_shell_encode(const double* source, const double* scales, uint32_t* output, size_t rows,
                                  const int32_t* arrangement, const int8_t* patterns, int pattern_count,
                                  const int8_t* table, int ratio) {
    return encode(source, scales, output, rows, [&](const auto& point, uint32_t& word) {
        std::array<double, block_width> coarse_point{};
        for (int i = 0; i < block_width; ++i) coarse_point[i] = point[i] / ratio;
        const int coarse = shell_word(coarse_point.data(), arrangement, patterns, pattern_count);
        if (coarse < 0) return false;
        std::array<double, block_width> residual{};
        for (int i = 0; i < block_width; ++i) residual[i] = point[i] - 0.5 * ratio * table[coarse * block_width + i];
        const int fine = shell_word(residual.data(), arrangement, patterns, pattern_count);
        if (fine < 0) return false;
        word = uint32_t(coarse) | (uint32_t(fine) << 16);
        return true;
    });
}

extern "C" bool kv_e8_box_decode(const uint16_t* source, double* output, size_t rows) {
    return decode(source, output, rows, [](uint16_t low, uint16_t high, double scale, double* result) {
        const uint32_t word = uint32_t(low) | (uint32_t(high) << 16);
        const int coset = word >> 31;
        int parity = 0;
        for (int i = 0; i < 7; ++i) {
            const int field = (word >> (4 * i)) & 15;
            parity ^= field & 1;
            result[i] = scale * (2 * (field - 8) + coset);
        }
        const int last = ((word >> 28) & 7) * 2 + parity;
        result[7] = scale * (2 * (last - 8) + coset);
        return true;
    });
}

extern "C" bool kv_e8_shell_decode(const uint16_t* source, double* output, size_t rows,
                                  const int8_t* table, int codewords, int ratio) {
    return decode(source, output, rows, [&](uint16_t low, uint16_t high, double scale, double* result) {
        if (low >= codewords || high >= codewords) return false;
        for (int i = 0; i < block_width; ++i) {
            result[i] = scale * (ratio * table[low * block_width + i] + table[high * block_width + i]);
        }
        return true;
    });
}

extern "C" void kv_short_hadamard(const double* source, const int8_t* signs, double* output, size_t rows,
                                  bool inverse) {
    constexpr int width = block_width * blocks;
    for (size_t row = 0; row < rows; ++row) {
        for (int i = 0; i < width; ++i) output[i] = inverse ? source[i] : source[i] * signs[i];
        for (int step = 1; step < width; step *= 2) {
            for (int block = 0; block < width; block += 2 * step) {
                for (int i = block; i < block + step; ++i) {
                    const double left = output[i];
                    const double right = output[i + step];
                    output[i] = left + right;
                    output[i + step] = left - right;
                }
            }
        }
        for (int i = 0; i < width; ++i) output[i] *= inverse ? signs[i] / 16.0 : 0.125;
        source += width;
        output += width;
    }
}

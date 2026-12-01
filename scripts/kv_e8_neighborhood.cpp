// Append-side shortlist for the existing packed 66-byte E8 decoder.
#include "kv_e8_short_native.cpp"

namespace {
constexpr int root_count = 240;

std::array<Point, root_count> e8_roots() {
    std::array<Point, root_count> result{};
    int size = 0;
    for (int i = 0; i < block_width; ++i) {
        for (int j = i + 1; j < block_width; ++j) {
            for (int left : {-2, 2}) {
                for (int right : {-2, 2}) {
                    result[size][i] = left;
                    result[size++][j] = right;
                }
            }
        }
    }
    for (int signs = 0; signs < (1 << block_width); ++signs) {
        Point root{};
        int sum = 0;
        for (int i = 0; i < block_width; ++i) {
            root[i] = signs & (1 << i) ? -1 : 1;
            sum += root[i];
        }
        if (sum % 4 == 0) result[size++] = root;
    }
    return result;
}

struct RankedNeighbor {
    double error = std::numeric_limits<double>::infinity();
    int rank = -1;
};

bool precedes(const RankedNeighbor& left, const RankedNeighbor& right) {
    return left.error < right.error || (left.error == right.error && left.rank < right.rank);
}
}  // namespace

extern "C" bool kv_e8_shell_neighbors(const int32_t* arrangement, const int8_t* table, int codewords,
                                      uint16_t* neighbors, uint8_t* counts) {
    const auto roots = e8_roots();
    for (int rank = 0; rank < codewords; ++rank) {
        const auto* origin = table + rank * block_width;
        uint8_t count = 0;
        for (const auto& root : roots) {
            Point point{};
            for (int i = 0; i < block_width; ++i) point[i] = origin[i] + root[i];
            const int other = shell_index(point, point[0] & 1, arrangement);
            if (other < 0) continue;
            if (other >= codewords
                    || !std::equal(point.begin(), point.end(), table + other * block_width)) {
                return false;
            }
            neighbors[rank * root_count + count++] = uint16_t(other);
        }
        counts[rank] = count;
    }
    return true;
}

extern "C" bool kv_e8_neighborhood_encode(const double* source, const double* scales, uint32_t* output,
                                          size_t rows, const int32_t* arrangement, const int8_t* patterns,
                                          int pattern_count, const int8_t* table, int ratio,
                                          const uint16_t* neighbors, const uint8_t* counts) {
    return encode(source, scales, output, rows, [&](const auto& point, uint32_t& word) {
        std::array<double, block_width> coarse_point{};
        for (int i = 0; i < block_width; ++i) coarse_point[i] = point[i] / ratio;
        const int greedy = shell_word(coarse_point.data(), arrangement, patterns, pattern_count);
        if (greedy < 0) return false;

        std::array<RankedNeighbor, 3> shortlist{};
        for (int j = 0; j < counts[greedy]; ++j) {
            const int rank = neighbors[greedy * root_count + j];
            const auto* candidate = table + rank * block_width;
            double error = 0.0;
            for (int i = 0; i < block_width; ++i) {
                const double delta = coarse_point[i] - 0.5 * candidate[i];
                error += delta * delta;
            }
            RankedNeighbor other{error, rank};
            for (auto& item : shortlist) {
                if (precedes(other, item)) std::swap(other, item);
            }
        }

        auto choose_fine = [&](int coarse, double& best_error) {
            const auto* coarse_code = table + coarse * block_width;
            std::array<double, block_width> residual{};
            for (int i = 0; i < block_width; ++i) residual[i] = point[i] - 0.5 * ratio * coarse_code[i];
            const int fine = shell_word(residual.data(), arrangement, patterns, pattern_count);
            if (fine < 0) return false;
            const auto* fine_code = table + fine * block_width;
            double error = 0.0;
            for (int i = 0; i < block_width; ++i) {
                const double delta = point[i] - 0.5 * (ratio * coarse_code[i] + fine_code[i]);
                error += delta * delta;
            }
            if (error < best_error) {
                best_error = error;
                word = uint32_t(coarse) | (uint32_t(fine) << 16);
            }
            return true;
        };

        double best_error = std::numeric_limits<double>::infinity();
        if (!choose_fine(greedy, best_error)) return false;
        for (const auto& item : shortlist) {
            if (item.rank >= 0 && !choose_fine(item.rank, best_error)) return false;
        }
        return true;
    });
}

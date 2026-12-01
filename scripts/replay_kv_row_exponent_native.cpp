#include <algorithm>
#include <arm_neon.h>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int WIDTH = 128;
constexpr int HEADS = 6;
using Clock = std::chrono::steady_clock;

template <typename T>
void read(std::ifstream &input, T *destination, std::size_t count) {
    input.read(reinterpret_cast<char *>(destination), count * sizeof(T));
    if (!input) throw std::runtime_error("truncated fixture");
}

struct RowExp4 {
    std::vector<uint8_t> anchor;
    std::vector<uint8_t> sign_fraction;
    std::vector<uint8_t> delta;
    std::vector<uint8_t> exceptions;

    RowExp4(std::size_t n, std::size_t capacity)
        : anchor(n), sign_fraction(n * WIDTH), delta(n * WIDTH / 2), exceptions(capacity) {}
};

struct RawReader {
    const uint16_t *raw;
    inline uint16x8x2_t next(std::size_t row, int column) {
        const auto *start = raw + row * WIDTH + column;
        return {{vld1q_u16(start), vld1q_u16(start + 8)}};
    }
};

struct ExpReader {
    const RowExp4 &coded;
    const uint8_t *escape = coded.exceptions.data();

    inline uint16x8x2_t next(std::size_t row, int column) {
        auto nibbles = vld1_u8(coded.delta.data() + (row * WIDTH + column) / 2);
        auto even = vand_u8(nibbles, vdup_n_u8(15));
        auto odd = vshr_n_u8(nibbles, 4);
        auto fields = vzip_u8(even, odd);
        auto delta = vcombine_u8(fields.val[0], fields.val[1]);
        auto exp = vsubq_u8(vdupq_n_u8(coded.anchor[row]), delta);
        if (vmaxvq_u8(delta) == 15) [[unlikely]] {
            alignas(16) uint8_t local_exp[16];
            vst1q_u8(local_exp, exp);
            auto matches = vceqq_u8(delta, vdupq_n_u8(15));
            auto nibbles = vshrn_n_u16(vreinterpretq_u16_u8(matches), 4);
            uint64_t indices = vget_lane_u64(vreinterpret_u64_u8(nibbles), 0);
            while (indices) {
                int first = std::countr_zero(indices);
                local_exp[first / 4] = *escape++;
                indices &= ~(uint64_t(15) << first);
            }
            exp = vld1q_u8(local_exp);
        }
        auto sf = vld1q_u8(coded.sign_fraction.data() + row * WIDTH + column);
        auto low = vsliq_n_u8(sf, exp, 7);
        auto high = vsriq_n_u8(sf, exp, 1);
        return {{vreinterpretq_u16_u8(vzip1q_u8(low, high)),
                 vreinterpretq_u16_u8(vzip2q_u8(low, high))}};
    }
};

static inline float32x4_t floats(uint16x4_t words) {
    return vreinterpretq_f32_u32(vshll_n_u16(words, 16));
}

template <typename Reader>
__attribute__((noinline))
void scores_f32(Reader reader, std::size_t count, const float *q, float *output) {
    for (std::size_t row = 0; row < count; ++row) {
        float32x4_t acc[HEADS];
        #pragma clang loop unroll(full)
        for (int head = 0; head < HEADS; ++head) acc[head] = vdupq_n_f32(0);
        for (int column = 0; column < WIDTH; column += 16) {
            auto words = reader.next(row, column);
            auto a = floats(vget_low_u16(words.val[0]));
            auto b = floats(vget_high_u16(words.val[0]));
            auto c = floats(vget_low_u16(words.val[1]));
            auto d = floats(vget_high_u16(words.val[1]));
            #pragma clang loop unroll(full)
            for (int head = 0; head < HEADS; ++head) {
                auto s = q + head * WIDTH + column;
                auto sum = acc[head];
                sum = vfmaq_f32(sum, a, vld1q_f32(s));
                sum = vfmaq_f32(sum, b, vld1q_f32(s + 4));
                sum = vfmaq_f32(sum, c, vld1q_f32(s + 8));
                acc[head] = vfmaq_f32(sum, d, vld1q_f32(s + 12));
            }
        }
        #pragma clang loop unroll(full)
        for (int head = 0; head < HEADS; ++head) output[row * HEADS + head] = vaddvq_f32(acc[head]);
    }
}

template <typename Reader>
__attribute__((noinline))
void scores_f64(Reader reader, std::size_t count, const double *q, double *output) {
    for (std::size_t row = 0; row < count; ++row) {
        float64x2_t acc[HEADS];
        #pragma clang loop unroll(full)
        for (int head = 0; head < HEADS; ++head) acc[head] = vdupq_n_f64(0);
        for (int column = 0; column < WIDTH; column += 16) {
            auto words = reader.next(row, column);
            float32x4_t decoded[] = {floats(vget_low_u16(words.val[0])),
                                    floats(vget_high_u16(words.val[0])),
                                    floats(vget_low_u16(words.val[1])),
                                    floats(vget_high_u16(words.val[1]))};
            #pragma clang loop unroll(full)
            for (int lane = 0; lane < 4; ++lane) {
                auto low = vcvt_f64_f32(vget_low_f32(decoded[lane]));
                auto high = vcvt_high_f64_f32(decoded[lane]);
                #pragma clang loop unroll(full)
                for (int head = 0; head < HEADS; ++head) {
                    auto s = q + head * WIDTH + column + 4 * lane;
                    auto sum = vfmaq_f64(acc[head], low, vld1q_f64(s));
                    acc[head] = vfmaq_f64(sum, high, vld1q_f64(s + 2));
                }
            }
        }
        #pragma clang loop unroll(full)
        for (int head = 0; head < HEADS; ++head) output[row * HEADS + head] = vaddvq_f64(acc[head]);
    }
}

__attribute__((noinline))
std::size_t append_exp4(const uint16_t *raw, std::size_t count, RowExp4 &coded) {
    auto *escape = coded.exceptions.data();
    for (std::size_t row = 0; row < count; ++row) {
        uint8_t exponent_row[WIDTH];
        auto top = vdupq_n_u8(0);
        for (int col = 0; col < WIDTH; col += 16) {
            auto a = vld1q_u16(raw + row * WIDTH + col);
            auto b = vld1q_u16(raw + row * WIDTH + col + 8);
            auto e = vcombine_u8(vshrn_n_u16(a, 7), vshrn_n_u16(b, 7));
            auto sign = vandq_u8(vcombine_u8(vshrn_n_u16(a, 8), vshrn_n_u16(b, 8)), vdupq_n_u8(128));
            auto frac = vandq_u8(vcombine_u8(vmovn_u16(a), vmovn_u16(b)), vdupq_n_u8(127));
            top = vmaxq_u8(top, e);
            vst1q_u8(exponent_row + col, e);
            vst1q_u8(coded.sign_fraction.data() + row * WIDTH + col, vorrq_u8(sign, frac));
        }
        uint8_t anchor = vmaxvq_u8(top);
        coded.anchor[row] = anchor;
        for (int col = 0; col < WIDTH; col += 16) {
            auto exp = vld1q_u8(exponent_row + col);
            auto field = vminq_u8(vsubq_u8(vdupq_n_u8(anchor), exp), vdupq_n_u8(15));
            auto even = vget_low_u8(vuzp1q_u8(field, field));
            auto odd = vget_low_u8(vuzp2q_u8(field, field));
            vst1_u8(coded.delta.data() + (row * WIDTH + col) / 2, vorr_u8(even, vshl_n_u8(odd, 4)));
            if (vmaxvq_u8(field) == 15) [[unlikely]] {
                uint8_t local_fields[16];
                vst1q_u8(local_fields, field);
                for (int k = 0; k < 16; ++k) if (local_fields[k] == 15) *escape++ = exponent_row[col + k];
            }
        }
    }
    return escape - coded.exceptions.data();
}

volatile uint64_t consumed;

void sweep(const std::vector<uint64_t> &eviction) {
    const volatile uint64_t *memory = eviction.data();
    uint64_t sum = 0;
    for (std::size_t i = 0; i < eviction.size(); i += 8) sum += memory[i];
    consumed = sum;
}

template <typename F>
double time_us(F function, const std::vector<uint64_t> &eviction) {
    sweep(eviction);
    auto start = Clock::now();
    function();
    return std::chrono::duration<double, std::micro>(Clock::now() - start).count();
}

template <typename Raw, typename Coded>
void paired(const char *mode, int rounds, Raw raw, Coded coded, const std::vector<uint64_t> &eviction) {
    for (int i = 0; i < 4; ++i) { raw(); coded(); }
    for (int trial = 0; trial < rounds; ++trial) {
        double base, packed;
        if (trial % 2 == 0) {
            base = time_us(raw, eviction);
            packed = time_us(coded, eviction);
        } else {
            packed = time_us(coded, eviction);
            base = time_us(raw, eviction);
        }
        std::cout << mode << ',' << trial << ',' << base << ',' << packed << '\n';
    }
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ifstream input(argv[1], std::ios::binary);
    uint64_t sizes[2];
    read(input, sizes, 2);
    const auto [count, exceptions] = std::pair(sizes[0], sizes[1]);
    std::vector<uint16_t> raw(count * WIDTH);
    uint16_t query[HEADS * WIDTH];
    RowExp4 coded(count, exceptions);
    read(input, raw.data(), raw.size());
    read(input, query, HEADS * WIDTH);
    read(input, coded.anchor.data(), coded.anchor.size());
    read(input, coded.sign_fraction.data(), coded.sign_fraction.size());
    read(input, coded.delta.data(), coded.delta.size());
    read(input, coded.exceptions.data(), coded.exceptions.size());
    auto reader = ExpReader{coded};
    std::vector<uint16_t> reconstructed(raw.size());
    for (std::size_t i = 0; i < count; ++i) {
        for (int j = 0; j < WIDTH; j += 16) {
            auto words = reader.next(i, j);
            vst1q_u16(reconstructed.data() + i * WIDTH + j, words.val[0]);
            vst1q_u16(reconstructed.data() + i * WIDTH + j + 8, words.val[1]);
        }
    }
    if (reconstructed != raw || std::size_t(reader.escape - coded.exceptions.data()) != exceptions)
        throw std::runtime_error("decode differs from exact words");
    RowExp4 built(count, count * WIDTH);
    auto built_escapes = append_exp4(raw.data(), count, built);
    if (built_escapes != exceptions || built.anchor != coded.anchor ||
        built.sign_fraction != coded.sign_fraction || built.delta != coded.delta ||
        !std::equal(coded.exceptions.begin(), coded.exceptions.end(), built.exceptions.begin()))
        throw std::runtime_error("native append differs from constructor reference");

    float q32[HEADS * WIDTH];
    double q64[HEADS * WIDTH];
    for (int i = 0; i < HEADS * WIDTH; ++i) q64[i] = q32[i] = std::bit_cast<float>(uint32_t(query[i]) << 16);
    std::vector<float> raw32(count * HEADS), enc32(count * HEADS);
    std::vector<double> raw64(count * HEADS), enc64(count * HEADS);
    auto raw_f32 = [&] { scores_f32(RawReader{raw.data()}, count, q32, raw32.data()); };
    auto enc_f32 = [&] { scores_f32(ExpReader{coded}, count, q32, enc32.data()); };
    auto raw_f64 = [&] { scores_f64(RawReader{raw.data()}, count, q64, raw64.data()); };
    auto enc_f64 = [&] { scores_f64(ExpReader{coded}, count, q64, enc64.data()); };

    const int rounds = std::stoi(argv[2]);
    const auto bytes = std::size_t(std::stoi(argv[3])) << 20;
    const std::vector<uint64_t> eviction(bytes / sizeof(uint64_t), 7);
    auto raw_append = [&] {
        std::memcpy(reconstructed.data(), raw.data(), raw.size() * sizeof(uint16_t));
        asm volatile("" : : "r"(reconstructed.data()) : "memory");
        consumed = reconstructed[count * WIDTH - 3];
    };
    auto enc_append = [&] { consumed = append_exp4(raw.data(), count, built); };

    paired("scan_f32", rounds, raw_f32, enc_f32, eviction);
    paired("scan_f64", rounds, raw_f64, enc_f64, eviction);
    paired("append", rounds, raw_append, enc_append, eviction);
    if (std::memcmp(raw32.data(), enc32.data(), raw32.size() * sizeof(float)) ||
        std::memcmp(raw64.data(), enc64.data(), raw64.size() * sizeof(double)))
        throw std::runtime_error("dot products differ");
}

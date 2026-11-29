// Compile with clang++ -std=c++17 -O3 -ffp-contract=off (without fast math).
// Input is little-endian binary32, with consecutive groups of 128 post-Walsh values.
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
constexpr const char* backend = "aarch64_neon";
#else
constexpr const char* backend = "scalar";
#endif

constexpr std::size_t width = 128;
constexpr std::size_t code_bytes = width / 2;
constexpr int levels = 7;
constexpr float min_step = std::numeric_limits<float>::denorm_min();
static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);

enum class Accumulate { none, residual, both };

uint8_t pack_pair(int first, int second) {
    return (static_cast<unsigned>(first) & 15) | ((static_cast<unsigned>(second) & 15) << 4);
}

int read_code(const uint8_t* bytes, std::size_t lane) {
    const int nibble = (bytes[lane / 2] >> (4 * (lane % 2))) & 15;
    return nibble < 8 ? nibble : nibble - 16;
}

template <Accumulate Mode, bool Divide>
void scalar_codes(const float* input, float h, float inverse, uint8_t* bytes, float* sse, float* energy) {
    const auto code = [h, inverse](float value) {
        const float normalized = Divide ? value / h : value * inverse;
        return static_cast<int>(std::clamp(std::nearbyint(normalized), -7.0f, 7.0f));
    };
    float sum = 0, norm = 0;
    for (std::size_t j = 0; j < width; j += 2) {
        const int first = code(input[j]);
        const int second = code(input[j + 1]);
        bytes[j / 2] = pack_pair(first, second);
        if constexpr (Mode != Accumulate::none) {
            const float a = std::fma(-h, static_cast<float>(first), input[j]);
            const float b = std::fma(-h, static_cast<float>(second), input[j + 1]);
            sum = std::fma(b, b, std::fma(a, a, sum));
        }
        if constexpr (Mode == Accumulate::both) {
            norm = std::fma(input[j + 1], input[j + 1], std::fma(input[j], input[j], norm));
        }
    }
    if constexpr (Mode != Accumulate::none) *sse = sum;
    if constexpr (Mode == Accumulate::both) *energy = norm;
}

#if defined(__aarch64__) && defined(__ARM_NEON)
float peak_abs(const float* input) {
    auto a = vdupq_n_f32(0), b = a, c = a, d = a;
    for (std::size_t j = 0; j < width; j += 16) {
        a = vmaxq_f32(a, vabsq_f32(vld1q_f32(input + j)));
        b = vmaxq_f32(b, vabsq_f32(vld1q_f32(input + j + 4)));
        c = vmaxq_f32(c, vabsq_f32(vld1q_f32(input + j + 8)));
        d = vmaxq_f32(d, vabsq_f32(vld1q_f32(input + j + 12)));
    }
    return vmaxvq_f32(vmaxq_f32(vmaxq_f32(a, b), vmaxq_f32(c, d)));
}

template <Accumulate Mode>
int32x4_t neon_quartet(float32x4_t values, float inverse, float h, float32x4_t& sum, float32x4_t& norm) {
    auto q = vcvtnq_s32_f32(vmulq_n_f32(values, inverse));
    if constexpr (Mode != Accumulate::none) {
        q = vmaxq_s32(vdupq_n_s32(-levels), vminq_s32(vdupq_n_s32(levels), q));
        const auto residual = vfmsq_n_f32(values, vcvtq_f32_s32(q), h);
        sum = vfmaq_f32(sum, residual, residual);
    }
    if constexpr (Mode == Accumulate::both) norm = vfmaq_f32(norm, values, values);
    return q;
}

template <Accumulate Mode>
void fast_codes(const float* input, float h, float inverse, uint8_t* bytes, float* sse, float* energy) {
    auto ss0 = vdupq_n_f32(0), ss1 = ss0, ss2 = ss0, ss3 = ss0;
    auto nn0 = ss0, nn1 = ss0, nn2 = ss0, nn3 = ss0;
    for (std::size_t j = 0; j < width; j += 16) {
        const auto q0 = neon_quartet<Mode>(vld1q_f32(input + j), inverse, h, ss0, nn0);
        const auto q1 = neon_quartet<Mode>(vld1q_f32(input + j + 4), inverse, h, ss1, nn1);
        const auto q2 = neon_quartet<Mode>(vld1q_f32(input + j + 8), inverse, h, ss2, nn2);
        const auto q3 = neon_quartet<Mode>(vld1q_f32(input + j + 12), inverse, h, ss3, nn3);
        const auto first = vqmovn_high_s32(vqmovn_s32(q0), q1);
        const auto second = vqmovn_high_s32(vqmovn_s32(q2), q3);
        auto signed_bytes = vqmovn_high_s16(vqmovn_s16(first), second);
        if constexpr (Mode == Accumulate::none) {
            signed_bytes = vmaxq_s8(vdupq_n_s8(-levels), vminq_s8(vdupq_n_s8(levels), signed_bytes));
        }
        const auto nibbles = vandq_u8(vreinterpretq_u8_s8(signed_bytes), vdupq_n_u8(15));
        const auto lo = vget_low_u8(nibbles), hi = vget_high_u8(nibbles);
        vst1_u8(bytes + j / 2, vsli_n_u8(vuzp1_u8(lo, hi), vuzp2_u8(lo, hi), 4));
    }
    if constexpr (Mode != Accumulate::none) {
        *sse = vaddvq_f32(vaddq_f32(vaddq_f32(ss0, ss1), vaddq_f32(ss2, ss3)));
    }
    if constexpr (Mode == Accumulate::both) {
        *energy = vaddvq_f32(vaddq_f32(vaddq_f32(nn0, nn1), vaddq_f32(nn2, nn3)));
    }
}
#else
float peak_abs(const float* input) {
    float peak = 0;
    for (std::size_t j = 0; j < width; ++j) peak = std::max(peak, std::abs(input[j]));
    return peak;
}

template <Accumulate Mode>
void fast_codes(const float* input, float h, float inverse, uint8_t* bytes, float* sse, float* energy) {
    scalar_codes<Mode, false>(input, h, inverse, bytes, sse, energy);
}
#endif

using Pack = void (*)(const float*, std::size_t, float, float*, uint8_t*, float*, float*);

template <Accumulate Mode>
[[gnu::noinline]] void pack(const float* input, std::size_t groups, float factor,
                           float* scales, uint8_t* codes, float* sse, float* energy) {
    for (std::size_t i = 0; i < groups; ++i) {
        const float* group = input + i * width;
        uint8_t* bytes = codes + i * code_bytes;
        float* residual_score = nullptr;
        float* input_score = nullptr;
        if constexpr (Mode != Accumulate::none) residual_score = sse + i;
        if constexpr (Mode == Accumulate::both) input_score = energy + i;
        const float peak = peak_abs(group);
        const float h = peak * factor;
        if (h > 0x1p-128f) {  // The binary32 reciprocal is finite.
            scales[i] = h;
            fast_codes<Mode>(group, h, 1.0f / h, bytes, residual_score, input_score);
        } else if (peak == 0) {
            scales[i] = 0;
            std::fill_n(bytes, code_bytes, uint8_t{0});
            if constexpr (Mode != Accumulate::none) *residual_score = 0;
            if constexpr (Mode == Accumulate::both) *input_score = 0;
        } else {
            scales[i] = std::max(h, min_step);
            scalar_codes<Mode, true>(group, scales[i], 0, bytes, residual_score, input_score);
        }
    }
}

struct Output {
    std::vector<float> scales, sse, energy;
    std::vector<uint8_t> codes;
    explicit Output(std::size_t n) : scales(n), sse(n), energy(n), codes(n * code_bytes) {}
};

// A separate RN-even reference that also works on the binary64 quotient.
int reference_code(double scaled) {
    const double magnitude = std::min(std::abs(scaled), static_cast<double>(levels));
    const int lo = static_cast<int>(magnitude);
    const double remainder = magnitude - lo;
    const int rounded = lo + (remainder > 0.5 || (remainder == 0.5 && lo % 2 != 0));
    return std::signbit(scaled) ? -rounded : rounded;
}

struct Check {
    std::size_t direct_code_differences = 0, ideal_code_differences = 0, tiny_groups = 0;
    double max_sse_relative_error = 0, max_energy_relative_error = 0;
};

double check_score(double got, double expected, std::size_t i) {
    const double tolerance = 8e-6 * expected + width * double(min_step);
    if (std::isinf(got) && expected >= std::numeric_limits<float>::max() - tolerance) return 0;
    if (!std::isfinite(got) || std::abs(got - expected) > tolerance) {
        throw std::runtime_error("score mismatch in group " + std::to_string(i));
    }
    return expected < std::numeric_limits<float>::min() ? 0 : std::abs(got - expected) / expected;
}

Check check(const std::vector<float>& values, double alpha) {
    const std::size_t n = values.size() / width;
    const float factor = static_cast<float>(alpha / levels);
    Output ordinary(n), residual(n), both(n);
    pack<Accumulate::none>(values.data(), n, factor, ordinary.scales.data(), ordinary.codes.data(), nullptr, nullptr);
    pack<Accumulate::residual>(values.data(), n, factor, residual.scales.data(), residual.codes.data(),
                              residual.sse.data(), nullptr);
    pack<Accumulate::both>(values.data(), n, factor, both.scales.data(), both.codes.data(),
                          both.sse.data(), both.energy.data());
    if (ordinary.scales != residual.scales || ordinary.codes != residual.codes ||
        ordinary.scales != both.scales || ordinary.codes != both.codes || residual.sse != both.sse) {
        throw std::runtime_error("the scored pack changed the plain scale or codes");
    }
    Check summary;
    for (std::size_t i = 0; i < n; ++i) {
        const float* group = values.data() + i * width;
        double peak = 0;
        for (std::size_t j = 0; j < width; ++j) peak = std::max(peak, std::abs(double(group[j])));
        const float h = peak == 0 ? 0 : std::max(static_cast<float>(peak * factor), min_step);
        const float inverse = h == 0 ? 0 : static_cast<float>(1.0 / h);
        const auto direct = !std::isfinite(inverse);
        summary.tiny_groups += direct;
        if (ordinary.scales[i] != h || std::signbit(ordinary.scales[i])) {
            throw std::runtime_error("scale mismatch in group " + std::to_string(i));
        }
        double expected_sse = 0, expected_energy = 0;
        for (std::size_t j = 0; j < width; ++j) {
            const double x = group[j];
            const double quotient = h == 0 ? 0 : x / h;
            const float normalized = static_cast<float>(direct ? quotient : x * inverse);
            const int q = reference_code(normalized);
            if (read_code(ordinary.codes.data() + i * code_bytes, j) != q) {
                throw std::runtime_error("code mismatch in group " + std::to_string(i) +
                                         ", lane " + std::to_string(j));
            }
            summary.direct_code_differences += q != reference_code(quotient);
            summary.ideal_code_differences += q != reference_code(peak == 0 ? 0 : x / (peak * (alpha / levels)));
            const double residual = x - q * double(h);
            expected_sse += residual * residual;
            expected_energy += x * x;
        }
        summary.max_sse_relative_error = std::max(summary.max_sse_relative_error,
                                                 check_score(both.sse[i], expected_sse, i));
        summary.max_energy_relative_error = std::max(summary.max_energy_relative_error,
                                                    check_score(both.energy[i], expected_energy, i));
    }
    return summary;
}

void check_edges() {
    std::vector<float> values(4 * width, -0.0f);
    values[width] = 7;
    values[2 * width] = 8;
    for (std::size_t start : {width, 2 * width}) {
        for (int q = 0; q < levels; ++q) {
            const float half = q + 0.5f;
            const float low = std::nextafter(half, 0.0f);
            const float high = std::nextafter(half, 8.0f);
            const std::size_t p = start + 1 + 6 * q;
            values[p] = low;
            values[p + 1] = half;
            values[p + 2] = high;
            values[p + 3] = -low;
            values[p + 4] = -half;
            values[p + 5] = -high;
        }
    }
    values[3 * width] = min_step;
    values[3 * width + 1] = -min_step;
    check(values, 1.0);
    check(values, 0.875);
    for (std::size_t i : {std::size_t{1}, std::size_t{2}}) {
        Output out(1);
        const float factor = i == 1 ? 1.0f / levels : 0.125f;
        pack<Accumulate::none>(values.data() + i * width, 1, factor, out.scales.data(), out.codes.data(),
                               nullptr, nullptr);
        if (out.scales[0] != 1 || read_code(out.codes.data(), 0) != 7) {
            throw std::runtime_error("edge scale or saturated code mismatch");
        }
        for (int q = 0; q < levels; ++q) {
            const int tie = q + q % 2;
            const int expected[] = {q, tie, q + 1, -q, -tie, -q - 1};
            for (std::size_t j = 0; j < 6; ++j) {
                if (read_code(out.codes.data(), 1 + 6 * q + j) != expected[j]) {
                    throw std::runtime_error("binary32 half-step rounding mismatch");
                }
            }
        }
    }
}

std::vector<float> read_groups(const std::string& path) {
    const uint16_t one = 1;
    if (*reinterpret_cast<const uint8_t*>(&one) != 1) throw std::runtime_error("little-endian host required");
    std::ifstream file(path, std::ios::binary | std::ios::ate);
    if (!file) throw std::runtime_error("cannot open input " + path);
    const auto bytes = file.tellg();
    if (bytes <= 0 || bytes % (width * sizeof(float)) != 0) {
        throw std::runtime_error("input must contain whole, nonempty binary32 groups");
    }
    std::vector<float> values(bytes / sizeof(float));
    file.seekg(0);
    file.read(reinterpret_cast<char*>(values.data()), bytes);
    if (!file || !std::all_of(values.begin(), values.end(), [](float v) { return std::isfinite(v); })) {
        throw std::runtime_error("input must contain only finite binary32 values");
    }
    return values;
}

struct Case {
    const char* mode;
    double alpha;
    Pack kernel;
    std::vector<double> elapsed;
};

struct Options {
    bool verify_only = false;
    std::size_t repeats = 21, iterations = 64, groups_per_call = 0;
    std::string file;
    std::vector<double> alphas{1.0};
};

std::size_t positive_integer(const std::string& value) {
    std::size_t end;
    if (value.empty() || value[0] < '1' || value[0] > '9') throw std::runtime_error("expected a positive integer");
    const auto result = std::stoull(value, &end);
    if (end != value.size() || result > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error("expected a positive integer");
    }
    return static_cast<std::size_t>(result);
}

Options parse_options(int argc, char** argv) {
    Options options;
    int i = 1;
    while (i < argc && argv[i][0] == '-') {
        const std::string flag = argv[i++];
        if (flag == "--verify-only") {
            options.verify_only = true;
            continue;
        }
        if (i == argc) throw std::runtime_error("value required for " + flag);
        const auto value = positive_integer(argv[i++]);
        if (flag == "--repeats") options.repeats = value;
        else if (flag == "--iterations") options.iterations = value;
        else if (flag == "--groups-per-call") options.groups_per_call = value;
        else throw std::runtime_error("unknown option " + flag);
    }
    if (i + 1 >= argc) {
        throw std::runtime_error("usage: a4-pack [--verify-only] [--repeats N] [--iterations N] "
                                 "[--groups-per-call N] GROUPS.bin ALPHA [ALPHA ...]");
    }
    options.file = argv[i++];
    for (; i < argc; ++i) {
        std::size_t end;
        const std::string arg = argv[i];
        const double alpha = std::stod(arg, &end);
        if (end != arg.size() || !(alpha <= 1 && static_cast<float>(alpha / levels) > 0)) {
            throw std::runtime_error("alpha must be in (0, 1] with a nonzero binary32 scale factor");
        }
        options.alphas.push_back(alpha);
    }
    return options;
}

double quantile(std::vector<double> values, double fraction) {
    std::sort(values.begin(), values.end());
    const double location = fraction * (values.size() - 1);
    const auto index = static_cast<std::size_t>(location);
    return values[index] + (location - index) * (values[std::min(index + 1, values.size() - 1)] - values[index]);
}

void print_distribution(const std::vector<double>& values) {
    std::cout << "{\"p10\":" << quantile(values, 0.1) << ",\"median\":" << quantile(values, 0.5)
              << ",\"p90\":" << quantile(values, 0.9) << '}';
}

std::vector<Case> benchmark(const std::vector<float>& values, const Options& options) {
    const std::size_t n = values.size() / width;
    const std::size_t chunk = options.groups_per_call;
    Output output(n);
    std::vector<Case> cases{{"absmax", 1.0, pack<Accumulate::none>, {}}};
    for (std::size_t i = 1; i < options.alphas.size(); ++i) {
        const double alpha = options.alphas[i];
        cases.push_back({"fixed_clip", alpha, pack<Accumulate::none>, {}});
        cases.push_back({"fixed_clip_with_sse", alpha, pack<Accumulate::residual>, {}});
        cases.push_back({"fixed_clip_with_both_energies", alpha, pack<Accumulate::both>, {}});
    }
    const auto run = [&](const Case& trial, std::size_t iterations) {
        const float factor = static_cast<float>(trial.alpha / levels);
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        for (std::size_t i = 0; i < iterations; ++i) {
            for (std::size_t g = 0; g < n; g += chunk) {
                trial.kernel(values.data() + g * width, std::min(chunk, n - g), factor,
                             output.scales.data() + g, output.codes.data() + g * code_bytes,
                             output.sse.data() + g, output.energy.data() + g);
            }
            asm volatile("" : : "r"(output.codes.data()), "r"(output.scales.data()),
                         "r"(output.sse.data()), "r"(output.energy.data()) : "memory");
        }
        const auto elapsed = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
        return elapsed / iterations / n;
    };
    for (const auto& trial : cases) run(trial, 2);
    for (std::size_t r = 0; r < options.repeats; ++r) {
        for (std::size_t j = 0; j < cases.size(); ++j) {
            auto& trial = cases[(r + j) % cases.size()];
            trial.elapsed.push_back(run(trial, options.iterations));
        }
    }
    return cases;
}

int main(int argc, char** argv) {
    try {
        auto options = parse_options(argc, argv);
        if (std::fegetround() != FE_TONEAREST) throw std::runtime_error("round-to-nearest mode required");
        const auto values = read_groups(options.file);
        const std::size_t n = values.size() / width;
        if (!options.groups_per_call) options.groups_per_call = n;
        check_edges();
        std::cout << std::setprecision(12) << "{\n\"backend\":\"" << backend
                  << "\",\n\"groups\":" << n << ",\n\"width\":" << width
                  << ",\n\"input_bytes_per_group\":" << width * sizeof(float)
                  << ",\n\"code_bytes_per_group\":" << code_bytes
                  << ",\n\"scale_bytes_per_group\":" << sizeof(float)
                  << ",\n\"groups_per_call\":" << options.groups_per_call
                  << ",\n\"edge_checks\":true,\n\"verification\":[\n";
        for (std::size_t i = 0; i < options.alphas.size(); ++i) {
            const double alpha = options.alphas[i];
            const auto verified = check(values, alpha);
            std::cout << (i ? ",\n" : "") << "{\"alpha\":" << alpha
                      << ",\"scale_factor\":" << static_cast<float>(alpha / levels)
                      << ",\"scales_and_codes_match_reference\":true"
                      << ",\"stored_scale_direct_division_code_differences\":" << verified.direct_code_differences
                      << ",\"ideal_scale_code_differences\":" << verified.ideal_code_differences
                      << ",\"tiny_scale_groups\":" << verified.tiny_groups
                      << ",\"max_sse_relative_error_vs_binary64\":" << verified.max_sse_relative_error
                      << ",\"max_energy_relative_error_vs_binary64\":" << verified.max_energy_relative_error << '}';
        }
        std::cout << "\n]";
        if (!options.verify_only) {
            const auto cases = benchmark(values, options);
            std::cout << ",\n\"repeats\":" << options.repeats << ",\n\"iterations\":" << options.iterations
                      << ",\n\"timings\":[\n";
            for (const auto& trial : cases) {
                std::vector<double> ratios;
                for (std::size_t i = 0; i < cases.front().elapsed.size(); ++i) {
                    ratios.push_back(trial.elapsed[i] / cases.front().elapsed[i]);
                }
                std::cout << (&trial == &cases.front() ? "" : ",\n")
                          << "{\"mode\":\"" << trial.mode << "\",\"alpha\":" << trial.alpha
                          << ",\"median_gvalues_per_second\":" << width / quantile(trial.elapsed, 0.5)
                          << ",\"ns_per_group\":";
                print_distribution(trial.elapsed);
                std::cout << ",\"paired_time_ratio_to_absmax\":";
                print_distribution(ratios);
                std::cout << '}';
            }
            std::cout << "\n]";
        }
        std::cout << "\n}\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}

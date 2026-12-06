#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include <math_constants.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int heads = 6, width = 128, rows = 32, channels = rows * width;
constexpr int threads = 256, pages_per_fixture = 2;
constexpr int exp_int_size = 1455, exp_step_size = 64;
struct State {
    double mass[heads], numerator[heads][width], au[heads], bu[heads], ex[heads], du[heads];
};
struct Image {
    State state;
    float anchor[width];
    double pivot[heads], gamma[2][heads], scale, upper;
    uint8_t shortlist[128], padding[1008];
};
struct Config {
    Image image;
    uint16_t query[heads][width];
    uint32_t ids[pages_per_fixture];
};
struct alignas(128) Page {
    uint16_t raw[2][channels];
    uint32_t lines[64];
};
struct Expected {
    State state;
    double pressure[heads];
    uint16_t candidate[heads][width];
};
struct Result : Expected {
    uint32_t opened, passed;
    uint16_t issued[heads][width];
};
struct Fixture {
    Config config;
    Page pages[pages_per_fixture];
    Expected expected[pages_per_fixture + 1];
};
struct ExpTable {
    double inv_sqrt[2], integer[2][exp_int_size], step[2][exp_step_size];
};
struct Scratch {
    Image image;
    double q_abs[heads];
    uint16_t query[heads][width];
    uint16_t exact[2][channels];
    uint8_t code[2][channels];
    uint32_t lines[64];
    double step[2][width], shift[2][width], weights[2][heads][rows], err[2][heads][rows];
    uint16_t candidate[heads][width];
    double pressure[heads];
    bool pass[heads];
};
static_assert(sizeof(State) == 6384 && sizeof(Image) == 8192 && sizeof(Config) == 9736);
static_assert(sizeof(Page) == 16640 && sizeof(Expected) == 7968);
static_assert(sizeof(ExpTable) == 24320);

void check(cudaError_t status, const char *expr) {
    if (status == cudaSuccess) return;
    fprintf(stderr, "%s: %s\n", expr, cudaGetErrorString(status));
    std::exit(2);
}
#define CUDA(expr) check(expr, #expr)

enum class Mode { Load, Proxy, Update, Guarded, GuardOnly, Boundary, BoundarySplit };

template <bool upper>
__device__ __forceinline__ double adjacent(double x) {
    constexpr uint64_t sign = 0x8000000000000000ull, infinity = 0x7ff0000000000000ull;
    const auto bits = uint64_t(__double_as_longlong(x));
    const uint64_t magnitude = bits & ~sign;
    if (magnitude == 0) return __longlong_as_double(upper ? 1 : sign | 1);
    const bool negative = bits & sign;
    if (magnitude > infinity || (magnitude == infinity && upper != negative)) return x;
    return __longlong_as_double(upper != negative ? bits + 1 : bits - 1);
}
__device__ __forceinline__ double up(double x) { return adjacent<true>(x); }
__device__ __forceinline__ double down(double x) { return adjacent<false>(x); }
__device__ double element(uint16_t v) { return __uint_as_float(uint32_t(v) << 16); }
__device__ uint16_t bf16(double v) {
    const unsigned bits = __float_as_uint(__double2float_rn(v));
    return (bits + 0x7fffu + ((bits >> 16) & 1u)) >> 16;
}

__device__ double warp_sum(double x) {
    for (int offset = 16; offset > 0; offset /= 2)
        x += __shfl_down_sync(0xffffffffu, x, offset);
    return x;
}

__device__ double warp_sum_upper(double x) {
    for (int offset = 16; offset > 0; offset /= 2)
        x = __dadd_ru(x, __shfl_down_sync(0xffffffffu, x, offset));
    return x;
}

__device__ double warp_max(double x) {
    for (int offset = 16; offset > 0; offset /= 2)
        x = fmax(x, __shfl_down_sync(0xffffffffu, x, offset));
    return x;
}

__device__ double exp_endpoint(double x, int upper, const ExpTable &table) {
    if (x == 0.) return 1.;
    if (x < -745.) return upper ? table.integer[1][0] : 0.;
    if (x > 709.) return upper ? CUDART_INF : table.integer[0][exp_int_size-1];

    const int grid = __double2int_rd(64. * x);
    const int whole = grid >> 6;  // arithmetic shift is floor division on CUDA
    const double r = x - grid / 64.;
    constexpr double coefficients[] = {1./720., 1./120., 1./24., 1./6., .5, 1., 1.};
    double p = 1./5040.;
    #pragma unroll
    for (double c : coefficients) p = c + r * p;
    const double a = table.integer[upper][whole + 745], b = table.step[upper][grid & 63];
    const double product = upper ? up(a*b) : fmax(0., down(a*b));
    p = upper ? up(p + 0x1p-45) : down(p - 0x1p-45);
    return upper ? up(product*p) : fmax(0., down(product*p));
}

__device__ void load_page(Scratch &s, const Page &page) {
    const int t = threadIdx.x;
    auto raw = reinterpret_cast<const volatile uint32_t *>(&page);
    auto shared = reinterpret_cast<uint32_t *>(s.exact);
    for (int i = t; i < channels; i += threads) shared[i] = raw[i];
    if (t < 64) s.lines[t] = raw[channels + t];
    __syncthreads();
}

__device__ void reconstruct(Scratch &s) {
    const int operand = threadIdx.x / width, channel = threadIdx.x % width;
    const int levels = operand == 0 ? 255 : 7;
    auto raw = s.exact[operand];
    double lo = CUDART_INF, hi = -CUDART_INF, total = 0.;
    for (int i = channel; i < channels; i += width) {
        const double x = element(raw[i]);
        lo = fmin(lo, x);
        hi = fmax(hi, x);
    }
    double step = __half2float(__double2half((hi - lo) / levels));
    if (step == 0.) step = 0x1p-24;
    const double reciprocal = 1. / step;
    for (int i = channel; i < channels; i += width) {
        const double x = element(raw[i]);
        const double diff = x - lo;
        const double approximate = diff * reciprocal;
        int rounded = __double2int_rn(approximate);
        // The restricted codec's ratio is under 512. Use the original division
        // whenever the approximation is near an integer rounding tie.
        if (fabs(approximate - rounded) >= .5 - 0x1p-30)
            rounded = __double2int_rn(diff / step);
        const int code = max(0, min(levels, rounded));
        s.code[operand][i] = uint8_t(code);
        total += x - code * step;
    }
    s.step[operand][channel] = step;
    s.shift[operand][channel] = __double2float_rn(total / rows);
    __syncthreads();
}

__device__ double proxy(const Scratch &s, int operand, int channel, int i) {
    return s.shift[operand][channel] + s.code[operand][i] * s.step[operand][channel];
}

__device__ void score(Scratch &s, const ExpTable &table) {
    const int lane = threadIdx.x % 32, warp = threadIdx.x / 32;
    for (int i = warp; i < heads * rows; i += threads / 32) {
        const int h = i / rows, row = i % rows;
        double exact = 0., represented = 0., exact_abs = 0., represented_abs = 0.;
        #pragma unroll
        for (int ch = lane; ch < width; ch += 32) {
            const int at = row * width + ch;
            const double q = element(s.query[h][ch]);
            const double k = element(s.exact[0][at]), p = proxy(s, 0, ch, at);
            exact += q*k;
            represented += q*p;
            exact_abs = fmax(exact_abs, fabs(k));
            represented_abs = fmax(represented_abs, fabs(p));
        }
        exact = warp_sum(exact);
        represented = warp_sum(represented);
        exact_abs = warp_max(exact_abs);
        represented_abs = warp_max(represented_abs);
        if (lane == 0) {
            s.weights[0][h][row] = exact;
            s.weights[1][h][row] = represented;
            s.err[0][h][row] = exact_abs;
            s.err[1][h][row] = represented_abs;
        }
    }
    __syncthreads();
    // The first pass reuses the weight workspace for the dot and peak.
    // Parallelize interval evaluation across rows after the score reductions.
    const int h = threadIdx.x / rows, row = threadIdx.x % rows;
    if (h < heads) {
        for (int kind = 0; kind < 2; ++kind) {
            double lo = 0., hi = 0.;
            const double dot = s.weights[kind][h][row], keypeak = s.err[kind][h][row];
            if (s.q_abs[h] != 0. && keypeak != 0.) {
                const double magnitude = up(width * up(s.q_abs[h] * keypeak));
                // _score_enclosure's _slack(width + 3), plus the underflow allowance.
                const double radius = up(up(magnitude * 0x1p-41) + (16*width+32) * 0x1p-1074);
                lo = down(dot - radius);
                hi = up(dot + radius);
                lo = down(lo * table.inv_sqrt[lo < 0.]);
                hi = up(hi * table.inv_sqrt[hi >= 0.]);
            }
            const double lower = exp_endpoint(down(lo - s.image.pivot[h]), 0, table);
            const double upper = exp_endpoint(up(hi - s.image.pivot[h]), 1, table);
            s.weights[kind][h][row] = upper;
            s.err[kind][h][row] = up(upper - lower);
        }
    }
    __syncthreads();
}

__device__ double outward_prefix(double d) {
    const auto bits = uint64_t(__double_as_longlong(d));
    return __longlong_as_double((bits + 0xffffffffull) & 0xffffffff00000000ull);
}

__device__ double regenerate(double local, double stacked, double gamma) {
    if (gamma <= 0.) return local;
    const double t = fmax(gamma, 0x1p-460);
    const double a = fmin(stacked, t);
    return fmin(local, up(fmax(up(stacked - t), 0.) + up(up(a*a) / down(2.*t))));
}

__device__ void update_state(Scratch &s, unsigned page_id) {
    const int t = threadIdx.x, lane = t % 32, warp = t / 32;
    for (int h = warp; h < heads; h += threads / 32) {
        const double w = s.weights[0][h][lane], u = s.weights[1][h][lane];
        const double wp = warp_sum(w), up0 = warp_sum(u);
        const double we = warp_sum(s.err[0][h][lane]), ue = warp_sum(s.err[1][h][lane]);
        if (lane == 0) {
            const auto c = &s.lines[(page_id & 1u) * 16];
            const auto word = [=](int i) { return __longlong_as_double(uint64_t(c[i*heads+h]) << 32); };
            double a = up(word(0) + regenerate(word(2), word(3), s.image.gamma[0][h]));
            a = up(a + regenerate(word(4), word(5), s.image.gamma[1][h]));
            const double original = __hiloint2double(c[37+2*h], c[36+2*h]);
            // _slack(32) encloses the positive reductions of represented masses.
            const double proxy_error = up(ue * (1. + 0x1p-44));
            const double e = up(up(up(we * (1. + 0x1p-44)) + proxy_error) + original);
            const double grand_mass = up(up(wp * (1. + 0x1p-44)) + proxy_error);
            auto &st = s.image.state;
            st.mass[h] += wp - up0;
            st.au[h] = up(st.au[h] - outward_prefix(a));
            st.bu[h] = up(st.bu[h] - word(1));
            st.ex[h] = up(st.ex[h] + e);
            st.du[h] = up(st.du[h] + grand_mass);
        }
    }
    for (int i = t; i < heads * width; i += threads) {
        const int h = i / width, ch = i % width;
        double new_num = 0., old_num = 0.;
        for (int row = 0; row < rows; ++row) {
            const int at = row * width + ch;
            new_num += s.weights[0][h][row] * element(s.exact[1][at]);
            old_num += s.weights[1][h][row] * proxy(s, 1, ch, at);
        }
        s.image.state.numerator[h][ch] += new_num - old_num;
    }
    __syncthreads();
}

__device__ bool guard(Scratch &s) {
    const int h = threadIdx.x / 32, lane = threadIdx.x % 32;
    if (h < heads) {
        const auto &st = s.image.state;
        const double mass = st.mass[h], scale = s.image.scale;
        const double threshold = down(down(.05) * scale);
        const double inverse = __shfl_sync(0xffffffffu, lane == 0 ? 1. / mass : 0., 0);
        double yn = 0., cut = 0., dist = 0.;
        for (int ch = lane; ch < width; ch += 32) {
            const double n = st.numerator[h][ch];
            const double approximate = n * inverse;
            const unsigned low = __float_as_uint(__double2float_rn(approximate)) & 0xffffu;
            // A neighboring FP32 encoding can round differently only at a
            // BF16 midpoint. Use the original division close to a midpoint.
            const uint16_t bits = bf16(low >= 0x7fffu && low <= 0x8001u ? n / mass : approximate);
            s.candidate[h][ch] = bits;
            const double y = element(bits), yz = y * mass, anchor = s.image.anchor[ch];
            const double d = __dsub_ru(fmax(y, anchor), fmin(y, anchor));
            const double e = fmax(__dsub_ru(n, down(yz)), __dsub_ru(up(yz), n));
            yn = __dadd_ru(yn, __dmul_ru(y, y));
            cut = __dadd_ru(cut, __dmul_ru(e, e));
            dist = __dadd_ru(dist, __dmul_ru(d, d));
        }
        yn = __dsqrt_ru(warp_sum_upper(yn));
        cut = __dsqrt_ru(warp_sum_upper(cut));
        dist = __dsqrt_ru(warp_sum_upper(dist));
        if (lane == 0) {
            const double err = up(st.ex[h] + up(0x1p-28 * st.du[h]));
            const double ez = up(err + 0x1p-850);
            const double en = up(up(err * s.image.upper) + 0x1p-850);
            const double left = up(up(cut + en) + up(ez * up(yn + threshold)));
            const double right = up(st.au[h] + up(st.bu[h] * dist));
            const double g = up(left + right);
            s.pass[h] = isfinite(g) && mass > 0. && g <= down(threshold * mass);
            s.pressure[h] = __ddiv_ru(g, down(scale * mass));
        }
    }
    __syncthreads();
    bool pass = true;
    for (int h = 0; h < heads; ++h) pass &= s.pass[h];
    if (pass && threadIdx.x < heads) s.pressure[threadIdx.x] = fmin(s.pressure[threadIdx.x], down(.05));
    __syncthreads();
    return pass;
}

__device__ void copy_image(unsigned *to, const unsigned *from) {
    for (int i = threadIdx.x; i < sizeof(Image) / sizeof(unsigned); i += threads) to[i] = from[i];
    __syncthreads();
}

__global__ void boundary_write(const Config *configs, unsigned *global, int bank, int groups) {
    const int group = blockIdx.x;
    const auto *local = reinterpret_cast<const unsigned *>(&configs[group].image);
    auto *spill = global + (bank*groups+group) * sizeof(Image)/sizeof(unsigned);
    for (int i = threadIdx.x; i < sizeof(Image) / sizeof(unsigned); i += threads) spill[i] = local[i];
}

__device__ void checkpoint(Scratch &s, volatile unsigned *global) {
    unsigned *local = reinterpret_cast<unsigned *>(&s.image);
    for (int i = threadIdx.x; i < sizeof(Image) / sizeof(unsigned); i += threads) global[i] = local[i];
    __syncthreads();
    for (int i = threadIdx.x; i < sizeof(Image) / sizeof(unsigned); i += threads) local[i] = global[i];
    __syncthreads();
}

__device__ void snapshot(Result *out, const Scratch &s, int opened, bool pass) {
    for (int i = threadIdx.x; i < sizeof(State) / sizeof(double); i += threads)
        reinterpret_cast<double *>(&out->state)[i] = reinterpret_cast<const double *>(&s.image.state)[i];
    for (int i = threadIdx.x; i < heads*width; i += threads) {
        reinterpret_cast<uint16_t *>(out->candidate)[i] = reinterpret_cast<const uint16_t *>(s.candidate)[i];
        if (pass) reinterpret_cast<uint16_t *>(out->issued)[i] = reinterpret_cast<const uint16_t *>(s.candidate)[i];
    }
    if (threadIdx.x < heads) out->pressure[threadIdx.x] = s.pressure[threadIdx.x];
    if (threadIdx.x == 0) { out->opened = opened; out->passed = pass; }
}

template <Mode mode>
__global__ void run(const Config *configs, const Page *all, const ExpTable *table,
                    int bank, int groups, int steps, bool spill, bool write_output,
                    unsigned *global, uint16_t *output, double *status, Result *audit) {
    // These fixed controls are deliberately simple FP64 screening kernels.
    __shared__ Scratch s;
    const int t = threadIdx.x, group = blockIdx.x, lane = t % 32, warp = t / 32;
    const auto &c = configs[group];
    const auto pages = all + (bank * groups + group) * pages_per_fixture;
    if constexpr (mode == Mode::Load || mode == Mode::Proxy) {
        uint32_t digest = 0;
        for (int j = 0; j < steps; ++j) {
            load_page(s, pages[j]);
            if constexpr (mode == Mode::Proxy) reconstruct(s);
            for (int i = t; i < channels; i += threads)
                digest ^= reinterpret_cast<uint32_t *>(s.exact)[i];
            if (t < 64) digest ^= s.lines[t];
            if constexpr (mode == Mode::Proxy) {
                const int operand = t / width, ch = t % width;
                digest ^= __double_as_longlong(s.shift[operand][ch]);
                for (int row = 0; row < rows; ++row)
                    digest ^= s.code[operand][row * width + ch];
            }
            __syncthreads();
        }
        reinterpret_cast<uint32_t *>(output)[group * threads + t] = digest;
        return;
    }

    const auto *start = mode == Mode::BoundarySplit
        ? global + (bank*groups+group) * sizeof(Image)/sizeof(unsigned)
        : reinterpret_cast<const unsigned *>(&c.image);
    copy_image(reinterpret_cast<unsigned *>(&s.image), start);
    if constexpr (mode == Mode::Boundary || mode == Mode::BoundarySplit) {
        if (spill) checkpoint(s, global + (bank*groups+group) * sizeof(Image)/sizeof(unsigned));
        double total = 0.;
        for (int i = t; i < sizeof(Image) / sizeof(uint32_t); i += threads)
            total += reinterpret_cast<uint32_t *>(&s.image)[i];
        reinterpret_cast<uint32_t *>(output)[group * threads + t] = uint32_t(uint64_t(total));
        return;
    }
    if constexpr (mode == Mode::Update || mode == Mode::Guarded) {
        if (warp < heads) {
            double peak = 0.;
            for (int ch = lane; ch < width; ch += 32) {
                const uint16_t q = c.query[warp][ch];
                s.query[warp][ch] = q;
                peak = fmax(peak, fabs(element(q)));
            }
            peak = warp_max(peak);
            if (lane == 0) s.q_abs[warp] = peak;
        }
        __syncthreads();
    }
    bool pass = false;
    int opened = 0;
    for (; opened < steps;) {
        load_page(s, pages[opened]);
        reconstruct(s);
        score(s, *table);
        update_state(s, c.ids[opened]);
        ++opened;
        if constexpr (mode == Mode::Guarded) {
            pass = guard(s);
            if (pass) break;
        }
        if (spill && opened < steps) checkpoint(s, global + (bank*groups+group) * sizeof(Image)/sizeof(unsigned));
    }
    if constexpr (mode == Mode::GuardOnly) pass = guard(s);
    if constexpr (mode == Mode::Guarded) {
        if (!steps) pass = guard(s);
    }
    if constexpr (mode == Mode::Update) {
        for (int i = t; i < heads * width; i += threads) {
            const int h = i / width, ch = i % width;
            s.candidate[h][ch] = bf16(s.image.state.numerator[h][ch] / s.image.state.mass[h]);
        }
        if (t < heads) s.pressure[t] = s.image.state.au[t] + s.image.state.bu[t] + s.image.state.ex[t] + s.image.state.du[t];
        __syncthreads();
        pass = true;  // This timing control always writes its numerical diagnostic.
    }
    if (t < heads) status[group*heads+t] = s.pressure[t];
    if (pass && write_output) {
        for (int i = t; i < heads*width; i += threads)
            output[group*heads*width+i] = reinterpret_cast<const uint16_t *>(s.candidate)[i];
    }
    if (audit) snapshot(audit + group, s, opened, pass);
}

struct Arm {
    const char *name;
    Mode mode;
    int steps;
    bool spill, output;
};

constexpr Arm arms[] = {
    {"read_0", Mode::Load, 0, false, false},
    {"read_1", Mode::Load, 1, false, false},
    {"read_2", Mode::Load, 2, false, false},
    {"proxy_1", Mode::Proxy, 1, false, false},
    {"update_1", Mode::Update, 1, false, true},
    {"update_2", Mode::Update, 2, false, true},
    {"guarded_0", Mode::Guarded, 0, false, true},
    {"guarded_1", Mode::Guarded, 1, false, true},
    {"guarded_2", Mode::Guarded, 2, false, true},
    {"guarded_2_spill", Mode::Guarded, 2, true, true},
    {"pass_guard", Mode::GuardOnly, 0, false, false},
    {"pass_guard_output", Mode::GuardOnly, 0, false, true},
    {"handoff_base", Mode::Boundary, 0, false, false},
    {"handoff_spill", Mode::Boundary, 0, true, false},
    {"handoff_split", Mode::BoundarySplit, 0, false, false},
};

struct Device {
    Config *start = nullptr, *pass = nullptr;
    ExpTable *table = nullptr;
    Page *pages = nullptr;
    unsigned *spill = nullptr;
    uint16_t *output = nullptr;
    double *status = nullptr;
    Result *audit = nullptr;
    cudaStream_t stream = nullptr;
};

template <Mode mode>
void launch(const Device &d, const Arm &arm, int bank, int groups, Result *audit = nullptr) {
    auto input = mode == Mode::GuardOnly ? d.pass : d.start;
    run<mode><<<groups, threads, 0, d.stream>>>(
        input, d.pages, d.table, bank, groups, arm.steps, arm.spill, arm.output,
        d.spill, d.output, d.status, audit);
}

void launch_arm(const Device &d, const Arm &arm, int bank, int groups, Result *audit = nullptr,
                bool host_sync_between = false) {
    switch (arm.mode) {
        case Mode::Load: launch<Mode::Load>(d, arm, bank, groups, audit); break;
        case Mode::Proxy: launch<Mode::Proxy>(d, arm, bank, groups, audit); break;
        case Mode::Update: launch<Mode::Update>(d, arm, bank, groups, audit); break;
        case Mode::Guarded: launch<Mode::Guarded>(d, arm, bank, groups, audit); break;
        case Mode::GuardOnly: launch<Mode::GuardOnly>(d, arm, bank, groups, audit); break;
        case Mode::Boundary: launch<Mode::Boundary>(d, arm, bank, groups, audit); break;
        case Mode::BoundarySplit:
            boundary_write<<<groups, threads, 0, d.stream>>>(d.start, d.spill, bank, groups);
            if (host_sync_between) CUDA(cudaStreamSynchronize(d.stream));
            launch<Mode::BoundarySplit>(d, arm, bank, groups, audit);
            break;
    }
}

template <Mode mode>
void resources(const char *name, int max_threads_per_sm) {
    cudaFuncAttributes a{};
    CUDA(cudaFuncGetAttributes(&a, run<mode>));
    int blocks = 0;
    CUDA(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&blocks, run<mode>, threads, 0));
    printf("{\"kernel\":\"%s\",\"threads\":%d,\"shared_B\":%zu,\"local_B_per_thread\":%zu,"
           "\"registers_per_thread\":%d,\"max_active_blocks_per_sm\":%d,\"cta_occupancy_limit\":%.6f}\n",
           name, threads, a.sharedSizeBytes, a.localSizeBytes, a.numRegs, blocks,
           double(blocks*threads) / max_threads_per_sm);
}

void compare(const Device &d, const std::vector<Fixture> &fixtures, int bank, int groups) {
    double state_error = 0., pressure_error = 0.;
    std::vector<uint32_t> handoff_reference(groups*threads), handoff_result(groups*threads);
    for (const auto &arm : arms) {
        if (arm.mode == Mode::Boundary || arm.mode == Mode::BoundarySplit) {
            launch_arm(d, arm, bank, groups);
            CUDA(cudaGetLastError());
            CUDA(cudaStreamSynchronize(d.stream));
            const bool reference = arm.mode == Mode::Boundary && !arm.spill;
            auto &words = reference ? handoff_reference : handoff_result;
            CUDA(cudaMemcpy(words.data(), d.output, words.size()*sizeof(words[0]), cudaMemcpyDeviceToHost));
            if (!reference && handoff_result != handoff_reference)
                throw std::logic_error("device state handoff failed checksum");
        }
        if (arm.mode != Mode::Guarded && arm.mode != Mode::GuardOnly) continue;
        CUDA(cudaMemsetAsync(d.output, 0xa5, groups*heads*width*sizeof(uint16_t), d.stream));
        CUDA(cudaMemsetAsync(d.audit, 0, groups*sizeof(Result), d.stream));
        launch_arm(d, arm, bank, groups, d.audit);
        CUDA(cudaGetLastError());
        CUDA(cudaStreamSynchronize(d.stream));
        std::vector<Result> results(groups);
        std::vector<uint16_t> words(groups*heads*width);
        CUDA(cudaMemcpy(results.data(), d.audit, groups*sizeof(Result), cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(words.data(), d.output, words.size()*sizeof(words[0]), cudaMemcpyDeviceToHost));
        for (int i = 0; i < groups; ++i) {
            const auto &got = results[i];
            const bool gd = arm.mode == Mode::GuardOnly;
            const auto &ref = fixtures[i % fixtures.size()].expected[gd ? 2 : arm.steps];
            const bool passes = gd || arm.steps == 2;
            if (got.opened != uint32_t(gd ? 0 : arm.steps) || got.passed != passes ||
                memcmp(got.candidate, ref.candidate, sizeof(ref.candidate))) {
                fprintf(stderr, "%s numerical audit failed in group %d, bank %d; opened %u passed %u and bounds",
                        arm.name, i, bank, got.opened, got.passed);
                for (int h = 0; h < heads; ++h) fprintf(stderr, " %.12g/%.12g", got.pressure[h], ref.pressure[h]);
                fprintf(stderr, "\n");
                std::exit(3);
            }
            for (int k = 0; k < int(sizeof(State)/sizeof(double)); ++k) {
                const double got_value = reinterpret_cast<const double *>(&got.state)[k];
                const double ref_value = reinterpret_cast<const double *>(&ref.state)[k];
                state_error = std::max(state_error, fabs(got_value-ref_value) / fmax(fabs(ref_value), 1.));
            }
            for (int h = 0; h < heads; ++h)
                pressure_error = std::max(pressure_error, fabs(got.pressure[h]-ref.pressure[h]));
            for (int k = 0; k < heads*width; ++k) {
                const auto want = passes && arm.output ? reinterpret_cast<const uint16_t *>(ref.candidate)[k] : 0xa5a5;
                if (words[i*heads*width+k] != want) throw std::logic_error("incorrect global BF16 output");
            }
        }
    }
    if (state_error > 2e-12 || pressure_error > 2e-12)
        throw std::logic_error("signed state or pressure tolerance exceeded");
    printf("{\"audit\":true,\"groups\":%d,\"bank\":%d,\"max_state_scaled_error\":%.12g,"
           "\"max_absolute_pressure_error\":%.12g,\"word_mismatches\":0}\n", groups, bank, state_error, pressure_error);
}

Device prepare(const ExpTable &table, const std::vector<Fixture> &fixtures, int groups, int banks) {
    Device d;
    CUDA(cudaMalloc(&d.start, groups*sizeof(Config)));
    CUDA(cudaMalloc(&d.pass, groups*sizeof(Config)));
    CUDA(cudaMalloc(&d.table, sizeof(ExpTable)));
    CUDA(cudaMalloc(&d.pages, groups*banks*pages_per_fixture*sizeof(Page)));
    CUDA(cudaMalloc(&d.spill, groups*banks*sizeof(Image)));
    CUDA(cudaMalloc(&d.status, groups*heads*sizeof(double)));
    CUDA(cudaMalloc(&d.output, groups*heads*width*sizeof(uint16_t)));
    CUDA(cudaMalloc(&d.audit, groups*sizeof(Result)));
    CUDA(cudaStreamCreateWithFlags(&d.stream, cudaStreamNonBlocking));
    std::vector<Config> c(groups), p(groups);
    std::vector<Page> bank_data(groups*pages_per_fixture);
    for (int i = 0; i < groups; ++i) {
        const auto &f = fixtures[i % fixtures.size()];
        c[i] = f.config;
        p[i] = f.config;
        p[i].image.state = f.expected[2].state;
        std::copy_n(f.pages, pages_per_fixture, bank_data.data() + i*pages_per_fixture);
    }
    CUDA(cudaMemcpy(d.start, c.data(), groups*sizeof(Config), cudaMemcpyHostToDevice));
    CUDA(cudaMemcpy(d.pass, p.data(), groups*sizeof(Config), cudaMemcpyHostToDevice));
    CUDA(cudaMemcpy(d.table, &table, sizeof(ExpTable), cudaMemcpyHostToDevice));
    for (int bank = 0; bank < banks; ++bank)
        CUDA(cudaMemcpy(d.pages + bank*bank_data.size(), bank_data.data(),
                        bank_data.size()*sizeof(Page), cudaMemcpyHostToDevice));
    return d;
}

void release(const Device &d) {
    CUDA(cudaFree(d.start)); CUDA(cudaFree(d.pass)); CUDA(cudaFree(d.table));
    CUDA(cudaFree(d.pages)); CUDA(cudaFree(d.spill)); CUDA(cudaFree(d.status));
    CUDA(cudaFree(d.output)); CUDA(cudaFree(d.audit));
    CUDA(cudaStreamDestroy(d.stream));
}

template <typename T>
T read(std::ifstream &f) {
    T out{};
    f.read(reinterpret_cast<char *>(&out), sizeof(T));
    if (!f) throw std::runtime_error("truncated device fixture");
    return out;
}

constexpr size_t arm_count = sizeof(arms) / sizeof(arms[0]);

void print_series(const std::vector<double> &values) {
    for (size_t i = 0; i < values.size(); ++i) printf("%s%.6f", i ? "," : "", values[i]);
}

void measure(const Device &d, int groups, int banks, int nodes, int samples) {
    constexpr int warmup = 4;
    std::array<cudaGraph_t, arm_count> graphs{};
    std::array<cudaGraphExec_t, arm_count> graph_exec{};
    std::array<std::vector<double>, arm_count> times, wall;
    cudaEvent_t start, stop;
    CUDA(cudaEventCreate(&start)); CUDA(cudaEventCreate(&stop));
    for (size_t i = 0; i < arm_count; ++i) {
        CUDA(cudaStreamBeginCapture(d.stream, cudaStreamCaptureModeThreadLocal));
        for (int j = 0; j < nodes; ++j) launch_arm(d, arms[i], j % banks, groups);
        CUDA(cudaStreamEndCapture(d.stream, &graphs[i]));
        CUDA(cudaGraphInstantiateWithFlags(&graph_exec[i], graphs[i], 0));
    }
    for (int j = -warmup; j < samples; ++j) {
        for (size_t step = 0; step < arm_count; ++step) {
            const size_t start_arm = (j + warmup) % arm_count;
            const size_t i = (j % 2 == 0 ? (start_arm+step) : (start_arm+arm_count-step)) % arm_count;
            CUDA(cudaEventRecord(start, d.stream));
            const auto before = std::chrono::steady_clock::now();
            CUDA(cudaGraphLaunch(graph_exec[i], d.stream));
            CUDA(cudaEventRecord(stop, d.stream));
            CUDA(cudaEventSynchronize(stop));
            const auto elapsed = std::chrono::steady_clock::now() - before;
            if (j < 0) continue;
            float ms = 0.;
            CUDA(cudaEventElapsedTime(&ms, start, stop));
            times[i].push_back(ms*1000./nodes);
            wall[i].push_back(std::chrono::duration<double, std::micro>(elapsed).count()/nodes);
        }
    }
    for (size_t i = 0; i < arm_count; ++i) {
        printf("{\"arm\":\"%s\",\"groups\":%d,\"banks\":%d,\"graph_iterations\":%d,"
               "\"kernel_launches_per_iteration\":%d,\"warmup\":%d,\"event_us\":[",
               arms[i].name, groups, banks, nodes, arms[i].mode == Mode::BoundarySplit ? 2 : 1, warmup);
        print_series(times[i]);
        printf("],\"wall_us\":[");
        print_series(wall[i]);
        printf("]}\n");
        CUDA(cudaGraphExecDestroy(graph_exec[i]));
        CUDA(cudaGraphDestroy(graphs[i]));
    }
    fflush(stdout);
    CUDA(cudaEventDestroy(start)); CUDA(cudaEventDestroy(stop));
}

void measure_sync(const Device &d, int groups, int samples) {
    const Arm tested[] = {
        {"handoff_base", Mode::Boundary, 0, false, false},
        {"handoff_split", Mode::BoundarySplit, 0, false, false},
        {"handoff_split_host_wait", Mode::BoundarySplit, 0, false, false},
    };
    constexpr int warmup = 4;
    std::array<std::vector<double>, 3> times;
    for (int j = -warmup; j < samples; ++j) {
        for (int k = 0; k < 3; ++k) {
            const int i = (j + warmup + k) % 3;
            const auto before = std::chrono::steady_clock::now();
            launch_arm(d, tested[i], 0, groups, nullptr, i == 2);
            CUDA(cudaStreamSynchronize(d.stream));
            const auto elapsed = std::chrono::steady_clock::now() - before;
            if (j >= 0) times[i].push_back(std::chrono::duration<double, std::micro>(elapsed).count());
        }
    }
    for (int i = 0; i < 3; ++i) {
        printf("{\"arm\":\"%s\",\"groups\":%d,\"banks\":1,\"host_synchronized\":true,\"warmup\":%d,\"wall_us\":[",
               tested[i].name, groups, warmup);
        print_series(times[i]);
        printf("]}\n");
    }
}
}  // namespace

int main(int argc, char **argv) {
    if (argc < 2 || argc > 5) {
        fprintf(stderr, "usage: %s fixture [samples=30] [hot_graph_nodes=64] [pressure_MiB=64]\n", argv[0]);
        return 1;
    }
    const auto samples = argc > 2 ? std::stoi(argv[2]) : 30;
    const auto nodes = argc > 3 ? std::stoi(argv[3]) : 64;
    const auto pressure_mib = argc > 4 ? std::stoi(argv[4]) : 64;
    if (samples < 1 || nodes < 1 || pressure_mib < 0 || pressure_mib > 256) return 1;
    std::ifstream f(argv[1], std::ios::binary);
    if (read<uint32_t>(f) != 0x31564b52u) throw std::runtime_error("unknown fixture format");
    auto count = read<uint32_t>(f);
    if (count == 0 || count > 8) throw std::runtime_error("invalid fixture count");
    auto table = read<ExpTable>(f);
    std::vector<Fixture> fixtures(count);
    for (auto &fixture : fixtures) {
        fixture.config = read<Config>(f);
        for (auto &p : fixture.pages) p = read<Page>(f);
        for (auto &p : fixture.expected) p = read<Expected>(f);
    }
    if (f.peek() != EOF) throw std::runtime_error("trailing fixture data");
    cudaDeviceProp prop{};
    int driver, runtime;
    CUDA(cudaDriverGetVersion(&driver)); CUDA(cudaRuntimeGetVersion(&runtime));
    CUDA(cudaGetDeviceProperties(&prop, 0));
    printf("{\"gpu\":\"%s\",\"sm\":\"%d.%d\",\"sms\":%d,\"l2_B\":%d,"
           "\"shared_B_per_sm\":%zu,\"max_threads_per_sm\":%d,\"cuda_driver\":%d,\"cuda_runtime\":%d,\"fixtures\":%u}\n",
           prop.name, prop.major, prop.minor, prop.multiProcessorCount, prop.l2CacheSize,
           prop.sharedMemPerMultiprocessor, prop.maxThreadsPerMultiProcessor, driver, runtime, count);
    resources<Mode::Load>("load", prop.maxThreadsPerMultiProcessor);
    resources<Mode::Proxy>("proxy", prop.maxThreadsPerMultiProcessor);
    resources<Mode::Update>("update", prop.maxThreadsPerMultiProcessor);
    resources<Mode::Guarded>("guarded", prop.maxThreadsPerMultiProcessor);
    resources<Mode::GuardOnly>("guard", prop.maxThreadsPerMultiProcessor);
    resources<Mode::Boundary>("handoff", prop.maxThreadsPerMultiProcessor);
    resources<Mode::BoundarySplit>("split_handoff_consumer", prop.maxThreadsPerMultiProcessor);

    for (int groups : {1, 32}) {
        const int copies = pressure_mib * 1024 * 1024 / (groups * pages_per_fixture * sizeof(Page));
        const int banks = std::max(copies, 1);
        auto d = prepare(table, fixtures, groups, banks);
        compare(d, fixtures, 0, groups);
        measure(d, groups, 1, nodes, samples);
        measure_sync(d, groups, samples);
        if (banks > 1) {
            compare(d, fixtures, banks-1, groups);
            measure(d, groups, banks, banks, samples);
        }
        release(d);
    }
}

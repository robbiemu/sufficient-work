#include <cuda_runtime.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {
constexpr int kSlots = 16;
constexpr int kHeads = 6;
constexpr int kObservationWords = kSlots + kHeads;
constexpr int kControlLane = kObservationWords;
constexpr int kWarpSize = 32;
constexpr unsigned kWarp = 0xffffffffu;
constexpr unsigned kNoPage = 0xffffu;
constexpr unsigned kStop = 0xffffffffu;
constexpr unsigned kFallback = 0xfffffffeu;
constexpr unsigned kFixedMask = 31u << 16;
constexpr unsigned kAggregate = 1u << 24;
constexpr unsigned kPassed = 1u << 25;
constexpr unsigned kAllowedControl = 0xffffu | kFixedMask | kAggregate | kPassed;
constexpr double kPressureLimit = .05;
constexpr double kDeficitFloor = 1.e-10;
constexpr float kRefinementWindow = 4.e-6f;
constexpr std::size_t kRecordBytes = kSlots * 8;
constexpr std::size_t kPressureBytes = kHeads * 8;
constexpr std::size_t kInputBytes = kRecordBytes + kPressureBytes + 4;
constexpr std::size_t kOutputBytes = 4;
constexpr int kWarmup = 5;

using Word = unsigned long long;

struct Packet {
    Word payload[kObservationWords];
    unsigned control;
};

static_assert(sizeof(Word) == 8 && sizeof(unsigned) == 4);
static_assert(offsetof(Packet, control) == kRecordBytes + kPressureBytes);
static_assert(offsetof(Packet, control) + sizeof(unsigned) == kInputBytes);

__device__ unsigned gain_code(Word record, int head) {
    return (record >> (16 + 8 * head)) & 255u;
}

template <typename Score>
__device__ Score exp_gain(unsigned code) {
    if (code == 0) return 0;
    const Score exponent = (static_cast<int>(code) - 284) * Score(.0625);
    if constexpr (std::is_same_v<Score, float>) {
        return exp2f(exponent);
    } else {
        return exp2(exponent);
    }
}

template <typename Score>
__device__ Score aggregate(Word record, Score local_scale, unsigned active_heads,
                           bool compete) {
    Score clipped = 0;
    Score soft = 0;
    #pragma unroll
    for (int head = 0; head < kHeads; ++head) {
        const Score scale = __shfl_sync(kWarp, local_scale, kSlots + head);
        if (compete && ((active_heads >> head) & 1u)) {
            const Score gain = exp_gain<Score>(gain_code(record, head));
            Score ratio;
            if constexpr (std::is_same_v<Score, float>) {
                ratio = gain * scale;
                soft += __fdividef(ratio, 1.f + ratio);
            } else {
                ratio = gain / scale;
                soft += ratio / (1. + ratio);
            }
            clipped += ratio < Score(1) ? ratio : Score(1);
        }
    }
    return clipped + Score(.001) * soft;
}

__device__ void emit(unsigned *output, int lane, unsigned action) {
    if (lane == 0) *output = action;
}

__global__ void choose(const volatile Packet *input, unsigned *output, bool live) {
    const int lane = threadIdx.x;
    // Both arms read the same 22 eight-byte words and four-byte control.
    const Word staged = lane < kObservationWords ? input->payload[lane] : 0;
    const unsigned control_word = lane == kControlLane ? input->control : 0;
    const unsigned control = __shfl_sync(kWarp, control_word, kControlLane);
    const unsigned eligible = control & 0xffffu;
    const bool candidate = (eligible >> lane) & 1u;
    const bool observation = lane >= kSlots && lane < kObservationWords;
    const double pressure = observation ? __longlong_as_double(static_cast<long long>(staged)) : 0.;
    const bool bad_pressure = observation && (!isfinite(pressure) || pressure < 0.);
    const bool bad_page = candidate && (staged & 0xffffu) == kNoPage;
    const unsigned invalid = __ballot_sync(kWarp, bad_pressure || bad_page);
    const unsigned active = __ballot_sync(kWarp, observation && pressure > kPressureLimit) >> kSlots;
    const bool passed = control & kPassed;
    if (invalid || (control & ~kAllowedControl) || (passed && active)) {
        emit(output, lane, kFallback);
        return;
    }
    if (passed) {
        emit(output, lane, kStop);
        return;
    }
    if (!eligible || !active) {
        emit(output, lane, kFallback);
        return;
    }

    int winner;
    if (!live) {
        winner = (control & kFixedMask) >> 16;
        if (((eligible >> winner) & 1u) == 0) {
            emit(output, lane, kFallback);
            return;
        }
    } else if ((control & kAggregate) == 0) {
        int highest = 0;
        double largest = -1.;
        #pragma unroll
        for (int head = 0; head < kHeads; ++head) {
            const double observed = __shfl_sync(kWarp, pressure, kSlots + head);
            if (observed > largest) {
                highest = head;
                largest = observed;
            }
        }
        const unsigned code = candidate ? gain_code(staged, highest) : 0;
        const unsigned best = __reduce_max_sync(kWarp, code);
        winner = __ffs(__ballot_sync(kWarp, candidate && code == best)) - 1;
    } else {
        const double deficit = fmax(pressure - kPressureLimit, kDeficitFloor);
        const float inverse = __fdividef(1.f, static_cast<float>(deficit));
        const float estimate = aggregate(staged, inverse, active, candidate);
        // All scores are nonnegative, so IEEE binary32 bits preserve their order.
        const float best = __uint_as_float(__reduce_max_sync(kWarp, __float_as_uint(estimate)));
        const bool close = candidate && best - estimate <= kRefinementWindow;
        const unsigned close_mask = __ballot_sync(kWarp, close);
        if (__popc(close_mask) == 1) {
            winner = __ffs(close_mask) - 1;
        } else {
            const double precise = aggregate(staged, deficit, active, close);
            double largest = close ? precise : -1.;
            #pragma unroll
            for (int shift = kWarpSize / 2; shift > 0; shift /= 2) {
                largest = fmax(largest, __shfl_down_sync(kWarp, largest, shift));
            }
            largest = __shfl_sync(kWarp, largest, 0);
            winner = __ffs(__ballot_sync(kWarp, close && precise == largest)) - 1;
        }
    }
    const unsigned page = __shfl_sync(kWarp, static_cast<unsigned>(staged), winner) & 0xffffu;
    emit(output, lane, page);
}

void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

template <typename T>
class DeviceObject {
public:
    DeviceObject() { check(cudaMalloc(reinterpret_cast<void **>(&pointer), sizeof(T))); }
    ~DeviceObject() { cudaFree(pointer); }
    DeviceObject(const DeviceObject &) = delete;
    DeviceObject &operator=(const DeviceObject &) = delete;

    void upload(const T &value) {
        check(cudaMemcpy(pointer, &value, sizeof(T), cudaMemcpyHostToDevice));
    }

    T download() const {
        T value{};
        check(cudaMemcpy(&value, pointer, sizeof(T), cudaMemcpyDeviceToHost));
        return value;
    }

    T *pointer = nullptr;
};

template <typename T>
void read(std::ifstream &file, T *value, std::size_t count = 1) {
    if (!file.read(reinterpret_cast<char *>(value), sizeof(T) * count)) {
        throw std::runtime_error("invalid or truncated controls");
    }
}

bool valid_label(char c) {
    return c == '-' || c == '_' || (c >= '0' && c <= '9') ||
           (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
}

void print_stats(const std::vector<double> &samples) {
    auto sorted = samples;
    std::sort(sorted.begin(), sorted.end());
    const std::size_t count = sorted.size();
    const double p50 = (sorted[(count - 1) / 2] + sorted[count / 2]) / 2.;
    const double p95 = sorted[static_cast<std::size_t>(std::ceil(.95 * count)) - 1];
    std::cout << "{\"p50\":" << p50 << ",\"p95\":" << p95 << ",\"samples\":[";
    for (std::size_t i = 0; i < count; ++i) {
        if (i) std::cout << ',';
        std::cout << samples[i];
    }
    std::cout << "]}";
}

void verify(const std::string &name, int arm, const DeviceObject<unsigned> &output,
            unsigned expected, const char *phase) {
    const unsigned actual = output.download();
    if (actual != expected) {
        throw std::runtime_error(name + " " + phase + (arm ? " live" : " fixed") +
                                 " expected " + std::to_string(expected) +
                                 " got " + std::to_string(actual));
    }
}

void run(std::ifstream &file, int repeats, int inner, cudaStream_t stream) {
    unsigned name_length;
    read(file, &name_length);
    if (name_length == 0 || name_length > 80) throw std::runtime_error("invalid control label");
    std::string name(name_length, '\0');
    read(file, name.data(), name.size());
    if (!std::all_of(name.begin(), name.end(), valid_label)) {
        throw std::runtime_error("invalid control label");
    }
    Packet packet{};
    std::array<unsigned, 2> expected{};
    read(file, packet.payload, kObservationWords);
    read(file, &packet.control);
    read(file, expected.data(), expected.size());

    DeviceObject<Packet> input;
    DeviceObject<unsigned> output;
    input.upload(packet);
    auto launch = [&](int arm) {
        choose<<<1, kWarpSize, 0, stream>>>(input.pointer, output.pointer, arm != 0);
        check(cudaPeekAtLastError());
    };

    std::array<cudaGraph_t, 2> graphs{};
    std::array<cudaGraphExec_t, 2> exec{};
    for (int arm = 0; arm < 2; ++arm) {
        for (int i = 0; i < kWarmup; ++i) launch(arm);
        check(cudaStreamSynchronize(stream));
        verify(name, arm, output, expected[arm], "before timing");
        check(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
        for (int i = 0; i < inner; ++i) launch(arm);
        check(cudaStreamEndCapture(stream, &graphs[arm]));
        check(cudaGraphInstantiate(&exec[arm], graphs[arm], 0));
    }

    cudaEvent_t start, finish;
    check(cudaEventCreate(&start));
    check(cudaEventCreate(&finish));
    std::array<std::vector<double>, 2> samples;
    std::vector<double> paired;
    for (int rep = -kWarmup; rep < repeats; ++rep) {
        for (int order = 0; order < 2; ++order) {
            const int arm = rep % 2 == 0 ? order : 1 - order;
            check(cudaEventRecord(start, stream));
            check(cudaGraphLaunch(exec[arm], stream));
            check(cudaEventRecord(finish, stream));
            check(cudaEventSynchronize(finish));
            float elapsed_ms;
            check(cudaEventElapsedTime(&elapsed_ms, start, finish));
            if (rep >= 0) samples[arm].push_back(1000. * elapsed_ms / inner);
        }
    }
    for (int arm = 0; arm < 2; ++arm) {
        check(cudaGraphLaunch(exec[arm], stream));
        check(cudaStreamSynchronize(stream));
        verify(name, arm, output, expected[arm], "after timing");
        check(cudaGraphExecDestroy(exec[arm]));
        check(cudaGraphDestroy(graphs[arm]));
    }
    check(cudaEventDestroy(start));
    check(cudaEventDestroy(finish));
    for (int rep = 0; rep < repeats; ++rep) {
        paired.push_back(samples[1][rep] - samples[0][rep]);
    }

    std::cout << "{\"fixture\":\"" << name << "\",\"kernel_scope\":\"decision_only\""
              << ",\"rule\":\"" << ((packet.control & kAggregate) ? "aggregate" : "highest")
              << "\",\"eligible_count\":" << __builtin_popcount(packet.control & 0xffffu)
              << ",\"record_bytes\":" << kRecordBytes << ",\"guarded_pressure_bytes\":" << kPressureBytes
              << ",\"control_bytes\":4,\"input_bytes\":" << kInputBytes << ",\"output_bytes\":" << kOutputBytes
              << ",\"exact_KV_bytes_in_timing\":0,\"fixed_action\":" << expected[0]
              << ",\"live_action\":" << expected[1] << ",\"verified_before_and_after_timing\":true"
              << ",\"repeats\":" << repeats << ",\"kernels_per_graph\":" << inner
              << ",\"event_us\":{\"fixed\":";
    print_stats(samples[0]);
    std::cout << ",\"live\":";
    print_stats(samples[1]);
    std::cout << ",\"paired_live_minus_fixed\":";
    print_stats(paired);
    std::cout << "}}" << std::endl;
}
}  // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 2 || argc > 4) {
            throw std::runtime_error("usage: microqueue controls.bin [repeats [kernels_per_graph]]");
        }
        const int repeats = argc >= 3 ? std::stoi(argv[2]) : 30;
        const int inner = argc == 4 ? std::stoi(argv[3]) : 128;
        if (repeats < 1 || inner < 1) throw std::runtime_error("timing counts must be positive");
        std::ifstream file(argv[1], std::ios::binary);
        char magic[8];
        read(file, magic, sizeof(magic));
        if (std::string(magic, sizeof(magic)) != "REKVMQ01") {
            throw std::runtime_error("invalid control magic");
        }
        unsigned fixtures;
        read(file, &fixtures);
        if (fixtures == 0 || fixtures > 1000) throw std::runtime_error("invalid fixture count");

        cudaStream_t stream;
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        std::cout << std::setprecision(8);
        for (unsigned i = 0; i < fixtures; ++i) run(file, repeats, inner, stream);
        check(cudaStreamDestroy(stream));
        if (file.peek() != std::ifstream::traits_type::eof()) {
            throw std::runtime_error("control file has trailing bytes");
        }
        return 0;
    } catch (const std::exception &failure) {
        std::cerr << failure.what() << std::endl;
        return 1;
    }
}

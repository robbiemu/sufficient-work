// Standalone CUDA event bench for the independently generated synthetic controls.
#include <cuda_runtime.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" int rekv_select(const void*, const void*, const void*, const void*, void*, int, int, void*);

namespace {
constexpr int kWarmup = 3;

void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}

template <typename T>
void read(std::ifstream& file, T* address, size_t n) {
    if (!file.read(reinterpret_cast<char*>(address), n * sizeof(T))) {
        throw std::runtime_error("invalid or truncated control file");
    }
}

template <typename T>
class Array {
public:
    explicit Array(size_t length) : count(length) {
        check(cudaMalloc(reinterpret_cast<void**>(&pointer), count * sizeof(T)));
    }
    ~Array() { cudaFree(pointer); }
    Array(const Array&) = delete;
    Array& operator=(const Array&) = delete;
    void upload(const T* source) {
        check(cudaMemcpy(pointer, source, count * sizeof(T), cudaMemcpyHostToDevice));
    }
    std::vector<T> download() const {
        std::vector<T> result(count);
        check(cudaMemcpy(result.data(), pointer, count * sizeof(T), cudaMemcpyDeviceToHost));
        return result;
    }
    T* pointer;
private:
    size_t count;
};

void print_stats(const std::vector<double>& samples) {
    auto values = samples;
    std::sort(values.begin(), values.end());
    auto n = values.size();
    double p50 = (values[(n - 1) / 2] + values[n / 2]) / 2;
    double p95 = values[static_cast<int>(std::ceil(.95 * n)) - 1];
    std::cout << "{\"p50\":" << p50 << ",\"p95\":" << p95 << ",\"samples\":[";
    for (size_t i = 0; i < samples.size(); i++) {
        if (i != 0) std::cout << ',';
        std::cout << samples[i];
    }
    std::cout << "]}";
}

void run_fixture(std::ifstream& file, int repeats, int inner, cudaStream_t stream) {
    constexpr int image_words = 1024, record_words = 32, heads = 6;
    uint32_t header[4];
    read(file, header, 4);
    int name_length = header[0], pool = header[1], mode = header[2], slots = header[3];
    if (name_length < 1 || name_length > 100 || pool < 1 || pool > 12 ||
        (mode != 1 && mode != 2) || slots < 1 || slots > pool) {
        throw std::runtime_error("invalid control shape");
    }
    std::string name(name_length, '\0');
    std::vector<uint32_t> image(image_words), tape(pool * record_words);
    std::vector<double> observation(slots * heads);
    std::vector<int32_t> expected[2] = {std::vector<int32_t>(3 * pool), std::vector<int32_t>(3 * pool)};
    double caps[2];
    read(file, name.data(), name.size());
    read(file, image.data(), image.size());
    read(file, tape.data(), tape.size());
    read(file, caps, 2);
    read(file, observation.data(), observation.size());
    read(file, expected[1].data(), expected[1].size());
    int measured_records = 0;
    for (int p = 0; p < pool; p++) {
        int32_t slot = static_cast<int32_t>(tape[p * record_words + 27]);
        if (slot >= slots) throw std::runtime_error("invalid control observation index");
        measured_records += slot >= 0;
        for (int d = 0; d < 3; d++) {
            expected[0][3 * p + d] = static_cast<int32_t>(tape[p * record_words + 28 + d]);
        }
    }

    Array<uint32_t> in(image.size()), cand(tape.size());
    Array<double> obs(observation.size()), scale(2);
    Array<int32_t> output(3 * pool);
    in.upload(image.data());
    cand.upload(tape.data());
    obs.upload(observation.data());
    scale.upload(caps);
    auto launch = [&](int arm) {
        auto rc = rekv_select(in.pointer, cand.pointer, obs.pointer, scale.pointer, output.pointer,
                              pool, arm == 0 ? 0 : mode, reinterpret_cast<void*>(stream));
        check(static_cast<cudaError_t>(rc));
    };

    cudaGraph_t graph[2];
    cudaGraphExec_t graph_exec[2];
    for (int arm = 0; arm < 2; arm++) {
        for (int i = 0; i < kWarmup; i++) launch(arm);
        check(cudaStreamSynchronize(stream));
        if (output.download() != expected[arm]) throw std::runtime_error(name + ": control mismatch");
        check(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
        for (int i = 0; i < inner; i++) launch(arm);
        check(cudaStreamEndCapture(stream, &graph[arm]));
        check(cudaGraphInstantiate(&graph_exec[arm], graph[arm], 0));
    }

    cudaEvent_t start, finish;
    check(cudaEventCreate(&start));
    check(cudaEventCreate(&finish));
    std::vector<double> samples[2], paired;
    for (int rep = -kWarmup; rep < repeats; rep++) {
        for (int i = 0; i < 2; i++) {
            int arm = (rep % 2 == 0) ? i : 1 - i;
            check(cudaEventRecord(start, stream));
            check(cudaGraphLaunch(graph_exec[arm], stream));
            check(cudaEventRecord(finish, stream));
            check(cudaEventSynchronize(finish));
            float ms = 0.f;
            check(cudaEventElapsedTime(&ms, start, finish));
            if (rep >= 0) samples[arm].push_back(1000. * ms / inner);
        }
    }
    for (int arm = 0; arm < 2; arm++) {
        check(cudaGraphLaunch(graph_exec[arm], stream));
        check(cudaStreamSynchronize(stream));
        if (output.download() != expected[arm]) throw std::runtime_error(name + ": timed result changed");
        check(cudaGraphExecDestroy(graph_exec[arm]));
        check(cudaGraphDestroy(graph[arm]));
    }
    check(cudaEventDestroy(start));
    check(cudaEventDestroy(finish));
    for (int rep = 0; rep < repeats; rep++) paired.push_back(samples[1][rep] - samples[0][rep]);

    std::cout << "{\"fixture\":\"" << name << "\",\"pool\":" << pool
              << ",\"rule\":\"" << (mode == 1 ? "split_K8_V4" : "centered_Q")
              << "\",\"inner\":" << inner << ",\"repeats\":" << repeats
              << ",\"image_bytes\":4096,\"coefficient_bytes\":" << 128 * pool
              << ",\"scale_bytes\":16,\"observation_bytes\":" << 48 * measured_records
              << ",\"output_bytes\":" << 12 * pool
              << ",\"verified_before_and_after_timing\":true,\"event_us\":{\"fixed\":";
    print_stats(samples[0]);
    std::cout << ",\"live\":";
    print_stats(samples[1]);
    std::cout << ",\"paired_live_minus_fixed\":";
    print_stats(paired);
    std::cout << "}}" << std::endl;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2 || argc > 4) throw std::runtime_error("usage: time_native controls.bin [repeats [inner]]");
        int repeats = argc >= 3 ? std::stoi(argv[2]) : 20;
        int inner = argc == 4 ? std::stoi(argv[3]) : 128;
        if (repeats < 1 || inner < 1) throw std::runtime_error("timing counts must be positive");
        std::ifstream input(argv[1], std::ios::binary);
        char magic[8];
        read(input, magic, 8);
        if (std::string(magic, 8) != "REKVLT01") throw std::runtime_error("invalid control file");
        uint32_t count = 0;
        read(input, &count, 1);
        if (count < 1 || count > 1000) throw std::runtime_error("invalid fixture count");
        cudaStream_t stream;
        check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        for (uint32_t i = 0; i < count; i++) run_fixture(input, repeats, inner, stream);
        check(cudaStreamDestroy(stream));
        if (input.peek() != std::ifstream::traits_type::eof()) {
            throw std::runtime_error("control file has trailing bytes");
        }
        return 0;
    } catch (const std::exception& failure) {
        std::cerr << failure.what() << std::endl;
        return 1;
    }
}

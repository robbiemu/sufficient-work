// Reuse the corrected two-tail selector and its validated fixtures.
#define main archived_selector_main
#include "swap_two.cu"
#undef main

#include <array>
#include <chrono>
#include <stdexcept>
#include <string>

namespace {
constexpr int group_max = 32, rank_offset = 33, cursor_offset = 81;
constexpr unsigned full_warp = 0xffffffffu;
constexpr uint16_t none = 0xffff;

struct alignas(128) Lists {
    uint8_t bytes[128];
};
struct Next {
    uint16_t id;
    uint8_t head, cursor;
};
static_assert(sizeof(Lists) == 128 && sizeof(Next) == 4);

HD uint16_t page_id(const Lists &lists, int slot) {
    const auto b = &lists.bytes[1 + 2*slot];
    return uint16_t(b[0] | (b[1] << 8));
}

HD int rank_slot(const Lists &lists, int head, int rank) {
    return (lists.bytes[rank_offset + head*8 + rank/2] >> (4*(rank & 1))) & 15;
}

template <bool observe>
__global__ void next(const Lists *all, const Packet *inputs, Next *answer) {
    const int lane = threadIdx.x, group = blockIdx.x;
    const auto &lists = all[group];
    if constexpr (!observe) {
        if (lane == 0) answer[group] = {page_id(lists, 0), 0, 0};
        return;
    }
    double pressure = lane < HEADS ? inputs[group].snap[lane] : .05;
    int head = lane;
    // Reduce the six pressures. Keep the earlier head on a tie.
    for (int offset = 4; offset > 0; offset /= 2) {
        const double other = __shfl_down_sync(full_warp, pressure, offset);
        const int other_head = __shfl_down_sync(full_warp, head, offset);
        if (other > pressure || (other == pressure && other_head < head)) {
            pressure = other;
            head = other_head;
        }
    }
    const int failing = __shfl_sync(full_warp, head, 0);
    const double top = __shfl_sync(full_warp, pressure, 0);
    if (top <= .05) {
        if (lane == 0) answer[group] = {none, 0, 0};
        return;
    }
    const int slot = lane < SLOTS ? rank_slot(lists, failing, lane) : 0;
    const unsigned seen = lists.bytes[87] | (lists.bytes[88] << 8);
    const unsigned ready = __ballot_sync(full_warp,
        lane < lists.bytes[0] && lane >= lists.bytes[cursor_offset + failing] && !((seen >> slot) & 1u));
    if (lane == 0) {
        const int rank = __ffs(ready) - 1;
        answer[group] = ready ? Next{page_id(lists, rank_slot(lists, failing, rank)), uint8_t(failing), uint8_t(rank + 1)}
                              : Next{none, uint8_t(failing), 0};
    }
}

Next switch_oracle(const Lists &lists, const Packet &input) {
    const int head = std::max_element(input.snap, input.snap + HEADS) - input.snap;
    if (input.snap[head] <= .05) return {none, 0, 0};
    const unsigned seen = lists.bytes[87] | (lists.bytes[88] << 8);
    for (int rank = lists.bytes[cursor_offset+head]; rank < lists.bytes[0]; ++rank) {
        const int slot = rank_slot(lists, head, rank);
        if (!((seen >> slot) & 1u))
            return {page_id(lists, slot), uint8_t(head), uint8_t(rank + 1)};
    }
    return {none, uint8_t(head), 0};
}

template <class Kernel>
void resources(const char *name, Kernel kernel) {
    cudaFuncAttributes a{};
    CK(cudaFuncGetAttributes(&a, kernel));
    printf("{\"selector_kernel\":\"%s\",\"shared_B\":%zu,\"local_B_per_thread\":%zu,\"registers_per_thread\":%d}\n",
           name, a.sharedSizeBytes, a.localSizeBytes, a.numRegs);
}

void measure(const std::vector<Fixture> &fixtures, int groups, int samples, int nodes, int fixture) {
    // Existing golden synthetic packets drive both native proposals. Cheap
    // switching uses static permutations of the same IDs so it reads a
    // full rank packet without needing hidden operands or online ranking.
    std::vector<Packet> inputs(groups);
    std::vector<Lists> lists(groups);
    for (int g = 0; g < groups; ++g) {
        const auto &entry = fixtures[g % fixtures.size()];
        inputs[g] = entry.input;
        auto &b = lists[g].bytes;
        const int count = (bits(entry.input, 0) >> 7) & 31;
        b[0] = count;
        for (int p = 0; p < count; ++p) {
            const uint16_t id = fixed_id(entry.input, p);
            b[1+2*p] = id & 255;
            b[2+2*p] = id >> 8;
            for (int h = 0; h < HEADS; ++h)
                b[rank_offset+h*8+p/2] |= ((p+h) % count) << (4*(p&1));
        }
        const unsigned seen = (1u << (g % count)) - 1u;
        b[87] = seen & 255;
        b[88] = seen >> 8;
    }
    Packet *device_inputs;
    Actions *actions;
    Lists *device_lists;
    Next *answers;
    CK(cudaMalloc(&device_inputs, groups * sizeof(Packet)));
    CK(cudaMalloc(&actions, groups * sizeof(Actions)));
    CK(cudaMalloc(&device_lists, groups * sizeof(Lists)));
    CK(cudaMalloc(&answers, groups * sizeof(Next)));
    CK(cudaMemcpy(device_inputs, inputs.data(), groups * sizeof(Packet), cudaMemcpyHostToDevice));
    CK(cudaMemcpy(device_lists, lists.data(), groups * sizeof(Lists), cudaMemcpyHostToDevice));

    cudaStream_t stream;
    CK(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
    const char *names[] = {"fixed_next", "cheap_next", "fixed_order", "live_two_tail"};
    auto launch = [&](int arm) {
        switch (arm) {
            case 0: next<false><<<groups, 32, 0, stream>>>(device_lists, device_inputs, answers); break;
            case 1: next<true><<<groups, 32, 0, stream>>>(device_lists, device_inputs, answers); break;
            case 2: select_batch<false><<<groups, THREADS, 0, stream>>>(device_inputs, actions); break;
            case 3: select_batch<true><<<groups, THREADS, 0, stream>>>(device_inputs, actions); break;
        }
    };
    for (int arm = 0; arm < 4; ++arm) {
        launch(arm);
        CK(cudaGetLastError()); CK(cudaStreamSynchronize(stream));
        if (arm < 2) {
            std::vector<Next> got(groups);
            CK(cudaMemcpy(got.data(), answers, groups * sizeof(Next), cudaMemcpyDeviceToHost));
            for (int g = 0; g < groups; ++g) {
                const Next target = arm ? switch_oracle(lists[g], inputs[g]) : Next{page_id(lists[g], 0), 0, 0};
                if (memcmp(&got[g], &target, sizeof(Next))) throw std::runtime_error("cheap selector disagrees with CPU");
            }
        } else {
            std::vector<Actions> got(groups);
            CK(cudaMemcpy(got.data(), actions, groups * sizeof(Actions), cudaMemcpyDeviceToHost));
            for (int g = 0; g < groups; ++g) {
                const auto &row = fixtures[g % fixtures.size()];
                const auto &target = arm == 3 ? row.live : row.fixed;
                if (memcmp(&target, &got[g], sizeof(Actions))) throw std::runtime_error("native proposal disagrees with golden fixture");
            }
        }
    }
    printf("{\"selection_audit\":true,\"groups\":%d,\"fixture\":%d,\"mismatches\":0}\n", groups, fixture);

    constexpr int warmup = 4;
    std::array<cudaGraph_t, 4> graphs{};
    std::array<cudaGraphExec_t, 4> kernels{};
    std::array<std::vector<double>, 4> event_us, wall_us;
    cudaEvent_t start, end;
    CK(cudaEventCreate(&start)); CK(cudaEventCreate(&end));
    for (int arm = 0; arm < 4; ++arm) {
        CK(cudaStreamBeginCapture(stream, cudaStreamCaptureModeThreadLocal));
        for (int i = 0; i < nodes; ++i) launch(arm);
        CK(cudaStreamEndCapture(stream, &graphs[arm]));
        CK(cudaGraphInstantiateWithFlags(&kernels[arm], graphs[arm], 0));
    }
    for (int j = -warmup; j < samples; ++j) {
        for (int k = 0; k < 4; ++k) {
            const int arm = (j + warmup + (j % 2 ? 4-k : k)) % 4;
            CK(cudaEventRecord(start, stream));
            const auto before = std::chrono::steady_clock::now();
            CK(cudaGraphLaunch(kernels[arm], stream)); CK(cudaEventRecord(end, stream));
            CK(cudaEventSynchronize(end));
            const auto elapsed = std::chrono::steady_clock::now() - before;
            if (j < 0) continue;
            float ms = 0.;
            CK(cudaEventElapsedTime(&ms, start, end));
            event_us[arm].push_back(ms * 1000. / nodes);
            wall_us[arm].push_back(std::chrono::duration<double, std::micro>(elapsed).count()/nodes);
        }
    }
    for (int arm = 0; arm < 4; ++arm) {
        printf("{\"arm\":\"%s\",\"groups\":%d,\"fixture\":%d,\"graph_nodes\":%d,\"warmup\":%d,\"event_us\":[",
               names[arm], groups, fixture, nodes, warmup);
        for (int i = 0; i < samples; ++i) printf("%s%.6f", i ? "," : "", event_us[arm][i]);
        printf("],\"wall_us\":[");
        for (int i = 0; i < samples; ++i) printf("%s%.6f", i ? "," : "", wall_us[arm][i]);
        puts("]}");
        CK(cudaGraphExecDestroy(kernels[arm])); CK(cudaGraphDestroy(graphs[arm]));
    }
    CK(cudaEventDestroy(start)); CK(cudaEventDestroy(end));
    CK(cudaFree(device_inputs)); CK(cudaFree(actions)); CK(cudaFree(device_lists));
    CK(cudaFree(answers)); CK(cudaStreamDestroy(stream));
}
}  // namespace

int main(int argc, char **argv) {
    if (argc < 2 || argc > 4) return 1;
    auto samples = argc > 2 ? std::stoi(argv[2]) : 30;
    auto nodes = argc > 3 ? std::stoi(argv[3]) : 64;
    if (samples < 1 || nodes < 1) return 1;
    FILE *f = fopen(argv[1], "rb");
    if (!f) return 2;
    std::vector<Fixture> source;
    Fixture item;
    while (fread(&item, sizeof(item), 1, f) == 1) {
        const int count = (bits(item.input, 0) >> 7) & 31;
        if (count < 1 || count > SLOTS) throw std::runtime_error("unsupported empty or oversized fixture");
        testcpu(item, source.size());
        source.push_back(item);
    }
    fclose(f);
    if (source.empty()) return 2;

    resources("fixed_next", next<false>);
    resources("cheap_next", next<true>);
    resources("fixed_order", select_batch<false>);
    resources("live_two_tail", select_batch<true>);
    printf("{\"synthetic_fixtures\":%zu,\"initial_rank_pack_B\":%zu,\"observed_pressure_B\":%zu,"
           "\"next_output_B\":%zu,\"full_proposal_input_B\":%zu,\"full_proposal_output_B\":%zu}\n",
           source.size(), sizeof(Lists), HEADS*sizeof(double), sizeof(Next), sizeof(Packet), sizeof(Actions));

    // Keep the six previously timed individual cases visible.
    for (size_t i = 0; i < std::min(size_t(6), source.size()); ++i) measure({source[i]}, 1, samples, nodes, i);
    measure(source, group_max, samples, nodes, -1);
}

#include <cuda_runtime.h>
#include <vector>

namespace {

__global__ void choose_branch(cudaGraphConditionalHandle repair, cudaGraphConditionalHandle dense,
                              const int* checks, const int* selected, const float* pressure,
                              int budget, bool has_dense) {
    if (budget) {
        const int step = *checks - 1;
        cudaGraphSetConditional(repair, step >= 0 && step < budget && selected[step] >= 0);
    }
    if (has_dense) {
        bool failed = false;
        for (int h = 0; h < 6; ++h) {
            const float p = pressure[h];
            failed |= !(p >= 0.0f && p <= 0.04999999701976776f);
        }
        cudaGraphSetConditional(dense, failed);
    }
}

cudaError_t find_sink(cudaGraph_t graph, cudaGraphNode_t* sink) {
    size_t count = 0;
    *sink = nullptr;
    auto error = cudaGraphGetNodes(graph, nullptr, &count);
    if (error != cudaSuccess || count == 0) return error;
    std::vector<cudaGraphNode_t> nodes(count);
    error = cudaGraphGetNodes(graph, nodes.data(), &count);
    if (error != cudaSuccess) return error;
    for (const auto node : nodes) {
        size_t dependents = 0;
        error = cudaGraphNodeGetDependentNodes(node, nullptr, nullptr, &dependents);
        if (error != cudaSuccess) return error;
        if (dependents == 0) {
            if (*sink) return cudaErrorInvalidValue;
            *sink = node;
        }
    }
    return *sink ? cudaSuccess : cudaErrorInvalidValue;
}

}  // namespace

extern "C" cudaError_t rekv_capture_begin(cudaGraph_t graph, cudaStream_t stream) {
    cudaGraphNode_t predecessor = nullptr;
    auto error = find_sink(graph, &predecessor);
    if (error != cudaSuccess) return error;
    return cudaStreamBeginCaptureToGraph(stream, graph, predecessor ? &predecessor : nullptr,
                                         nullptr, predecessor ? 1 : 0, cudaStreamCaptureModeThreadLocal);
}

extern "C" cudaError_t rekv_capture_end(cudaStream_t stream) {
    cudaGraph_t graph = nullptr;
    return cudaStreamEndCapture(stream, &graph);
}

extern "C" cudaError_t rekv_add_branch(cudaGraph_t graph, cudaGraphConditionalHandle handle,
                                      bool loop, cudaGraph_t* body) {
    cudaGraphNode_t predecessor = nullptr;
    auto error = find_sink(graph, &predecessor);
    if (error != cudaSuccess) return error;
    if (!predecessor) return cudaErrorInvalidValue;
    cudaGraphNode_t node;
    cudaGraphNodeParams params = {cudaGraphNodeTypeConditional};
    params.conditional.handle = handle;
    params.conditional.type = loop ? cudaGraphCondTypeWhile : cudaGraphCondTypeIf;
    params.conditional.size = 1;
    error = cudaGraphAddNode(&node, graph, &predecessor, nullptr, 1, &params);
    if (error == cudaSuccess) *body = params.conditional.phGraph_out[0];
    return error;
}

extern "C" cudaError_t rekv_gate(cudaStream_t stream, cudaGraphConditionalHandle repair,
                                cudaGraphConditionalHandle dense, const int* checks,
                                const int* selected, const float* pressure, int budget, bool has_dense) {
    choose_branch<<<1, 1, 0, stream>>>(repair, dense, checks, selected, pressure, budget, has_dense);
    return cudaGetLastError();
}

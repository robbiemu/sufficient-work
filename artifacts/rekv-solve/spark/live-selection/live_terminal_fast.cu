// FP32 shortlist forecast. Input encoding and fixed staging match live_terminal.cu.
// V is common to every head and choice, so residual comparisons can use V-scaled units.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>

namespace {
constexpr int kHeads = 6;
constexpr int kWidth = 128;
constexpr int kImageWords = 1024;
constexpr int kMainWords = kHeads * (kWidth + 1);
constexpr int kAnchor = kMainWords + 8 * kHeads;
constexpr int kInitialMass = kAnchor + kWidth;
constexpr int kRecordWords = 32;
constexpr int kRecordFixed = 28;
constexpr int kRecordObserved = 27;
constexpr int kMaxPool = 12;
constexpr int kChoices = 1 + 3 * kMaxPool;
constexpr int kThreads = 256;
constexpr float kTarget = 0.05f;

__device__ double word_pair(uint32_t lo, uint32_t hi) {
    return __longlong_as_double(static_cast<long long>((uint64_t(hi) << 32) | lo));
}

__device__ double compact_coefficient(uint64_t trio, int index) {
    uint64_t code = (trio >> (21 * index)) & ((uint64_t(1) << 21) - 1);
    return __longlong_as_double(static_cast<long long>(code << 42));
}

__device__ float bf16_center(float x) {
    uint32_t bits = __float_as_uint(x);
    bits += 0x7fffu + ((bits >> 16) & 1u);
    return __uint_as_float(bits & 0xffff0000u);
}

__device__ float warp_sum(float v) {
    #pragma unroll
    for (int offset = 16; offset > 0; offset /= 2) {
        v += __shfl_down_sync(0xffffffffu, v, offset);
    }
    return v;
}

struct Rank {
    float excess;
    int price;
    int pattern;
};

__device__ Rank better(Rank a, Rank b) {
    if (b.price < 0) return a;
    if (a.price < 0) return b;
    bool pass_a = a.excess <= 0.0f;
    bool pass_b = b.excess <= 0.0f;
    if (pass_a != pass_b) return pass_a ? a : b;
    if (pass_a && a.price != b.price) return a.price < b.price ? a : b;
    if (a.excess != b.excess) return a.excess < b.excess ? a : b;
    if (a.price != b.price) return a.price < b.price ? a : b;
    return a.pattern < b.pattern ? a : b;
}

__device__ Rank warp_best(Rank r) {
    #pragma unroll
    for (int offset = 16; offset > 0; offset /= 2) {
        Rank other = {__shfl_down_sync(0xffffffffu, r.excess, offset),
                      __shfl_down_sync(0xffffffffu, r.price, offset),
                      __shfl_down_sync(0xffffffffu, r.pattern, offset)};
        r = better(r, other);
    }
    return r;
}

template <int Mode>
__global__ void terminal(const volatile uint32_t* image,
                         const volatile uint32_t* tape,
                         const volatile double* observations,
                         const volatile double* caps,
                         int32_t* output, int pool) {
    __shared__ volatile uint32_t img[kImageWords];
    __shared__ volatile uint32_t records[kMaxPool * kRecordWords];
    __shared__ volatile double measured[kMaxPool * kHeads];
    __shared__ volatile double scales[2];
    __shared__ float z[kHeads], risk[kHeads], slack[kHeads], t[kHeads];
    __shared__ float gain[kChoices][kHeads], dz[kChoices][kHeads];
    __shared__ int price[kChoices];
    __shared__ Rank ranked[kThreads / 32];
    __shared__ int32_t result;

    const int thread = threadIdx.x;
    const int head = thread / 32;
    const int lane = thread % 32;

    // Volatile loads and shared staging are common to the two timed arms.
    for (int i = thread; i < kImageWords; i += kThreads) {
        img[i] = image[i];
    }
    for (int i = thread; i < pool * kRecordWords; i += kThreads) {
        records[i] = tape[i];
    }
    if (thread < 2) scales[thread] = caps[thread];
    __syncthreads();

    if (thread < pool * kHeads) {
        int record = thread / kHeads;
        int slot = static_cast<int32_t>(records[record * kRecordWords + kRecordObserved]);
        measured[thread] = slot >= 0 ? observations[slot * kHeads + thread % kHeads] : 0.0;
    }
    __syncthreads();

    if constexpr (Mode != 0) {
        const float v = scales[0], u = scales[1];
        if (head < kHeads) {
            int base = head * (kWidth + 1);
            float mass = __uint_as_float(img[base]);
            float inverse = __frcp_rn(mass);
            float y2 = 0.0f, e2 = 0.0f, distance2 = 0.0f;
            #pragma unroll
            for (int d = lane; d < kWidth; d += 32) {
                float q = __uint_as_float(img[base + 1 + d]) * inverse;
                float y = bf16_center(q);
                float e = q - y;
                y2 += y * y;
                e2 += e * e;
                if constexpr (Mode == 2) {
                    float centered = y - __uint_as_float(img[kAnchor + d]);
                    distance2 += centered * centered;
                }
            }
            y2 = warp_sum(y2);
            e2 = warp_sum(e2);
            if constexpr (Mode == 2) distance2 = warp_sum(distance2);
            if (lane == 0) {
                int b = kMainWords + 2 * head;
                float a_left = word_pair(img[b], img[b + 1]);
                b += 2 * kHeads;
                float b_left = word_pair(img[b], img[b + 1]);
                b += 2 * kHeads;
                float numeric = word_pair(img[b], img[b + 1]);
                b += 2 * kHeads;
                float weight = word_pair(img[b], img[b + 1]);
                float e = numeric + 0x1p-28f * weight;
                float cap = sqrtf(y2) + kTarget * v;
                z[head] = mass;
                slack[head] = kTarget * v - sqrtf(e2);
                t[head] = cap;
                if constexpr (Mode == 2) {
                    int init = kInitialMass + 2 * head;
                    z[head] = mass > 0.0f ? word_pair(img[init], img[init + 1]) : -1.0f;
                    t[head] = sqrtf(distance2);
                }
                risk[head] = (a_left + t[head] * b_left + e * (u + cap)) - slack[head] * mass;
                gain[0][head] = 0.0f;
                dz[0][head] = 0.0f;
            }
        }
        if (thread == 0) price[0] = 0;
        __syncthreads();

        if (thread < pool * kHeads) {
            int page = thread / kHeads;
            int h = thread % kHeads;
            int base = page * kRecordWords;
            int first = 1 + 3 * page;
            if constexpr (Mode == 2) {
                float a = word_pair(0, records[base + h]);
                float b = word_pair(0, records[base + kHeads + h]);
                gain[first + 2][h] = a + t[h] * b;
                dz[first + 2][h] = 0.0f;
                if (h == 0) {
                    price[first] = -1;
                    price[first + 1] = -1;
                    price[first + 2] = records[base + 25] == 0 ? 16384 : -1;
                }
            } else {
                uint64_t trio = (uint64_t(records[base + 2 * h + 1]) << 32) | records[base + 2 * h];
                float a = compact_coefficient(trio, 0);
                float b = compact_coefficient(trio, 1);
                float c = compact_coefficient(trio, 2);
                float c_snap = __uint_as_float(records[base + 12 + h]);
                float delta = __uint_as_float(records[base + 18 + h]);
                int old = records[base + 25];
                int observed = static_cast<int32_t>(records[base + kRecordObserved]);
                float key = a + t[h] * b;
                float value = old == 1 ? (observed >= 0 ? measured[thread] : c_snap) : c;
                gain[first][h] = (key + (old == 0 ? c - c_snap : 0.0f)) + slack[h] * delta;
                gain[first + 1][h] = value;
                gain[first + 2][h] = (key + c) + slack[h] * delta;
                dz[first][h] = delta;
                dz[first + 1][h] = 0.0f;
                dz[first + 2][h] = delta;
                if (h == 0) {
                    price[first] = old == 0 ? 10880 : old == 2 ? 16384 : -1;
                    price[first + 1] = old == 0 ? 12800 : old == 1 ? 16384 : -1;
                    price[first + 2] = old == 0 ? 16384 : -1;
                }
            }
        }
        __syncthreads();

        const int n = 1 + 3 * pool;
        Rank best = {0.0f, -1, 0};
        for (int pattern = thread; pattern < n * n; pattern += kThreads) {
            int i = pattern / n;
            int j = pattern % n;
            bool distinct = i > 0 && j > i && (i - 1) / 3 != (j - 1) / 3;
            if ((!distinct && j != 0) || price[i] < 0 || price[j] < 0) continue;
            float excess = -INFINITY;
            bool valid = true;
            #pragma unroll
            for (int h = 0; h < kHeads; h++) {
                float mass = (z[h] + dz[i][h]) + dz[j][h];
                float residual = __fdividef((risk[h] - gain[i][h]) - gain[j][h], mass);
                valid &= z[h] > 0.0f && mass > 0.0f && isfinite(residual);
                excess = fmaxf(excess, residual);
            }
            if (valid) best = better(best, {excess, price[i] + price[j], pattern});
        }
        best = warp_best(best);
        if (lane == 0) ranked[head] = best;
        __syncthreads();
        if (head == 0) {
            best = lane < kThreads / 32 ? ranked[lane] : Rank{0.0f, -1, 0};
            best = warp_best(best);
            if (lane == 0) result = best.price >= 0 ? best.pattern : -1;
        }
        __syncthreads();

        if (thread < pool) {
            if (result < 0) {
                for (int field = 0; field < 3; field++) {
                    output[3 * thread + field] = records[thread * kRecordWords + kRecordFixed + field];
                }
                return;
            }
            int option = thread == 0 ? result / n : thread == 1 ? result % n : 0;
            int page = -1, old = -1, next = -1;
            if (option != 0) {
                int base = ((option - 1) / 3) * kRecordWords;
                page = records[base + 24];
                old = records[base + 25];
                next = old | (1 + (option - 1) % 3);
            }
            output[3 * thread] = page;
            output[3 * thread + 1] = old;
            output[3 * thread + 2] = next;
        }
    } else {
        if (thread < pool) {
            for (int field = 0; field < 3; field++) {
                output[3 * thread + field] = records[thread * kRecordWords + kRecordFixed + field];
            }
        }
    }
}
}  // namespace

extern "C" int rekv_select(const void* image, const void* tape, const void* observations,
                           const void* caps, void* output, int pool, int live, void* stream) {
    if (pool < 1 || pool > kMaxPool) return int(cudaErrorInvalidValue);
    auto img = static_cast<const uint32_t*>(image);
    auto records = static_cast<const uint32_t*>(tape);
    auto obs = static_cast<const double*>(observations);
    auto scale = static_cast<const double*>(caps);
    auto out = static_cast<int32_t*>(output);
    auto cuda_stream = static_cast<cudaStream_t>(stream);
    if (live == 2) {
        terminal<2><<<1, kThreads, 0, cuda_stream>>>(img, records, obs, scale, out, pool);
    } else if (live == 1) {
        terminal<1><<<1, kThreads, 0, cuda_stream>>>(img, records, obs, scale, out, pool);
    } else {
        terminal<0><<<1, kThreads, 0, cuda_stream>>>(img, records, obs, scale, out, pool);
    }
    return int(cudaPeekAtLastError());
}

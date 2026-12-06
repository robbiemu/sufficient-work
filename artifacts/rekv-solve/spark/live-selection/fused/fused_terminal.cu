// Match the ordinary FP64 delta and FP32 checkpoint from split_device.py, then
// consume the refreshed state in the same CTA. Forecasts remain advisory.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>

namespace {
constexpr int kHeads = 6;
constexpr int kWidth = 128;
constexpr int kImageWords = 1024;
constexpr int kMainWords = kHeads * (kWidth + 1);
constexpr int kAuxWords = 8 * kHeads;
constexpr int kAnchor = kMainWords + 8 * kHeads;
constexpr int kInitialMass = kAnchor + kWidth;
constexpr int kRecordWords = 32;
constexpr int kRecordFixed = 28;
constexpr int kRecordObserved = 27;
constexpr int kMaxPool = 12;
constexpr int kChoices = 1 + 3 * kMaxPool;
constexpr int kThreads = 256;
constexpr float kTarget = 0.05f;
constexpr int kPrepared = -1;
constexpr int kProjectionWords = 4 * kHeads;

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

struct Projection {
    float mass;
    float risk;
    float slack;
    float radius;
};

template <bool Centered>
__device__ Projection project(const volatile uint32_t* image, int head, int lane,
                              float v, float u) {
    const int base = head * (kWidth + 1);
    const float mass = __uint_as_float(image[base]);
    const float inverse = __frcp_rn(mass);
    float y2 = 0.0f, e2 = 0.0f, distance2 = 0.0f;
    #pragma unroll
    for (int d = lane; d < kWidth; d += 32) {
        const float q = __uint_as_float(image[base + 1 + d]) * inverse;
        const float y = bf16_center(q);
        const float e = q - y;
        y2 += y * y;
        e2 += e * e;
        if constexpr (Centered) {
            const float displacement = y - __uint_as_float(image[kAnchor + d]);
            distance2 += displacement * displacement;
        }
    }
    y2 = warp_sum(y2);
    e2 = warp_sum(e2);
    if constexpr (Centered) distance2 = warp_sum(distance2);
    if (lane != 0) return {};

    int b = kMainWords + 2 * head;
    const float a_left = word_pair(image[b], image[b + 1]);
    b += 2 * kHeads;
    const float b_left = word_pair(image[b], image[b + 1]);
    b += 2 * kHeads;
    const float numeric = word_pair(image[b], image[b + 1]);
    b += 2 * kHeads;
    const float weight = word_pair(image[b], image[b + 1]);
    const float e = numeric + 0x1p-28f * weight;
    const float cap = sqrtf(y2) + kTarget * v;
    Projection p{mass, 0.0f, kTarget * v - sqrtf(e2), cap};
    if constexpr (Centered) {
        const int init = kInitialMass + 2 * head;
        p.mass = mass > 0.0f ? word_pair(image[init], image[init + 1]) : -1.0f;
        p.radius = sqrtf(distance2);
    }
    p.risk = (a_left + p.radius * b_left + e * (u + cap)) - p.slack * mass;
    return p;
}

template <bool Centered>
__global__ void collect(const uint32_t* image, const double* caps, uint32_t* states) {
    const int head = threadIdx.x / 32;
    const int lane = threadIdx.x % 32;
    if (head < kHeads) {
        const Projection p = project<Centered>(image, head, lane, caps[0], caps[1]);
        if (lane == 0) {
            uint32_t* words = states + 4 * head;
            words[0] = __float_as_uint(p.mass);
            words[1] = __float_as_uint(p.risk);
            words[2] = __float_as_uint(p.slack);
            words[3] = __float_as_uint(p.radius);
        }
    }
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

template <int Mode, int Active, int StaticPool>
__global__ void terminal(const volatile uint32_t* image,
                         const volatile uint32_t* tape,
                         const volatile double* observations,
                         const volatile double* caps,
                         int32_t* output, int pool, const double* delta,
                         const uint32_t* aux, uint32_t* checkpoint) {
    constexpr int words = Active == kPrepared ? kProjectionWords : kImageWords;
    __shared__ volatile uint32_t img[words];
    __shared__ volatile uint32_t records[kMaxPool * kRecordWords];
    __shared__ volatile double measured[kMaxPool * kHeads];
    __shared__ volatile double scales[2];
    __shared__ float z[kHeads], risk[kHeads], slack[kHeads], t[kHeads];
    __shared__ float gain[kHeads][kChoices], dz[kHeads][kChoices];
    __shared__ int price[kChoices];
    __shared__ Rank ranked[kThreads / 32];
    __shared__ int32_t result;

    const int thread = threadIdx.x;
    const int head = thread / 32;
    const int lane = thread % 32;

    // Preserve the same checkpoint and padding in both arms. A one- or
    // two-action wave matches the original order of binary64 additions.
    for (int i = thread; i < words; i += kThreads) {
        uint32_t bits = image[i];
        if constexpr (Active > 0) {
            if (i < kMainWords) {
                double difference = delta[i];
                if constexpr (Active == 2) difference += delta[kMainWords + i];
                const double previous = __uint_as_float(bits);
                bits = __float_as_uint(__double2float_rn(previous + difference));
            } else if (i < kMainWords + kAuxWords) {
                bits = aux[i - kMainWords];
            }
            checkpoint[i] = bits;
        }
        img[i] = bits;
    }
    for (int i = thread; i < pool * kRecordWords; i += kThreads) {
        const uint32_t word = tape[i];
        records[i] = word;
        if constexpr (Active == kPrepared) {
            const int slot = static_cast<int32_t>(word);
            if (i % kRecordWords == kRecordObserved && slot >= 0) {
                const int record = i / kRecordWords;
                #pragma unroll
                for (int h = 0; h < kHeads; h++) {
                    measured[record * kHeads + h] = observations[slot * kHeads + h];
                }
            }
        }
    }
    if constexpr (Active != kPrepared) {
        if (thread < 2) scales[thread] = caps[thread];
    }
    __syncthreads();

    if constexpr (Active != kPrepared) {
        if (thread < pool * kHeads) {
            int record = thread / kHeads;
            int slot = static_cast<int32_t>(records[record * kRecordWords + kRecordObserved]);
            measured[thread] = slot >= 0 ? observations[slot * kHeads + thread % kHeads] : 0.0;
        }
        __syncthreads();
    }

    if constexpr (Mode != 0) {
        if constexpr (Active == kPrepared) {
            if (thread < kHeads) {
                const volatile uint32_t* p = img + 4 * thread;
                z[thread] = __uint_as_float(p[0]);
                risk[thread] = __uint_as_float(p[1]);
                slack[thread] = __uint_as_float(p[2]);
                t[thread] = __uint_as_float(p[3]);
                gain[thread][0] = 0.0f;
                dz[thread][0] = 0.0f;
            }
        } else {
            const float v = scales[0], u = scales[1];
            if (head < kHeads) {
                const Projection p = project<Mode == 2>(img, head, lane, v, u);
                if (lane == 0) {
                    z[head] = p.mass;
                    risk[head] = p.risk;
                    slack[head] = p.slack;
                    t[head] = p.radius;
                    gain[head][0] = 0.0f;
                    dz[head][0] = 0.0f;
                }
            }
        }
        if (thread == 0) price[0] = 0;
        if constexpr (Active != kPrepared) __syncthreads();

        if (thread < pool * kHeads) {
            int page = thread / kHeads;
            int h = thread % kHeads;
            int base = page * kRecordWords;
            int first = 1 + 3 * page;
            const float radius = Active == kPrepared ? __uint_as_float(img[4 * h + 3]) : t[h];
            if constexpr (Mode == 2) {
                float a = word_pair(0, records[base + h]);
                float b = word_pair(0, records[base + kHeads + h]);
                gain[h][first + 2] = a + radius * b;
                dz[h][first + 2] = 0.0f;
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
                const float margin = Active == kPrepared ? __uint_as_float(img[4 * h + 2]) : slack[h];
                float key = a + radius * b;
                float value = old == 1 ? (observed >= 0 ? measured[thread] : c_snap) : c;
                gain[h][first] = (key + (old == 0 ? c - c_snap : 0.0f)) + margin * delta;
                gain[h][first + 1] = value;
                gain[h][first + 2] = (key + c) + margin * delta;
                dz[h][first] = delta;
                dz[h][first + 1] = 0.0f;
                dz[h][first + 2] = delta;
                if (h == 0) {
                    price[first] = old == 0 ? 10880 : old == 2 ? 16384 : -1;
                    price[first + 1] = old == 0 ? 12800 : old == 1 ? 16384 : -1;
                    price[first + 2] = old == 0 ? 16384 : -1;
                }
            }
        }
        __syncthreads();

        const int n = 1 + 3 * (StaticPool == 8 ? StaticPool : pool);
        const int patterns = StaticPool == 8 ? 1 + 3 * 8 + 9 * 28 : n * n;
        Rank best = {0.0f, -1, 0};
        for (int slot = thread; slot < patterns; slot += kThreads) {
            int i, j;
            if constexpr (StaticPool == 8) {
                if (slot < n) {
                    i = slot;
                    j = 0;
                } else {
                    const int combination = (slot - n) / 9;
                    const int moves = (slot - n) % 9;
                    // Number the 28 pairs in increasing first-page order.
                    const int first = (combination >= 7) + (combination >= 13) +
                                      (combination >= 18) + (combination >= 22) +
                                      (combination >= 25) + (combination >= 27);
                    const int skipped = (first * (15 - first)) / 2;
                    const int second = first + 1 + combination - skipped;
                    i = 1 + 3 * first + moves / 3;
                    j = 1 + 3 * second + moves % 3;
                }
            } else {
                i = slot / n;
                j = slot % n;
                const bool distinct = i > 0 && j > i && (i - 1) / 3 != (j - 1) / 3;
                if (!distinct && j != 0) continue;
            }
            if (price[i] < 0 || price[j] < 0) continue;
            float excess = -INFINITY;
            bool valid = true;
            #pragma unroll
            for (int h = 0; h < kHeads; h++) {
                float mass = (z[h] + dz[h][i]) + dz[h][j];
                float residual = __fdividef((risk[h] - gain[h][i]) - gain[h][j], mass);
                valid &= z[h] > 0.0f && mass > 0.0f && isfinite(residual);
                excess = fmaxf(excess, residual);
            }
            if (valid) best = better(best, {excess, price[i] + price[j], i * n + j});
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

template <int Active, int StaticPool>
void launch_typed(const void* image, const void* tape, const void* observations,
                  const void* caps, void* output, int pool, int live, void* stream,
                  const void* delta, const void* aux, void* checkpoint) {
    auto img = static_cast<const uint32_t*>(image);
    auto records = static_cast<const uint32_t*>(tape);
    auto obs = static_cast<const double*>(observations);
    auto scale = static_cast<const double*>(caps);
    auto out = static_cast<int32_t*>(output);
    auto cuda_stream = static_cast<cudaStream_t>(stream);
    auto differences = static_cast<const double*>(delta);
    auto incoming_aux = static_cast<const uint32_t*>(aux);
    auto refreshed = static_cast<uint32_t*>(checkpoint);
    if (live == 2) {
        terminal<2, Active, StaticPool><<<1, kThreads, 0, cuda_stream>>>(
            img, records, obs, scale, out, pool, differences, incoming_aux, refreshed);
    } else if (live == 1) {
        terminal<1, Active, StaticPool><<<1, kThreads, 0, cuda_stream>>>(
            img, records, obs, scale, out, pool, differences, incoming_aux, refreshed);
    } else {
        terminal<0, Active, StaticPool><<<1, kThreads, 0, cuda_stream>>>(
            img, records, obs, scale, out, pool, differences, incoming_aux, refreshed);
    }
}

template <int Active>
void launch(const void* image, const void* tape, const void* observations,
            const void* caps, void* output, int pool, int live, void* stream,
            const void* delta, const void* aux, void* checkpoint) {
#ifdef REKV_SPECIALIZE_POOL8
    if (pool == 8) {
        launch_typed<Active, 8>(image, tape, observations, caps, output, pool, live, stream,
                               delta, aux, checkpoint);
        return;
    }
#endif
    launch_typed<Active, 0>(image, tape, observations, caps, output, pool, live, stream,
                            delta, aux, checkpoint);
}

extern "C" int rekv_select(const void* image, const void* tape, const void* observations,
                           const void* caps, void* output, int pool, int live, void* stream) {
    if (pool < 1 || pool > kMaxPool || live < 0 || live > 2) return int(cudaErrorInvalidValue);
    launch<0>(image, tape, observations, caps, output, pool, live, stream, nullptr, nullptr, nullptr);
    return int(cudaPeekAtLastError());
}

extern "C" int rekv_project(const void* image, const void* caps, void* output, int centered, void* stream) {
    auto words = static_cast<const uint32_t*>(image);
    auto scale = static_cast<const double*>(caps);
    auto scalars = static_cast<uint32_t*>(output);
    auto cuda_stream = static_cast<cudaStream_t>(stream);
    if (centered) {
        collect<true><<<1, kHeads * 32, 0, cuda_stream>>>(words, scale, scalars);
    } else {
        collect<false><<<1, kHeads * 32, 0, cuda_stream>>>(words, scale, scalars);
    }
    return int(cudaPeekAtLastError());
}

extern "C" int rekv_select_projected(const void* projection, const void* tape, const void* observations,
                                     const void* caps, void* output, int pool, int live, void* stream) {
    if (pool < 1 || pool > kMaxPool || live < 0 || live > 2) return int(cudaErrorInvalidValue);
    launch<kPrepared>(projection, tape, observations, caps, output, pool, live, stream, nullptr, nullptr, nullptr);
    return int(cudaPeekAtLastError());
}

extern "C" int rekv_checkpoint_select(const void* image, const void* tape, const void* observations,
                                     const void* caps, void* output, int pool, int live, void* stream,
                                     const void* delta, const void* aux, void* checkpoint, int active) {
    if (pool < 1 || pool > kMaxPool || live < 0 || live > 2 || active < 1 || active > 2) {
        return int(cudaErrorInvalidValue);
    }
    if (active == 1) {
        launch<1>(image, tape, observations, caps, output, pool, live, stream, delta, aux, checkpoint);
    } else {
        launch<2>(image, tape, observations, caps, output, pool, live, stream, delta, aux, checkpoint);
    }
    return int(cudaPeekAtLastError());
}

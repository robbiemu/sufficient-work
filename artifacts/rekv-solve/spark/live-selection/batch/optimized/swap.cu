#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifdef CPU_ONLY
#define HD
#else
#include <cuda_runtime.h>
#define HD __host__ __device__
#endif

struct Packet {
    uint64_t lane[16];
    double snap[11];
};
struct Actions { uint32_t id[16]; };
struct Fixture { Packet input; Actions fixed, live; };
static_assert(sizeof(Packet) == 216 && sizeof(Actions) == 64 && sizeof(Fixture) == 344);

constexpr int HEADS = 6;
constexpr int SLOTS = 16;
#ifndef CPU_ONLY
constexpr int THREADS = 96;
#endif
constexpr double HOST_EXP2[16] = {
#include "exp2.inc"
};
#ifndef CPU_ONLY
__device__ const double DEVICE_EXP2[16] = {
#include "exp2.inc"
};
#endif

struct State {
    Packet input;
    float gain[HEADS][SLOTS];
    float normalized[HEADS][SLOTS];
    float need[HEADS], req[HEADS], sumGain[HEADS];
    float a[2], b[2], divisor[2];
    int count, flags, active, one;
    unsigned meta;
};

HD int first(unsigned x) {
#ifdef __CUDA_ARCH__
    return __ffs(x) - 1;
#else
    return __builtin_ctz(x);
#endif
}

HD int pop(unsigned x) {
#ifdef __CUDA_ARCH__
    return __popc(x);
#else
    return __builtin_popcount(x);
#endif
}

HD unsigned bits(const Packet &p, int offset) {
    unsigned result = 0;
    int begin = offset / 5;
    for (int i = begin; i < begin + 4 && i < SLOTS; ++i)
        result |= unsigned((p.lane[i] >> 11) & 31) << (5 * (i - begin));
    return (result >> (offset % 5)) & 65535;
}

HD float powerOfTwo(int x) {
#ifdef __CUDA_ARCH__
    if (x >= -126 && x <= 127) return __int_as_float((x + 127) << 23);
#endif
    return ldexpf(1.f, x);
}

HD void readShape(State &s) {
    s.meta = bits(s.input, 0);
    s.count = (s.meta >> 7) & 31;
    s.flags = 0;
    s.one = 0;
    for (int h = 0; h < HEADS; ++h) {
        float need = float(s.input.snap[h] - .05);
        s.need[h] = need;
        if (need > 0.f) s.flags |= 1 << h;
        if (need > s.need[s.one]) s.one = h;
    }
    s.active = pop(s.flags);
    if (s.meta & 1) {
        for (int p = 0; p < 2; ++p) {
            s.a[p] = powerOfTwo(int16_t(bits(s.input, 16 + 16 * p)) - 12);
            s.b[p] = powerOfTwo(int16_t(bits(s.input, 48 + 16 * p)) - 12);
            s.divisor[p] = float(s.input.snap[10]) * float(s.input.snap[6 + p]);
        }
    }
}

HD float divide(float x, float y) {
#ifdef __CUDA_ARCH__
    return __fdividef(x, y);
#else
    return x / y;
#endif
}

HD float decode(const State &s, int h, int j) {
    if (j >= s.count) return 0.f;
    uint64_t w = s.input.lane[j] >> 16;
    if (s.meta & 1) {
        int h0 = (s.meta >> 1) & 7, h1 = (s.meta >> 4) & 7;
        if (h != h0 && h != h1) return 0.f;
        int p = h == h1;
        float ca = float((w >> (12 * p)) & 4095) * s.a[p];
        float cb = float((w >> (24 + 12 * p)) & 4095) * s.b[p];
        return divide(ca + cb * float(s.input.snap[8 + p]), s.divisor[p]);
    }
    int code = (w >> (8 * h)) & 255;
    if (!code) return 0.f;
    int mantissa = (code + 3) % 16;
    int exponent = (code + 3) / 16 - 18;
#ifdef __CUDA_ARCH__
    return float(DEVICE_EXP2[mantissa]) * powerOfTwo(exponent);
#else
    return float(HOST_EXP2[mantissa]) * powerOfTwo(exponent);
#endif
}

HD uint32_t fixed_id(const Packet &input, int j) {
    return j < int((bits(input, 0) >> 7) & 31)
        ? uint32_t(input.lane[j] & 2047) : UINT32_MAX;
}

HD uint32_t id(const State &s, int j) { return uint32_t(s.input.lane[j] & 2047); }

HD float denominator(float left, float top) {
    return top > 0.f ? left : (left - top) + .00001f;
}

void prepareCPU(State &s) {
    readShape(s);
    for (int h = 0; h < HEADS; ++h) {
        float scale = 1.e-10f;
        for (int j = 0; j < SLOTS; ++j) {
            s.gain[h][j] = decode(s, h, j);
            scale = fmaxf(scale, s.gain[h][j]);
        }
        for (int j = 0; j < SLOTS; ++j)
            s.normalized[h][j] = s.gain[h][j] / scale;
        s.req[h] = s.need[h] / scale;
    }
}

int bestCPU(const float gain[HEADS][SLOTS], unsigned avail, const float left[HEADS]) {
    float top = *std::max_element(left, left + HEADS);
    unsigned heads = 0;
    float inv[HEADS];
    for (int h = 0; h < HEADS; ++h) {
        float d = denominator(left[h], top);
        if (d > 0.f) {
            heads |= 1u << h;
            inv[h] = 1.f / fmaxf(d, 1.e-10f);
        }
    }
    bool single = pop(heads) == 1;
    int take = first(avail);
    float best = -1.f;
    for (unsigned candidates = avail; candidates; candidates &= candidates - 1) {
        int j = first(candidates);
        float value;
        if (single) {
            value = gain[first(heads)][j];
        } else {
            float clip = 0.f, sat = 0.f;
            for (unsigned hmask = heads; hmask; hmask &= hmask - 1) {
                int h = first(hmask);
                float ratio = gain[h][j] * inv[h];
                clip += fminf(ratio, 1.f);
                sat += ratio / (1.f + ratio);
            }
            value = clip + .001f * sat;
        }
        if (value <= best) continue;
        best = value;
        take = j;
    }
    return take;
}

void deficitsCPU(const State &s, const int seq[SLOTS], int n, float left[HEADS]) {
    for (int h = 0; h < HEADS; ++h) {
        float sum = 0.f;
        for (int i = 0; i < n; ++i) sum += s.normalized[h][seq[i]];
        left[h] = s.flags & (1 << h) ? s.req[h] - sum : -1.e30f;
    }
}

float marginCPU(const State &s, const float left[HEADS], int old, int add) {
    float margin = 1.e30f;
    for (unsigned heads = s.flags; heads; heads &= heads - 1) {
        int h = first(heads);
        float value = -left[h] - s.normalized[h][old];
        if (add >= 0) value += s.normalized[h][add];
        margin = fminf(margin, value);
    }
    return margin;
}

void swapCPU(const State &s, unsigned &mask, int seq[SLOTS], int n, float left[HEADS]) {
    unsigned all = (1u << s.count) - 1;
    for (int pass = 0; pass < 2; ++pass) {
        unsigned avail = all ^ mask;
        if (!avail) return;
        float best = -*std::max_element(left, left + HEADS) + 1.e-14f;
        int replace = -1, add = -1;
        for (int i = 0; i < n; ++i) {
            for (unsigned slots = avail; slots; slots &= slots - 1) {
                int j = first(slots);
                float value = marginCPU(s, left, seq[i], j);
                if (value <= best) continue;
                best = value;
                replace = i;
                add = j;
            }
        }
        if (replace < 0) return;
        mask ^= (1u << seq[replace]) | (1u << add);
        seq[replace] = add;
        deficitsCPU(s, seq, n, left);
    }
}

void finishCPU(const State &s, Actions &out) {
    int seq[SLOTS], n = 0;
    unsigned all = (1u << s.count) - 1, mask = 0;
    if (s.active <= 1) {
        for (int j = 0; j < s.count; ++j) seq[j] = j;
        std::stable_sort(seq, seq + s.count, [&](int a, int b) {
            return s.gain[s.one][a] > s.gain[s.one][b];
        });
        float sum = 0.f;
        do {
            sum += s.gain[s.one][seq[n]];
            mask |= 1u << seq[n++];
        } while (n < s.count && sum < s.need[s.one]);
    } else {
        float left[HEADS];
        for (int h = 0; h < HEADS; ++h) {
            float sum = 0.f;
            for (int j = 0; j < s.count; ++j) sum += s.normalized[h][j];
            if ((s.flags & (1 << h)) && sum < s.req[h]) {
                for (int j = 0; j < SLOTS; ++j) out.id[j] = fixed_id(s.input, j);
                return;
            }
            left[h] = s.flags & (1 << h) ? s.req[h] : -1.e30f;
        }
        do {
            int take = bestCPU(s.normalized, all ^ mask, left);
            mask |= 1u << take;
            seq[n++] = take;
            for (int h = 0; h < HEADS; ++h) left[h] -= s.normalized[h][take];
        } while (mask != all && *std::max_element(left, left + HEADS) > 0.f);
        deficitsCPU(s, seq, n, left);
        swapCPU(s, mask, seq, n, left);
        // The frozen proposal tests one smaller cover after the improving swaps.
        if (n > 1) {
            int drop = 0;
            float best = -1.e30f;
            for (int i = 0; i < n; ++i) {
                float value = marginCPU(s, left, seq[i], -1);
                if (value <= best) continue;
                best = value;
                drop = i;
            }
            int smaller[SLOTS];
            std::copy(seq, seq + drop, smaller);
            std::copy(seq + drop + 1, seq + n, smaller + drop);
            unsigned smallMask = mask ^ (1u << seq[drop]);
            float smallLeft[HEADS];
            deficitsCPU(s, smaller, n - 1, smallLeft);
            swapCPU(s, smallMask, smaller, n - 1, smallLeft);
            if (*std::max_element(smallLeft, smallLeft + HEADS) <= 0.f) {
                mask = smallMask;
                --n;
            }
        }

        float score[SLOTS]{};
        int pos = 0;
        for (unsigned slots = mask; slots; slots &= slots - 1) {
            int j = first(slots);
            seq[pos++] = j;
            for (unsigned heads = s.flags; heads; heads &= heads - 1)
                score[j] += s.normalized[first(heads)][j];
        }
        std::stable_sort(seq, seq + n, [&](int a, int b) { return score[a] > score[b]; });
    }

    float left[HEADS];
    for (int h = 0; h < HEADS; ++h) {
        float sum = 0.f;
        for (int i = 0; i < n; ++i) sum += s.gain[h][seq[i]];
        left[h] = s.need[h] - sum;
    }
    for (int i = 0; i < n; ++i) out.id[i] = id(s, seq[i]);
    while (mask != all) {
        int take = bestCPU(s.gain, all ^ mask, left);
        mask |= 1u << take;
        out.id[n++] = id(s, take);
        for (int h = 0; h < HEADS; ++h) left[h] -= s.gain[h][take];
    }
    for (; n < SLOTS; ++n) out.id[n] = UINT32_MAX;
}

Actions proposeCPU(const Packet &input) {
    State s;
    s.input = input;
    prepareCPU(s);
    Actions out;
    finishCPU(s, out);
    return out;
}

void testcpu(const Fixture &f, size_t i) {
    Actions out = proposeCPU(f.input);
    for (int j = 0; j < SLOTS; ++j) {
        if (out.id[j] != f.live.id[j] || fixed_id(f.input, j) != f.fixed.id[j]) {
            fprintf(stderr, "CPU mismatch case %zu slot %d actual %u expected %u\n",
                    i, j, out.id[j], f.live.id[j]);
            exit(1);
        }
    }
}

#ifndef CPU_ONLY
constexpr unsigned FULL = 0xffffffffu;

__device__ float headMax(float value) {
    value = fmaxf(value, __shfl_xor_sync(FULL, value, 4));
    value = fmaxf(value, __shfl_xor_sync(FULL, value, 2));
    return fmaxf(value, __shfl_xor_sync(FULL, value, 1));
}

__device__ unsigned ordered(float f) {
    unsigned w = __float_as_uint(f);
    return w & 0x80000000u ? ~w : (w | 0x80000000u);
}

__device__ float unordered(unsigned w) {
    return __uint_as_float(w & 0x80000000u ? (w & 0x7fffffffu) : ~w);
}

__device__ void prepareGPU(State &s, int t) {
    int h = t / SLOTS, j = t % SLOTS;
    float gain = decode(s, h, j);
    s.gain[h][j] = gain;
    float sum = gain;
    for (int step = 8; step; step /= 2)
        sum += __shfl_xor_sync(FULL, sum, step);
    if (!j) s.sumGain[h] = sum;
    if (s.active <= 1) return;
    float scale = fmaxf(1.e-10f, gain);
    for (int step = 8; step; step /= 2)
        scale = fmaxf(scale, __shfl_xor_sync(FULL, scale, step));
    s.normalized[h][j] = divide(gain, scale);
    if (!j) s.req[h] = divide(s.need[h], scale);
}

__device__ int bestGPU(const float gain[HEADS][SLOTS], unsigned avail, float left, int lane) {
    float top = headMax(left);
    float d = lane < HEADS ? denominator(left, top) : 0.f;
    unsigned heads = __ballot_sync(FULL, d > 0.f);
    bool valid = lane < SLOTS && ((avail >> lane) & 1);
    float estimate = 0.f;
    if (pop(heads) == 1) {
        if (valid) estimate = gain[first(heads)][lane];
    } else if (pop(heads) == 2) {
        int h0 = first(heads), h1 = first(heads & (heads - 1));
        float inv = d > 0.f ? divide(1.f, fmaxf(d, 1.e-10f)) : 0.f;
        float inv0 = __shfl_sync(FULL, inv, h0);
        float inv1 = __shfl_sync(FULL, inv, h1);
        if (valid) {
            float r0 = gain[h0][lane] * inv0;
            float r1 = gain[h1][lane] * inv1;
            float clip = fminf(r0, 1.f) + fminf(r1, 1.f);
            float sat = divide(r0, 1.f + r0) + divide(r1, 1.f + r1);
            estimate = clip + .001f * sat;
        }
    } else {
        float inv = d > 0.f ? divide(1.f, fmaxf(d, 1.e-10f)) : 0.f;
        float clip = 0.f, sat = 0.f;
        for (unsigned hmask = heads; hmask; hmask &= hmask - 1) {
            int h = first(hmask);
            float scale = __shfl_sync(FULL, inv, h);
            if (valid) {
                float ratio = gain[h][lane] * scale;
                clip += fminf(ratio, 1.f);
                sat += divide(ratio, 1.f + ratio);
            }
        }
        estimate = clip + .001f * sat;
    }
    unsigned key = __float_as_uint(estimate);
    unsigned largest = __reduce_max_sync(FULL, key);
    return first(__ballot_sync(FULL, valid && key == largest));
}

__device__ float deficitsGPU(const State &s, int slot, int n, int lane) {
    float sum = 0.f;
    for (int i = 0; i < n; ++i) {
        int j = __shfl_sync(FULL, slot, i);
        if (lane < HEADS) sum += s.normalized[lane][j];
    }
    return (s.flags >> lane) & 1 ? s.req[lane] - sum : -1.e30f;
}

__device__ void swapGPU(const State &s, unsigned &mask, int &slot, int n, float &left, int lane) {
    unsigned all = (1u << s.count) - 1;
    int add = lane % SLOTS;
    for (int pass = 0; pass < 2; ++pass) {
        unsigned avail = all ^ mask;
        if (!avail) return;
        float current = __shfl_sync(FULL, -headMax(left), 0) + 1.e-14f;
        float best = -1.e30f;
        int index = SLOTS * SLOTS;
        bool outside = (avail >> add) & 1;
        if (s.active == 2) {
            int h0 = first(s.flags), h1 = first(s.flags & (s.flags - 1));
            float base0 = __shfl_sync(FULL, -left, h0);
            float base1 = __shfl_sync(FULL, -left, h1);
            float add0 = s.normalized[h0][add], add1 = s.normalized[h1][add];
            for (int row = 0; row < n; row += 2) {
                int pos = row + lane / SLOTS;
                int old = __shfl_sync(FULL, slot, pos);
                if (!outside || pos >= n) continue;
                float m0 = (base0 - s.normalized[h0][old]) + add0;
                float m1 = (base1 - s.normalized[h1][old]) + add1;
                float margin = fminf(m0, m1);
                if (margin > best) {
                    best = margin;
                    index = pos * SLOTS + add;
                }
            }
        } else {
            float base[HEADS];
#pragma unroll
            for (int h = 0; h < HEADS; ++h)
                base[h] = __shfl_sync(FULL, -left, h);
            for (int row = 0; row < n; row += 2) {
                int pos = row + lane / SLOTS;
                int old = __shfl_sync(FULL, slot, pos);
                if (!outside || pos >= n) continue;
                float margin = 1.e30f;
#pragma unroll
                for (int h = 0; h < HEADS; ++h) {
                    if (!(s.flags & (1 << h))) continue;
                    float value = (base[h] - s.normalized[h][old]) + s.normalized[h][add];
                    margin = fminf(margin, value);
                }
                if (margin > best) {
                    best = margin;
                    index = pos * SLOTS + add;
                }
            }
        }
        unsigned key = ordered(best);
        unsigned largest = __reduce_max_sync(FULL, key);
        if (unordered(largest) <= current) return;
        int winner = __reduce_min_sync(FULL, key == largest ? index : SLOTS * SLOTS);
        int drop = winner / SLOTS, take = winner % SLOTS;
        int old = __shfl_sync(FULL, slot, drop);
        if (lane == drop) slot = take;
        mask ^= (1u << old) | (1u << take);
        left = deficitsGPU(s, slot, n, lane);
    }
}

__device__ int dropGPU(const State &s, int slot, int n, float left, int lane) {
    float margin = lane < n ? 1.e30f : -1.e30f;
    for (unsigned heads = s.flags; heads; heads &= heads - 1) {
        int h = first(heads);
        float value = __shfl_sync(FULL, -left, h);
        if (lane < n) margin = fminf(margin, value - s.normalized[h][slot]);
    }
    unsigned key = ordered(margin);
    unsigned largest = __reduce_max_sync(FULL, key);
    return first(__ballot_sync(FULL, key == largest));
}

__device__ int sortSlots(float rank, int lane) {
    int slot = lane;
    for (int stage = 2; stage <= SLOTS; stage *= 2) {
        for (int step = stage / 2; step; step /= 2) {
            float other = __shfl_xor_sync(FULL, rank, step);
            int otherSlot = __shfl_xor_sync(FULL, slot, step);
            bool preferOther = other > rank || (other == rank && otherSlot < slot);
            bool keepMax = bool((lane % SLOTS) & stage) == bool(lane & step);
            if (keepMax == preferOther) {
                rank = other;
                slot = otherSlot;
            }
        }
    }
    return slot;
}

__device__ void proposeGPU(const State &s, Actions &out, int lane) {
    unsigned all = (1u << s.count) - 1, mask = 0;
    int n = 0, slot = 0;
    if (s.active <= 1) {
        float rank = lane < s.count ? s.gain[s.one][lane] : -1.f;
        slot = sortSlots(rank, lane);
        float sum = 0.f;
        do {
            int j = __shfl_sync(FULL, slot, n);
            sum += s.gain[s.one][j];
            mask |= 1u << j;
            ++n;
        } while (n < s.count && sum < s.need[s.one]);
    } else {
        bool hActive = (s.flags >> lane) & 1;
        float allGain = 0.f;
        if (hActive)
            for (int j = 0; j < s.count; ++j) allGain += s.normalized[lane][j];
        if (__ballot_sync(FULL, hActive && allGain < s.req[lane])) {
            if (lane < SLOTS) out.id[lane] = fixed_id(s.input, lane);
            return;
        }
        float left = hActive ? s.req[lane] : -1.e30f;
        do {
            int take = bestGPU(s.normalized, all ^ mask, left, lane);
            if (lane == n) slot = take;
            ++n;
            mask |= 1u << take;
            if (hActive) left -= s.normalized[lane][take];
        } while (mask != all && __shfl_sync(FULL, headMax(left), 0) > 0.f);

        left = deficitsGPU(s, slot, n, lane);
        swapGPU(s, mask, slot, n, left, lane);
        // The frozen proposal tests one smaller cover after the improving swaps.
        if (n > 1) {
            int drop = dropGPU(s, slot, n, left, lane);
            int old = __shfl_sync(FULL, slot, drop);
            int smaller = __shfl_sync(FULL, slot, (lane + (lane >= drop)) & 31);
            unsigned smallMask = mask ^ (1u << old);
            float smallLeft = deficitsGPU(s, smaller, n - 1, lane);
            swapGPU(s, smallMask, smaller, n - 1, smallLeft, lane);
            if (__shfl_sync(FULL, headMax(smallLeft), 0) <= 0.f) {
                mask = smallMask;
                --n;
            }
        }

        float rank = -1.f;
        if (lane < s.count && ((mask >> lane) & 1)) {
            rank = 0.f;
            for (unsigned heads = s.flags; heads; heads &= heads - 1)
                rank += s.normalized[first(heads)][lane];
        }
        slot = sortSlots(rank, lane);
    }
    if (lane < n) out.id[lane] = id(s, slot);
    float sum = 0.f;
    for (int i = 0; i < n; ++i) {
        int j = __shfl_sync(FULL, slot, i);
        if (lane < HEADS) sum += s.gain[lane][j];
    }
    float left = lane < HEADS ? s.need[lane] - sum : -1.e30f;
    unsigned remaining = all ^ mask;
    if (s.active <= 1 && pop(remaining) > 1) {
        float top = __shfl_sync(FULL, headMax(left), 0);
        int h = first(__ballot_sync(FULL, lane < HEADS && left == top));
        // If this head's maximum possible progress cannot close its lead,
        // every remaining iteration has the same single contributing head.
        float gap = .000011f + 1.00001f * s.sumGain[h];
        bool stable = !__ballot_sync(FULL, lane < HEADS && lane != h && top - left < gap);
        if (stable && top <= 0.f) {
            float rank = ((remaining >> lane) & 1) ? s.gain[h][lane] : -1.f;
            int ranked = sortSlots(rank, lane);
            if (lane < s.count - n) out.id[n + lane] = id(s, ranked);
            if (lane >= s.count && lane < SLOTS) out.id[lane] = UINT32_MAX;
            return;
        }
    }
    while (mask != all) {
        int take = bestGPU(s.gain, all ^ mask, left, lane);
        if (lane == n) out.id[lane] = id(s, take);
        ++n;
        mask |= 1u << take;
        if (lane < HEADS) left -= s.gain[lane][take];
    }
    if (lane >= s.count && lane < SLOTS) out.id[lane] = UINT32_MAX;
}

template<bool LIVE>
__global__ void select_batch(volatile const Packet *inputs, Actions *outs) {
    int t = threadIdx.x;
    if constexpr (LIVE) {
        __shared__ State s;
        if (t < SLOTS) s.input.lane[t] = inputs[blockIdx.x].lane[t];
        if (t < 11) s.input.snap[t] = inputs[blockIdx.x].snap[t];
        __syncthreads();
        if (!t) readShape(s);
        __syncthreads();
        prepareGPU(s, t);
        __syncthreads();
        if (t < 32) proposeGPU(s, outs[blockIdx.x], t);
    } else {
        __shared__ Packet input;
        if (t < SLOTS) input.lane[t] = inputs[blockIdx.x].lane[t];
        if (t < 11) input.snap[t] = inputs[blockIdx.x].snap[t];
        __syncthreads();
        if (t < SLOTS) outs[blockIdx.x].id[t] = fixed_id(input, t);
    }
}
#endif

#ifndef CPU_ONLY
#include "bench.inc"
#else
int main(int argc, char **argv) {
    if (argc != 2 && argc != 3) return 1;
    FILE *source = fopen(argv[1], "rb");
    if (!source) return 2;
    FILE *destination = argc == 3 ? fopen(argv[2], "wb") : nullptr;
    if (argc == 3 && !destination) return 4;
    size_t cases = 0, bytes, differingOrders = 0;
    Fixture f;
    while ((bytes = fread(&f, 1, sizeof f, source)) > 0) {
        if (bytes != sizeof f) return 3;
        int count = (bits(f.input, 0) >> 7) & 31;
        if (count < 1 || count > SLOTS) return 5;
        if (destination) {
            Actions got = proposeCPU(f.input);
            differingOrders += memcmp(&got, &f.live, sizeof got) != 0;
            f.live = got;
            if (fwrite(&f, 1, sizeof f, destination) != sizeof f) return 6;
        } else {
            testcpu(f, cases);
        }
        ++cases;
    }
    fclose(source);
    if (destination) fclose(destination);
    printf("{\"cpu_cases\":%zu,\"changed_expectations\":%zu}\n", cases, differingOrders);
    return cases ? 0 : 4;
}
#endif

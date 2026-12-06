// 64 visible rows per block. Force mode shares the K/V loads across six heads.
#include <cuda_runtime.h>
#include <cmath>

using Word = unsigned short;

__device__ __forceinline__ void load4(const Word *p, float *x) {
    uint2 t = *reinterpret_cast<const uint2 *>(p);
    x[0] = __uint_as_float(t.x << 16); x[1] = __uint_as_float(t.x & 0xffff0000);
    x[2] = __uint_as_float(t.y << 16); x[3] = __uint_as_float(t.y & 0xffff0000);
}

__device__ __forceinline__ float dot(const float *q, const float *k) {
    float sum = 0.f;
    #pragma unroll
    for (int i = 0; i < 8; ++i) sum = __fmaf_rn(q[i], k[i], sum);
    #pragma unroll
    for (int i = 8; i; i /= 2) sum += __shfl_xor_sync(0xffffffff, sum, i);
    return sum;
}

__device__ __forceinline__ float weight(float d) {
    float y;
    asm("ex2.approx.f32 %0,%1;" : "=f"(y) : "f"(d * 1.4426950216293335f));
    return d < -80.f ? 0.f : fminf(1.f, fmaxf(0.f, y));
}

template<int H>
__global__ void produce(const Word *Q, const Word *K, const Word *V,
                        const float *P, int *need, float *mx, float *z, float *num,
                        int n, int nt, float q2_limit, bool force) {
    const int tid = threadIdx.x, lane = tid % 32, warp = tid / 32;
    const int base = blockIdx.y * H, c = tid % 16 * 8;
    __shared__ float s[H][64];
    __shared__ float partial[H][4][128];
    int active = 0;
    #pragma unroll
    for (int h = 0; h < H; ++h) {
        if (force || !(P[base+h] >= 0.f && P[base+h] <= 0.04999999701976776f))
            active |= 1 << h;
        else if (blockIdx.x == 0 && tid == 0) need[base+h] = 0;
    }
    if (!active) return;
    float q[H][8];
    #pragma unroll
    for (int h = 0; h < H; ++h) {
        const Word *p = Q + (base+h)*128 + c;
        load4(p, q[h]); load4(p+4, q[h]+4);
        float a = dot(q[h], q[h]);
        if (active & (1 << h)) {
            bool ok = a <= q2_limit;
            if (blockIdx.x == 0 && tid == 0) need[base+h] = ok ? 1 : -1;
            if (!ok) active &= ~(1 << h);
        }
    }
    if (!active) return;
    for (int t = blockIdx.x; t < nt; t += gridDim.x) {
        #pragma unroll 2
        for (int i = tid / 16; i < 64; i += 8) {
            int r = t*64 + i;
            const Word *p = K + (r < n ? r : 0)*128 + c;
            float k[8];
            load4(p, k); load4(p+4, k+4);
            #pragma unroll
            for (int h = 0; h < H; ++h) {
                float x = dot(q[h], k) * 0.0883883461356163f;
                if (c == 0) s[h][i] = r < n ? x : -INFINITY;
            }
        }
        __syncthreads();
        for (int h = warp; h < H; h += 4) {
            float x = s[h][lane], y = s[h][lane+32];
            float pivot = fmaxf(x, y);
            #pragma unroll
            for (int j = 16; j; j /= 2)
                pivot = fmaxf(pivot, __shfl_xor_sync(0xffffffff, pivot, j));
            x = weight(x - pivot); y = weight(y - pivot);
            s[h][lane] = x; s[h][lane+32] = y;
            float mass = x + y;
            #pragma unroll
            for (int j = 16; j; j /= 2)
                mass += __shfl_xor_sync(0xffffffff, mass, j);
            if (lane == 0) {
                mx[(base+h)*nt + t] = pivot;
                z[(base+h)*nt + t] = mass;
            }
        }
        __syncthreads();
        float acc[H][4] = {};
        #pragma unroll 4
        for (int i = warp; i < 64; i += 4) {
            int r = t*64 + i;
            float v[4];
            load4(V + (r < n ? r : 0)*128 + lane*4, v);
            #pragma unroll
            for (int h = 0; h < H; ++h) {
                float w = s[h][i];
                #pragma unroll
                for (int j = 0; j < 4; ++j)
                    acc[h][j] = __fmaf_rn(w, v[j], acc[h][j]);
            }
        }
        #pragma unroll
        for (int h = 0; h < H; ++h)
            *reinterpret_cast<float4 *>(partial[h][warp] + lane*4) =
                make_float4(acc[h][0],acc[h][1],acc[h][2],acc[h][3]);
        __syncthreads();
        #pragma unroll
        for (int h = 0; h < H; ++h)
            num[((base+h)*nt + t)*128 + tid] =
                ((partial[h][0][tid] + partial[h][1][tid]) +
                 (partial[h][2][tid] + partial[h][3][tid]));
        __syncthreads();
    }
}

extern "C" int natural(const Word *q, const Word *k, const Word *v, const float *p,
                       int *need, float *mx, float *z, float *num, int n, int blocks,
                       float limit, int force, int heads, cudaStream_t stream) {
    int nt = (n+63)/64;
    auto kernel = heads == 1 ? produce<1> : heads == 2 ? produce<2> : produce<6>;
    kernel<<<dim3(blocks,6/heads),128,0,stream>>>(q,k,v,p,need,mx,z,num,n,nt,limit,force);
    return cudaGetLastError();
}

#include <metal_stdlib>
using namespace metal;

inline float2 add_pair(float2 a, float2 b) {
    float s = a.x + b.x;
    float v = s - a.x;
    float err = ((a.x - (s - v)) + (b.x - v)) + (a.y + b.y);
    float hi = s + err;
    return float2(hi, err - (hi - s));
}
inline float2 mul_pair(float2 a, float b) {
    float p = a.x * b;
    return float2(p, fma(a.x, b, -p) + a.y * b);
}
struct Shape { uint count, heads, stripes, gather; };

kernel void partial(device const ushort *values [[buffer(0)]],
                    device const uint *ids [[buffer(1)]],
                    device const float2 *weights [[buffer(2)]],
                    device float2 *parts [[buffer(3)]],
                    constant Shape &sh [[buffer(4)]],
                    uint3 local [[thread_position_in_threadgroup]],
                    uint3 group [[threadgroup_position_in_grid]]) {
    uint c = group.x * 32 + local.x;
    uint h = group.y;
    uint stripe = group.z;
    float2 num(0), den(0);
    for (uint r = stripe*8 + local.y; r < sh.count; r += sh.stripes*8) {
        uint row = sh.gather ? ids[r] : r;
        float2 w = weights[r*sh.heads+h];
        float v = as_type<float>(uint(values[row*128+c]) << 16);
        num = add_pair(num, mul_pair(w, v));
        if (group.x==0 && local.x==0) den = add_pair(den, w);
    }
    threadgroup float2 sub[8][33];
    sub[local.y][local.x] = num;
    if (group.x==0 && local.x==0) sub[local.y][32] = den;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (local.y==0) {
        uint offset = (stripe*sh.heads + h)*129;
        float2 n(0);
        for (uint j=0; j<8; ++j) n=add_pair(n, sub[j][local.x]);
        parts[offset+c]=n;
        if (group.x==0 && local.x==0) {
            float2 d(0);
            for (uint j=0; j<8; ++j) d=add_pair(d,sub[j][32]);
            parts[offset+128]=d;
        }
    }
}
kernel void finish(device const float2 *parts [[buffer(0)]],
                   device float *out [[buffer(1)]], constant Shape &sh [[buffer(2)]],
                   uint2 pos [[thread_position_in_grid]]) {
    float2 n(0), d(0);
    for(uint i=0; i<sh.stripes; ++i) {
        uint offset=(i*sh.heads+pos.y)*129;
        n=add_pair(n,parts[offset+pos.x]);
        d=add_pair(d,parts[offset+128]);
    }
    float q=n.x/d.x;
    float rest=(fma(-q,d.x,n.x)+n.y)-q*d.y;
    out[pos.y*128+pos.x]=q+rest/d.x;
}

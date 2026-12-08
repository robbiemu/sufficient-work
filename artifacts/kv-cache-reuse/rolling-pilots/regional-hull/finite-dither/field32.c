#include <stddef.h>
#include <stdint.h>

#if defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
static inline uint32_t multiply(uint32_t a, uint32_t b) {
    const uint64_t product = vgetq_lane_u64(vreinterpretq_u64_p128(vmull_p64(a, b)), 0);
    const uint64_t high = product >> 32;
    const uint64_t correction = high ^ (high << 2) ^ (high << 3) ^ (high << 7);
    const uint64_t left = correction >> 32;
    return (uint32_t)(product ^ correction ^ left ^ (left << 2) ^ (left << 3) ^ (left << 7));
}
#else
static inline uint32_t multiply(uint32_t a, uint32_t b) {
    uint32_t product = 0;
    for (unsigned i = 0; i < 32; ++i) {
        if (b & 1U) product ^= a;
        b >>= 1;
        const uint32_t reduce = a >> 31;
        a <<= 1;
        if (reduce) a ^= UINT32_C(0x8d);
    }
    return product;
}
#endif

uint32_t field_product(uint32_t a, uint32_t b) { return multiply(a, b); }

void dither_page(uint32_t first, size_t count, const uint32_t coefficients[12],
                 uint16_t *out) {
    for (size_t i = 0; i < count; ++i) {
        const uint32_t addr = first + (uint32_t)i;
        uint32_t acc = coefficients[11];
        for (int k = 10; k >= 0; --k)
            acc = multiply(acc, addr) ^ coefficients[k];
        out[i] = (uint16_t)acc;
    }
}

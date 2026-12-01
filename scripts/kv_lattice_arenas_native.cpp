// Matched resident value-stage and uncompressed-sidecar controls for the two-arena layout.
#include <algorithm>
#include <cstddef>
#include <cstdint>

extern "C" {
int kvplane_body_weighted(const uint8_t *, size_t, int, const uint16_t *, const uint8_t *, const double *, double *);

int kvarena_sidecar(const uint8_t *raw, size_t raw_size, const uint8_t *packed, size_t tag_size,
                    int first, size_t n, uint16_t *codes, uint8_t *tags) {
    if (first < 0 || first > 3 || raw_size / 2 != n || raw_size % 2 || (first + n + 3) / 4 > tag_size)
        return 1;
    for (size_t i = 0; i < n; ++i) {
        codes[i] = uint16_t(raw[2*i]) | (uint16_t(raw[2*i+1]) << 8);
        if (codes[i] > 33920) return 1;
        size_t j = first + i;
        tags[i] = (packed[j/4] >> (2*(j%4))) & 3;
    }
    return 0;
}
int kvarena_weighted(const uint32_t *dir, const uint8_t *body, size_t size, size_t n, const uint16_t *codes,
                     const uint8_t *tags, const double *weights, double *out) {
    const size_t records = (n+127)/128;
    if (dir[0] || dir[records] != size) return 1;
    std::fill_n(out, 6*128, 0.);
    for (size_t r = 0; r < records; ++r) {
        size_t at = dir[r], end = dir[r+1], i = 128*r;
        if (at >= end || end > size) return 1;
        int count = int(std::min<size_t>(128, n-i));
        if (kvplane_body_weighted(body+at, end-at, count, codes+i, tags+i, weights+6*i, out)) return 1;
    }
    return 0;
}
}

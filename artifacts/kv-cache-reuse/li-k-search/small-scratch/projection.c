/* Fused decoder for the prepaid sixteen-cell index. The caller checks the
 * absolute bound 15 sum |q_j span_j| < 2^63 before each invocation. */
#include <stdint.h>
void code_dots(const uint8_t *high, const uint8_t *low,
               const int64_t *weighted, int64_t *out) {
    for (int start = 0; start < 128; start += 8) {
        int64_t sums[8][2] = {{0}};
        for (int column = 0; column < 32; ++column) {
            int64_t v[4][2];
            for (int k = 0; k < 4; ++k)
                for (int h = 0; h < 2; ++h)
                    v[k][h] = weighted[2*(4*column+k)+h];
            for (int r = 0; r < 8; ++r) {
                int offset = 32*(start+r)+column;
                unsigned upper = high[offset], lower = low[offset];
                for (int k = 0; k < 4; ++k) {
                    int code = 4*(upper & 3u) + (lower & 3u);
                    upper >>= 2;
                    lower >>= 2;
                    for (int h = 0; h < 2; ++h)
                        sums[r][h] += code*v[k][h];
                }
            }
        }
        for (int r = 0; r < 8; ++r)
            for (int h = 0; h < 2; ++h)
                out[2*(start+r)+h] = sums[r][h];
    }
}

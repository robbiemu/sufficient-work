/* Independent, byte-addressed little-endian reference for the seven layouts. */
#include <stddef.h>
#include <stdint.h>
#include <string.h>

static uint16_t word(const uint8_t *bytes, size_t i)
{
    return (uint16_t)(bytes[2 * i] | ((uint16_t)bytes[2 * i + 1] << 8));
}

static uint16_t input(const uint8_t *bytes, size_t i, size_t dim, unsigned code)
{
    uint16_t value = word(bytes, i);
    if (code >= 6 && i >= dim)
        value ^= word(bytes, i - dim);
    return value;
}

/* Write a single plane in its own order. Adjacent planes share an octet when
 * their length is not divisible by eight. dst is initialized to zero. */
static void write_bit(uint8_t *dst, size_t position, unsigned value)
{
    dst[position / 8] |= (uint8_t)((value & 1u) << (position % 8));
}

void encode_layout(const uint8_t *src, size_t rows, size_t dim, unsigned code,
                   uint8_t *dst)
{
    size_t total = rows * dim;
    size_t position = 0;
    if (code == 1) {
        memcpy(dst, src, 2 * total);
    } else if (code == 2) {
        for (unsigned byte = 0; byte < 2; ++byte)
            for (size_t i = 0; i < total; ++i)
                dst[position++] = src[2 * i + byte];
    } else if (code == 3) {
        for (unsigned bit = 0; bit < 16; ++bit)
            for (size_t i = 0; i < total; ++i)
                write_bit(dst, position++, word(src, i) >> bit);
    } else {
        for (size_t column = 0; column < dim; ++column) {
            if (code == 4 || code == 6) {
                for (unsigned byte = 0; byte < 2; ++byte)
                    for (size_t row = 0; row < rows; ++row) {
                        uint16_t value = input(src, row * dim + column, dim, code);
                        dst[position++] = (uint8_t)(value >> (8 * byte));
                    }
            } else {
                for (unsigned bit = 0; bit < 16; ++bit)
                    for (size_t row = 0; row < rows; ++row) {
                        uint16_t value = input(src, row * dim + column, dim, code);
                        write_bit(dst, position++, value >> bit);
                    }
            }
        }
    }
}

/* Read in original-word order using closed-form positions in the supplied
 * frame. The previous restored row undoes the adjacent-original-row XOR. */
void decode_layout(const uint8_t *src, size_t rows, size_t dim, unsigned code,
                   uint8_t *dst)
{
    size_t total = rows * dim;
    for (size_t row = 0; row < rows; ++row)
        for (size_t column = 0; column < dim; ++column) {
            size_t i = row * dim + column;
            uint16_t value = 0;
            if (code == 1) {
                value = word(src, i);
            } else if (code == 2) {
                value = (uint16_t)(src[i] | ((uint16_t)src[total + i] << 8));
            } else if (code == 4 || code == 6) {
                size_t low = 2 * column * rows + row;
                value = (uint16_t)(src[low] | ((uint16_t)src[low + rows] << 8));
            } else {
                size_t base = code == 3 ? i : 16 * column * rows + row;
                size_t stride = code == 3 ? total : rows;
                for (unsigned bit = 0; bit < 16; ++bit) {
                    size_t at = base + bit * stride;
                    value |= (uint16_t)(((src[at / 8] >> (at % 8)) & 1u) << bit);
                }
            }
            if (code >= 6 && row > 0)
                value ^= word(dst, i - dim);
            dst[2 * i] = (uint8_t)value;
            dst[2 * i + 1] = (uint8_t)(value >> 8);
        }
}

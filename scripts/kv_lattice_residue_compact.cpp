// Causal refinements of the direct wire. Flags select parity stripping (1),
// use of four spare header bits (2) and a packed row-length directory (4).
#include "kv_lattice_residue_reader.hpp"

namespace {
using namespace kvcompact_detail;
constexpr int parity_flag = 1, nibble_flag = 2, directory_flag = 4;
unsigned stripped(unsigned z) { return (z & 1u) | ((z >> 2) << 1); }
int rice_bits(const Coords &c, const Modes &modes, bool parity) {
    int total = 0;
    for (int b = 0; b < groups; ++b) {
        const int k = modes[b];
        total += c.bits[b][k - 1];
        if (parity) {
            unsigned last = c.z[24 * b + dimension(b) - 1];
            total += int(stripped(last) >> (k - 1)) - int(last >> k) - 1;
        }
    }
    return total;
}
int row_size(const Coords &c, const Modes &modes, int flags) {
    if (!c.code) return 1;
    return 11 + (rice_bits(c, modes, flags & parity_flag) - (flags & nibble_flag ? 4 : 0) + 7) / 8;
}
void write_low(uint8_t *out, int bit, int n, unsigned value, int free) {
    if (bit < free) {
        int first = std::min(free - bit, n);
        set_bits(out + 10, 2 + bit, first, value);
        if (first < n) set_bits(out + 11, 0, n - first, value >> first);
    } else set_bits(out + 11, bit - free, n, value);
}
void write_point(const Coords &c, const Modes &modes, int flags, uint8_t tag, uint8_t *out, int size) {
    if (!c.code) { out[0] = tag << 6; return; }
    std::memset(out, 0, size);
    put16(out, c.code);
    uint64_t h = uint64_t(c.odd & 15) << 60;
    for (int b = 0; b < 5; ++b) h |= uint64_t(c.golay[b]) << (12 * b);
    for (int j = 0; j < 8; ++j) out[2 + j] = uint8_t(h >> (8 * j));
    out[10] = (c.odd >> 4) | (tag << 6);
    const bool parity = flags & parity_flag;
    const int free = flags & nibble_flag ? 4 : 0;
    int lp = 0, up = 8 * low_bytes(modes) - (parity ? 6 : 0) - free;
    for (int b = 0; b < groups; ++b) for (int i = 0; i < dimension(b); ++i) {
        bool drop = parity && i + 1 == dimension(b);
        int k = modes[b] - int(drop);
        unsigned z = c.z[24 * b + i];
        if (drop) z = stripped(z);
        write_low(out, lp, k, z, free);
        lp += k;
        up += z >> k;
        out[11 + up / 8] |= uint8_t(1 << (up % 8));
        ++up;
    }
    require(11 + (up + 7) / 8 == size, "compact Rice length mismatch");
}
template<bool parity, int free>
uint8_t decode_point(const uint8_t *row, int size, const Modes &modes, double *out) {
    if (size == 1) {
        require(!(row[0] & 63), "invalid compact zero");
        std::fill_n(out, W, 0.);
        return row[0] >> 6;
    }
    require(size >= 11 && (free || !(row[10] & 60)), "invalid compact scale or header");
    decode_direct<parity, free>(row + 2, size - 2, modes, get16(row), out);
    return row[10] >> 6;
}

uint8_t read_point(const uint8_t *row, int size, const Modes &modes, int flags, double *out) {
    switch (flags & 3) {
        case 0: return decode_point<false, 0>(row, size, modes, out);
        case 1: return decode_point<true, 0>(row, size, modes, out);
        case 2: return decode_point<false, 4>(row, size, modes, out);
        default: return decode_point<true, 4>(row, size, modes, out);
    }
}

template<class Input>
void encode(const Input *input, int step, size_t n, const uint8_t *tags, bool adapt, int cap, bool pad,
            int flags, uint32_t *offsets, uint8_t *data, size_t capacity, size_t *written) {
    require(cap >= 79 && cap <= 254 && flags >= 0 && flags <= 7, "compact options");
    size_t pos = 0, records = (n + R - 1) / R;
    for (size_t r = 0; r < records; ++r) {
        int count = int(std::min<size_t>(R, n - r * R));
        Block block; prepare(input + r * R * step, count, block);
        Modes modes = adapt && count == R ? adaptive_modes(block) : fixed;
        uint8_t desc[R]{};
        int need = 0;
        for (int j = 0; j < count; ++j) {
            int length = row_size(block[j], modes, flags);
            desc[j] = length <= cap ? uint8_t(length) : 0;
            need += desc[j] ? desc[j] : 79;
        }
        Descriptor directory = Descriptor::make(flags & directory_flag, desc, count);
        size_t start = pos, end = start + directory.bytes + need;
        if (pad) end = aligned(end);
        require(end <= capacity && end <= std::numeric_limits<uint32_t>::max(), "compact stream extent");
        offsets[r] = uint32_t(start);
        directory.write(data + start, modes, desc, count);
        pos += directory.bytes;
        for (int j = 0; j < count; ++j) {
            size_t i = r * R + j;
            require(tags[i] < 4, "invalid radius tag");
            if (j && j % 16 == 0) put16(data + start + directory.prefix_at() + 2 * (j / 16 - 1),
                                         unsigned(pos - start - directory.bytes));
            if (desc[j]) write_point(block[j], modes, flags, tags[i], data + pos, desc[j]);
            else { write_escape(input + i * step, data + pos); data[pos + 78] |= tags[i] << 6; }
            pos += desc[j] ? desc[j] : 79;
        }
        std::fill(data + pos, data + end, 0);
        pos = end;
    }
    offsets[records] = uint32_t(pos);
    *written = pos;
}
template<class F>
void visit(const uint32_t *offsets, const uint8_t *data, size_t size, size_t rows, size_t start,
           size_t count, int flags, F consume) {
    require(flags >= 0 && flags <= 7 && start <= rows && count <= rows - start, "invalid compact window");
    if (!count) return;
    const size_t records = (rows + R - 1) / R;
    require(offsets[0] == 0 && offsets[records] == size, "invalid outer directory");
    double row[W];
    size_t i = start;
    while (i < start + count) {
        size_t r = i / R, begin = offsets[r], end = offsets[r + 1];
        require(begin <= end && end <= size, "invalid record extent");
        const uint8_t *record = data + begin;
        auto desc = Descriptor::read(record, end - begin, flags & directory_flag, int(std::min<size_t>(R, rows - r * R)));
        Modes modes = desc.modes(record);
        int local = i % R, slot = local / 16;
        size_t pos = begin + desc.bytes + (slot ? get16(record + desc.prefix_at() + 2 * (slot - 1)) : 0);
        for (int j = 16 * slot; j < local; ++j) { int d = desc.width(record, j); pos += d ? d : 79; }
        size_t stop = std::min(start + count, (r + 1) * R);
        for (; i < stop; ++i) {
            int d = desc.width(record, i % R), used = d ? d : 79;
            require(pos + used <= end, "truncated compact point");
            uint8_t tag = d ? read_point(data + pos, d, modes, flags, row) : read_escape(data + pos, row);
            consume(i - start, row, tag);
            pos += used;
        }
    }
}
thread_local std::string error;
template<class F> int guard(F f) {
    try { f(); error.clear(); return 0; }
    catch (const std::exception &e) { error = e.what(); return 1; }
}
} // namespace

extern "C" {
const char *kvcmp_error() { return error.c_str(); }
int kvcmp_stats(const uint8_t *packed, size_t n, uint8_t *widths, uint64_t *hist, uint64_t *words,
                uint64_t *odds, uint64_t *scales, uint64_t *bits) {
    return guard([&] {
        std::fill_n(hist, W * 157, 0);
        std::fill_n(words, 5 * 4096, 0);
        std::fill_n(odds, 64, 0);
        std::fill_n(scales, 33921, 0);
        std::fill_n(bits, 4, 0);
        for (size_t r = 0; r < (n + R - 1) / R; ++r) {
            int count = int(std::min<size_t>(R, n - r * R));
            Block block; prepare(packed + 79 * R * r, count, block);
            Modes selected = count == R ? adaptive_modes(block) : fixed;
            for (int i = 0; i < count; ++i) {
                const Coords &c = block[i];
                ++scales[c.code];
                if (c.code) {
                    ++odds[c.odd];
                    for (int b = 0; b < 5; ++b) ++words[4096 * b + c.golay[b]];
                    for (int j = 0; j < W; ++j) ++hist[157 * j + c.z[j]];
                }
                for (int m = 0; m < 2; ++m) for (int p = 0; p < 2; ++p) {
                    int length = c.code ? rice_bits(c, m ? selected : fixed, p) : 0;
                    bits[2 * m + p] += length;
                    for (int h = 0; h < 2; ++h) {
                        int bytes = c.code ? 11 + (length - 4 * h + 7) / 8 : 1;
                        require(bytes < 256, "prospective compact width exceeds census slot");
                        widths[8 * (r * R + i) + 4 * m + p + 2 * h] = uint8_t(bytes);
                    }
                }
            }
        }
    });
}
int kvcmp_from_packed(const uint8_t *p, size_t n, const uint8_t *t, int a, int c, int pad, int f,
                      uint32_t *d, uint8_t *data, size_t cap, size_t *used) {
    return guard([&]{ encode(p, 79, n, t, a, c, pad, f, d, data, cap, used); });
}
int kvcmp_from_bf16(const uint16_t *p, size_t n, const uint8_t *t, int a, int c, int pad, int f,
                    uint32_t *d, uint8_t *data, size_t cap, size_t *used) {
    return guard([&]{ encode(p, W, n, t, a, c, pad, f, d, data, cap, used); });
}
int kvcmp_decode(const uint32_t *d, const uint8_t *data, size_t size, size_t n, size_t start, size_t count,
                 int f, double *out, uint8_t *tags) {
    return guard([&]{ visit(d, data, size, n, start, count, f, [&](size_t i, const double *row, uint8_t t) {
        std::copy_n(row, W, out + W * i); tags[i] = t;
    }); });
}
int kvcmp_row(const uint8_t *data, size_t size, uint16_t parameters, int descriptor,
              int flags, double *out, uint8_t *tag) {
    return guard([&]{
        require(parameters < 4096 && flags >= 0 && flags <= 7 && descriptor >= 0 && descriptor <= 254,
                "invalid single-row parameters");
        require(size == size_t(descriptor ? descriptor : 79), "invalid single-row extent");
        Modes modes{};
        for (int b = 0; b < groups; ++b) modes[b] = 1 + ((parameters >> (2 * b)) & 3);
        *tag = descriptor ? read_point(data, descriptor, modes, flags, out) : read_escape(data, out);
    });
}
int kvcmp_weighted(const uint32_t *d, const uint8_t *data, size_t size, size_t n, int f,
                   const double *weights, double *out) {
    return guard([&]{
        std::fill_n(out, 6 * W, 0.);
        visit(d, data, size, n, 0, n, f, [&](size_t i, const double *row, uint8_t) {
            for (int h = 0; h < 6; ++h) {
                const double mass = weights[6 * i + h];
                for (int j = 0; j < W; ++j) out[h * W + j] += mass * row[j];
            }
        });
    });
}
}

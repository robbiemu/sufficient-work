// Direct Rice coordinates for the exact 79-byte codec's selected lattice point.
// Build with kv_lattice_native.cpp, kv_selective_lattice_points.cpp and 64-bit GMP.
#include "kv_lattice_residue_common.hpp"

namespace {
using namespace kvres_detail;
void write_direct(const Coords &c, const Modes &modes, uint8_t tag, uint8_t *out, int length) {
    if (!c.code) { out[0] = tag << 6; return; }
    std::memset(out, 0, length);
    put16(out, c.code);
    uint64_t h = uint64_t(c.odd & 15) << 60;
    for (int b = 0; b < 5; ++b) h |= uint64_t(c.golay[b]) << (12 * b);
    for (int j = 0; j < 8; ++j) out[2 + j] = uint8_t(h >> (8 * j));
    out[10] = (c.odd >> 4) | (tag << 6);
    uint8_t *low = out + 11, *unary = low + low_bytes(modes);
    unsigned lp = 0, up = 0;
    for (int b = 0; b < groups; ++b) {
        const int k = modes[b];
        for (int i = 0; i < dimension(b); ++i) {
            unsigned z = c.z[24 * b + i], q = z >> k;
            unsigned digit = (z & ((1u << k) - 1)) << (lp % 8);
            low[lp / 8] |= uint8_t(digit);
            if (digit >= 256) low[lp / 8 + 1] |= uint8_t(digit >> 8);
            lp += k;
            up += q;
            unary[up / 8] |= uint8_t(1 << (up % 8));
            ++up;
        }
    }
    require(unary + (up + 7) / 8 == out + length, "direct length mismatch");
}
uint8_t read_direct(const uint8_t *row, int length, const Modes &modes, double *out) {
    if (length == 1) {
        require((row[0] & 63) == 0, "malformed compact zero");
        std::fill_n(out, W, 0.);
        return row[0] >> 6;
    }
    const int lows = low_bytes(modes);
    require(length >= 11 + lows + 16, "truncated direct row");
    const int code = get16(row);
    require(code > 0 && code <= 265 * 128 && !(row[10] & 60), "invalid direct scale or flags");
    uint64_t h = 0;
    for (int j = 0; j < 8; ++j) h |= uint64_t(row[2 + j]) << (8 * j);
    int odds = int(h >> 60) | ((row[10] & 3) << 4);
    const double scale = std::ldexp(double(111 * (128 + (code - 1) % 128)), (code - 1) / 128 - 155);
    const uint8_t *low = row + 11;
    Unary unary{low + lows, row + length};
    unsigned lp = 0;
    int norm2 = 0;
    for (int b = 0; b < groups; ++b) {
        int y[24], parity = 0, k = modes[b], odd = (odds >> b) & 1;
        uint32_t word = b < 5 ? golay[(h >> (12 * b)) & 4095] : 0;
        for (int i = 0; i < dimension(b); ++i) {
            unsigned v = (unsigned(low[lp / 8]) | (unsigned(low[lp / 8 + 1]) << 8)) >> (lp % 8);
            lp += k;
            unsigned z = (unary.pop() << k) | (v & ((1u << k) - 1));
            require(z <= 156, "direct integer out of range");
            int t = (z & 1) ? -1 - int(z / 2) : int(z / 2);
            parity ^= t & 1;
            int bit = (word >> i) & 1;
            y[i] = b == 5 ? 4 * t + 2 * odd : (odd ? (1 - 2 * bit) * (1 + 4 * t) : 4 * t + 2 * bit);
            norm2 += (b == 5 ? 1 : 2) * y[i] * y[i];
        }
        require(parity == (b == 5 ? 0 : odd), "direct block parity");
        if (b < 5) for (int i = 0; i < 24; i += 2) {
            out[24 * b + i] = scale * (y[i] + y[i + 1]);
            out[24 * b + i + 1] = scale * (y[i] - y[i + 1]);
        } else for (int i = 0; i < 8; ++i) out[120 + i] = scale * y[i];
    }
    require(norm2 % 32 == 0 && norm2 <= 32 * 3018, "direct point outside ball");
    require(unary.next == unary.end && !unary.bits && unary.left < 8, "noncanonical unary padding");
    return row[10] >> 6;
}
template<class Input>
void encode(const Input *input, int step, size_t n, const uint8_t *tags, bool adapt, int cap, bool pad,
            uint32_t *offsets, uint8_t *data, size_t capacity, size_t *written) {
    require(cap >= 79 && cap <= 254, "direct cap must be 79..254");
    const size_t records = (n + R - 1) / R;
    size_t pos = 0;
    for (size_t r = 0; r < records; ++r) {
        int count = int(std::min<size_t>(R, n - r * R));
        Block block;
        prepare(input + r * R * step, count, block);
        Modes modes = adapt && count == R ? adaptive_modes(block) : fixed;
        require(pos + header <= capacity, "record capacity");
        size_t start = pos;
        offsets[r] = uint32_t(start);
        uint8_t *desc = data + start;
        pos += header;
        std::memset(desc, 0, header);
        put16(desc + 142, pack_modes(modes));
        for (int i = 0; i < count; ++i) {
            size_t j = r * R + i;
            require(tags[j] < 4, "invalid radius tag");
            if (i && i % 16 == 0) put16(desc + 128 + 2 * (i / 16 - 1), unsigned(pos - start - header));
            int length = direct_length(block[i], modes);
            desc[i] = length <= cap ? uint8_t(length) : 0;
            size_t size = desc[i] ? length : 79;
            require(pos + size <= capacity, "row capacity");
            if (desc[i]) write_direct(block[i], modes, tags[j], data + pos, length);
            else { write_escape(input + j * step, data + pos); data[pos + 78] |= tags[j] << 6; }
            pos += size;
        }
        size_t end = pad ? aligned(pos) : pos;
        require(end <= capacity && end <= std::numeric_limits<uint32_t>::max(), "stream offset overflow");
        std::fill(data + pos, data + end, 0);
        pos = end;
    }
    offsets[records] = uint32_t(pos);
    *written = pos;
}

template<class F>
void visit(const uint32_t *offsets, const uint8_t *data, size_t size, size_t rows,
           size_t start, size_t length, F consume) {
    require(start <= rows && length <= rows - start, "row window outside history");
    if (!length) return;
    const size_t records = (rows + R - 1) / R;
    require(offsets[0] == 0 && offsets[records] == size, "invalid record directory");
    double row[W];
    size_t i = start;
    while (i < start + length) {
        size_t record = i / R;
        size_t begin = offsets[record], end = offsets[record + 1];
        require(begin + header <= end && end <= size, "bad sealed record extent");
        const uint8_t *desc = data + begin;
        Modes modes = unpack_modes(desc);
        int local = i % R, slot = local / 16;
        size_t pos = begin + header + (slot ? get16(desc + 128 + 2 * (slot - 1)) : 0);
        for (int j = 16 * slot; j < local; ++j) pos += desc[j] ? desc[j] : 79;
        size_t stop = std::min(start + length, (record + 1) * R);
        for (; i < stop; ++i) {
            int n = desc[i % R], used = n ? n : 79;
            require(pos + used <= end, "truncated sealed coordinate row");
            uint8_t tag = n ? read_direct(data + pos, n, modes, row) : read_escape(data + pos, row);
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
const char *kvres_error() { return error.c_str(); }
// The two width columns give each sealed row's exact prospective direct byte
// length before applying a cap. The open record uses fixed k=2 until sealed.
int kvres_widths(const uint8_t *payload, size_t n, uint16_t *lengths, uint8_t *modes_out) {
    return guard([&] {
        for (size_t r = 0; r < (n + R - 1) / R; ++r) {
            int count = int(std::min<size_t>(R, n - r * R));
            Block block;
            prepare(payload + 79 * R * r, count, block);
            auto modes = count == R ? adaptive_modes(block) : fixed;
            for (int b = 0; b < groups; ++b) modes_out[groups * r + b] = modes[b];
            for (int i = 0; i < count; ++i) {
                lengths[2 * (r * R + i)] = direct_length(block[i], fixed);
                lengths[2 * (r * R + i) + 1] = direct_length(block[i], modes);
            }
        }
    });
}
int kvres_from_packed(const uint8_t *payload, size_t n, const uint8_t *tags, int adapt, int cap, int pad,
                      uint32_t *directory, uint8_t *data, size_t capacity, size_t *used) {
    return guard([&] { encode(payload, 79, n, tags, adapt, cap, pad, directory, data, capacity, used); });
}
int kvres_from_bf16(const uint16_t *words, size_t n, const uint8_t *tags, int adapt, int cap, int pad,
                    uint32_t *directory, uint8_t *data, size_t capacity, size_t *used) {
    return guard([&] { encode(words, W, n, tags, adapt, cap, pad, directory, data, capacity, used); });
}
int kvres_decode(const uint32_t *directory, const uint8_t *data, size_t size, size_t n, size_t start,
                 size_t length, double *out, uint8_t *tags) {
    return guard([&] {
        visit(directory, data, size, n, start, length, [&](size_t i, const double *row, uint8_t tag) {
            std::copy_n(row, W, out + W * i);
            tags[i] = tag;
        });
    });
}
int kvres_row(const uint8_t *payload, size_t size, uint16_t parameters, int descriptor,
              double *out, uint8_t *tag) {
    return guard([&] {
        require(descriptor >= 0 && descriptor <= 254 && size == size_t(descriptor ? descriptor : 79),
                "single-row extent mismatch");
        require(parameters < 4096, "bad single-row Rice parameters");
        Modes modes{};
        for (int b = 0; b < groups; ++b) modes[b] = 1 + ((parameters >> (2 * b)) & 3);
        *tag = descriptor ? read_direct(payload, descriptor, modes, out) : read_escape(payload, out);
    });
}
int kvres_weighted(const uint32_t *directory, const uint8_t *data, size_t size, size_t n,
                   const double *weights, double *out) {
    return guard([&] {
        std::fill_n(out, 6 * W, 0.);
        visit(directory, data, size, n, 0, n, [&](size_t i, const double *row, uint8_t) {
            for (int h = 0; h < 6; ++h) {
                double mass = weights[6 * i + h];
                for (int j = 0; j < W; ++j) out[h * W + j] += mass * row[j];
            }
        });
    });
}
}

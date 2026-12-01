// Direct coordinates with an independently readable scale and radius plane in each record.
#include "kv_lattice_residue_reader.hpp"

namespace {
using namespace kvcompact_detail;
constexpr unsigned max_scale = 265 * 128;
int width(unsigned value) { return value ? 32 - __builtin_clz(value) : 0; }

unsigned delta(const uint8_t *p, int slot, int bits) {
    if (!bits) return 0;
    const int bit = slot * bits, shift = bit % 8;
    p += bit / 8;
    unsigned v = p[0];
    if (shift + bits > 8) v |= unsigned(p[1]) << 8;
    if (shift + bits > 16) v |= unsigned(p[2]) << 16;
    return (v >> shift) & ((1u << bits) - 1);
}
void put_delta(uint8_t *p, int slot, int bits, unsigned d) {
    if (!bits) return;
    const int bit = slot * bits, shift = bit % 8;
    p += bit / 8;
    unsigned v = d << shift;
    p[0] |= uint8_t(v);
    if (shift + bits > 8) p[1] |= uint8_t(v >> 8);
    if (shift + bits > 16) p[2] |= uint8_t(v >> 16);
}
struct Planes {
    int base, bits;
    int extent() const { return 36 + 16 * bits; }
    int useful(int n) const { return 4 + (n + 3) / 4 + (bits * n + 7) / 8; }
    static Planes make(const uint16_t *codes, int count) {
        if (count < R) return {0, 16};
        auto mm = std::minmax_element(codes, codes + count);
        return {*mm.first, width(*mm.second - *mm.first)};
    }
    static Planes read(const uint8_t *p, size_t size, int count) {
        require(size >= 4, "truncated scale base");
        int base = get16(p), bits = p[2];
        require(base <= int(max_scale) && bits <= 16 && p[3] + 1 == count, "invalid scale plane header");
        require(count == R || (base == 0 && bits == 16), "open scale plane must contain raw codes");
        Planes h{base, bits};
        require(size >= size_t(h.extent()), "truncated scale or tag plane");
        return h;
    }
    uint16_t code(const uint8_t *record, int i) const {
        unsigned value = base + delta(record + 36, i, bits);
        require(value <= max_scale, "invalid scale code");
        return uint16_t(value);
    }
    static uint8_t tag(const uint8_t *record, int i) { return (record[4 + i / 4] >> (2 * (i % 4))) & 3; }
    void write(uint8_t *p, const uint16_t *codes, const uint8_t *tags, int n) const {
        std::memset(p, 0, extent());
        put16(p, base); p[2] = bits; p[3] = n - 1;
        for (int i = 0; i < n; ++i) {
            p[4 + i / 4] |= tags[i] << (2 * (i % 4));
            put_delta(p + 36, i, bits, codes[i] - base);
        }
    }
};
int body_size(int d) { return d ? d : 77; }

// The last unary terminator identifies the meaningful bit length within the
// final byte. Two former tag bits in the compact row now carry Rice bits.
int move_point(const uint8_t *src, int d, uint16_t &code, uint8_t &tag, uint8_t *out) {
    if (d == 1) {
        require(!(src[0] & 63), "invalid compact zero row");
        code = 0; tag = src[0] >> 6; out[0] = 0;
        return 1;
    }
    require(!d || d >= 13, "truncated compact row");
    code = get16(src);
    require(code <= max_scale && (!d || code), "invalid source scale");
    if (!d) {
        tag = src[78] >> 6;
        std::copy_n(src + 2, 77, out); out[76] &= 63;
        return 0;
    }
    tag = src[10] >> 6;
    int tail = d - 11;
    require(src[d - 1] != 0, "missing final Rice terminator");
    int bits = 8 * (tail - 1) + width(src[d - 1]);
    int new_tail = (bits - 2 + 7) / 8;
    require(new_tail > 0 && new_tail <= tail, "invalid compact tail");
    std::copy_n(src + 2, 8, out);
    out[8] = (src[10] & 63) | (src[11] << 6);
    for (int j = 0; j < new_tail; ++j)
        out[9 + j] = (src[11 + j] >> 2) | (j + 1 < tail ? src[12 + j] << 6 : 0);
    return 9 + new_tail;
}
void transcode(const uint32_t *old_offsets, const uint8_t *old, size_t old_size, size_t n, bool pad,
               uint32_t *offsets, uint8_t *data, size_t cap, size_t *used) {
    size_t pos = 0, records = (n + R - 1) / R;
    require(old_offsets[0] == 0 && old_offsets[records] == old_size, "invalid source directory");
    for (size_t r = 0; r < records; ++r) {
        size_t begin = old_offsets[r], end = old_offsets[r + 1];
        int count = int(std::min<size_t>(R, n - r * R));
        require(begin < end && end <= old_size, "invalid compact record extent");
        const uint8_t *rec = old + begin;
        auto before = Descriptor::read(rec, end - begin, true, count);
        Modes modes = before.modes(rec);
        require(count == R || modes == fixed, "open record requires fixed k=2");
        size_t at = begin + before.bytes;
        uint8_t rows[R][254], desc[R]{}, tags[R]{};
        uint16_t codes[R]{};
        int payload = 0;
        for (int j = 0; j < count; ++j) {
            int d = before.width(rec, j), from = d ? d : 79;
            require(d <= 254 && at + from <= end, "invalid compact source body");
            if (j && j % 16 == 0)
                require(get16(rec + 4 + 2 * (j / 16 - 1)) == at - begin - before.bytes,
                        "invalid compact source checkpoint");
            desc[j] = uint8_t(move_point(old + at, d, codes[j], tags[j], rows[j]));
            payload += body_size(desc[j]);
            at += from;
        }
        require(end - at < 128 && std::all_of(old + at, old + end, [](uint8_t b){return b == 0;}),
                "invalid compact record padding");
        auto h = Planes::make(codes, count);
        auto next = Descriptor::make(true, desc, count);
        size_t record_start = pos, logical_end = pos + h.extent() + next.bytes + payload;
        size_t stop = pad ? aligned(logical_end) : logical_end;
        require(stop <= cap && stop <= std::numeric_limits<uint32_t>::max(), "scale plane stream extent");
        offsets[r] = uint32_t(pos);
        h.write(data + pos, codes, tags, count);
        uint8_t *index = data + pos + h.extent();
        next.write(index, modes, desc, count);
        pos += h.extent() + next.bytes;
        size_t body_start = pos;
        for (int j = 0; j < count; ++j) {
            if (j && j % 16 == 0) put16(index + 4 + 2 * (j / 16 - 1), unsigned(pos - body_start));
            int size = body_size(desc[j]);
            std::copy_n(rows[j], size, data + pos); pos += size;
        }
        require(pos == logical_end && record_start < pos, "scale plane encoder length");
        std::fill(data + pos, data + stop, 0); pos = stop;
    }
    offsets[records] = uint32_t(pos); *used = pos;
}
void decode_one(const uint8_t *src, int d, uint16_t code, uint8_t tag, const Modes &modes, double *out) {
    require(code <= max_scale && tag < 4 && d >= 0 && d <= 254, "invalid plane row metadata");
    if (!d) {
        require((src[76] & 192) == 0, "invalid canonical escape high bits");
        uint8_t row[79];
        put16(row, code); std::copy_n(src, 77, row + 2);
        read_escape(row, out);
    } else if (d == 1) {
        require(!code && !src[0], "invalid plane zero");
        std::fill_n(out, W, 0.);
    } else {
        require(code > 0, "zero scale with a coordinate body");
        decode_direct<true, 6>(src, d, modes, code, out);
    }
}
template<class Metadata, class Sink>
void visit_body(const uint8_t *body, size_t size, int count, int first, int last, Metadata metadata, Sink sink) {
    auto index = Descriptor::read(body, size, true, count);
    Modes modes = index.modes(body);
    require(count == R || modes == fixed, "open record requires fixed k=2");
    int slot = first / 16;
    size_t pos = index.bytes + (slot ? get16(body + 4 + 2 * (slot - 1)) : 0);
    for (int i = 16 * slot; i < first; ++i) pos += body_size(index.width(body, i));
    double point[W];
    for (int i = first; i < last; ++i) {
        if (i && i % 16 == 0) require(pos - index.bytes == get16(body + 4 + 2 * (i / 16 - 1)),
                                        "invalid body checkpoint");
        int d = index.width(body, i), bytes = body_size(d);
        require(pos + bytes <= size, "truncated plane coordinate body");
        auto [code, tag] = metadata(i);
        decode_one(body + pos, d, code, tag, modes, point);
        sink(i, point, tag); pos += bytes;
    }
}
template<class F>
void records(const uint32_t *offsets, const uint8_t *data, size_t size, size_t n, size_t first, size_t length, F f) {
    require(first <= n && length <= n - first, "invalid scale plane window");
    require(offsets[0] == 0 && offsets[(n + R - 1) / R] == size, "invalid outer directory");
    for (size_t i = first; i < first + length;) {
        size_t r = i / R, start = offsets[r], end = offsets[r + 1], next = std::min(first + length, (r + 1) * R);
        require(start < end && end <= size, "invalid plane record extent");
        int count = int(std::min<size_t>(R, n - r * R));
        const uint8_t *p = data + start;
        auto h = Planes::read(p, end - start, count);
        f(r, p, end - start, h, count, int(i % R), int(next - r * R));
        i = next;
    }
}
template<class Sink>
void visit(const uint32_t *o, const uint8_t *d, size_t size, size_t n, size_t first, size_t length, Sink sink) {
    records(o, d, size, n, first, length, [&](size_t r, const uint8_t *p, size_t extent, Planes h, int count,
                                               int a, int b) {
        visit_body(p + h.extent(), extent - h.extent(), count, a, b,
                   [&](int i){return std::pair{h.code(p, i), h.tag(p, i)};},
                   [&](int i, const double *row, uint8_t t){sink(r * R + i - first, row, t);});
    });
}
thread_local std::string error;
template<class F> int guarded(F f) {
    try { f(); error.clear(); return 0; }
    catch (const std::exception &e) { error = e.what(); return 1; }
}
} // namespace

extern "C" {
const char *kvplane_error() { return error.c_str(); }
int kvplane_transcode(const uint32_t *o, const uint8_t *d, size_t size, size_t n, int pad,
                      uint32_t *offsets, uint8_t *out, size_t cap, size_t *used) {
    return guarded([&]{transcode(o, d, size, n, pad, offsets, out, cap, used);});
}
int kvplane_headers(const uint32_t *o, const uint8_t *d, size_t size, size_t n, size_t first, size_t length,
                    uint16_t *codes, uint8_t *tags) {
    return guarded([&]{records(o, d, size, n, first, length, [&](size_t r, const uint8_t *p, size_t, Planes h,
                                                                  int, int a, int b){
        for (int i = a; i < b; ++i) {size_t j = r * R + i - first; codes[j] = h.code(p, i); tags[j] = h.tag(p, i);}
    });});
}
int kvplane_decode(const uint32_t *o, const uint8_t *d, size_t size, size_t n, size_t first, size_t length,
                   double *out, uint8_t *tags) {
    return guarded([&]{visit(o, d, size, n, first, length, [&](size_t i, const double *row, uint8_t t){
        std::copy_n(row, W, out + W * i); tags[i] = t;
    });});
}
int kvplane_weighted(const uint32_t *o, const uint8_t *d, size_t size, size_t n, const double *mass, double *out) {
    return guarded([&]{
        std::fill_n(out, 6 * W, 0.);
        visit(o, d, size, n, 0, n, [&](size_t i, const double *row, uint8_t){
            for (int h = 0; h < 6; ++h) {
                const double weight = mass[6 * i + h];
                for (int j = 0; j < W; ++j) out[W * h + j] += weight * row[j];
            }
        });
    });
}
int kvplane_body(const uint8_t *body, size_t size, int count, const uint16_t *codes, const uint8_t *tags,
                 double *out) {
    return guarded([&]{
        require(0 < count && count <= R, "invalid retained record length");
        visit_body(body, size, count, 0, count, [&](int i){return std::pair{codes[i], tags[i]};},
                   [&](int i, const double *row, uint8_t){std::copy_n(row, W, out + W * i);});
    });
}
int kvplane_body_weighted(const uint8_t *body, size_t size, int count, const uint16_t *codes,
                          const uint8_t *tags, const double *mass, double *out) {
    return guarded([&]{
        require(0 < count && count <= R, "invalid weighted record length");
        visit_body(body, size, count, 0, count, [&](int i){return std::pair{codes[i], tags[i]};},
                   [&](int i, const double *row, uint8_t){
            for (int h = 0; h < 6; ++h) {
                const double w = mass[6 * i + h];
                for (int j = 0; j < W; ++j) out[W * h + j] += w * row[j];
            }
        });
    });
}
int kvplane_row(const uint8_t *body, size_t size, uint16_t code, int tag, uint16_t parameters,
                int descriptor, double *out) {
    return guarded([&]{
        require(descriptor >= 0 && descriptor <= 254 && tag >= 0 && tag < 4 && parameters < 4096
                && size == size_t(body_size(descriptor)), "invalid positioned row");
        Modes modes{};
        for (int b = 0; b < groups; ++b) modes[b] = 1 + ((parameters >> (2*b)) & 3);
        decode_one(body, descriptor, code, uint8_t(tag), modes, out);
    });
}
int kvplane_layout(const uint32_t *o, const uint8_t *d, size_t size, size_t n, uint32_t *values) {
    return guarded([&]{records(o, d, size, n, 0, n, [&](size_t r, const uint8_t *p, size_t extent, Planes h,
                                                           int count, int, int){
        const uint8_t *body = p + h.extent();
        auto index = Descriptor::read(body, extent - h.extent(), true, count);
        int total = index.bytes;
        for (int i = 0; i < count; ++i) {
            if (i && i % 16 == 0) require(get16(body+4+2*(i/16-1)) == total-index.bytes, "invalid layout offset");
            total += body_size(index.width(body,i));
        }
        require(size_t(h.extent()+total) <= extent && extent - h.extent() - total < 128, "invalid plane body extent");
        uint32_t *v = values + 5*r;
        v[0] = h.extent()+total; v[1] = h.extent(); v[2] = h.useful(count); v[3] = h.bits; v[4] = index.bytes;
    });});
}
}

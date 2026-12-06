/* Query-independent native K10/V6 seal. Build without fast math or FP contraction. */

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#else
#include <cblas.h>
#endif

_Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && DBL_MANT_DIG == 53 &&
               FLT_EVAL_METHOD == 0 && sizeof(float) == 4,
               "requires binary32 and binary64 evaluation at declared precision");

enum { WIDTH = 128, ROWS = 128, CELLS = ROWS * WIDTH, PAGE = 32, PAGES = ROWS / PAGE };

static const float up_margin = 1.0f + 0x1p-15f;
static const float down_margin = 1.0f - 0x1p-15f;
static const float add_margin = 1.0f + 0x1p-22f;

typedef struct {
    float k[CELLS], v[CELLS];
    float kr[CELLS], vr[CELLS], kc[CELLS];
} Work;

typedef struct {
    float row, operator_norm, lower;
} Geometry;

typedef struct {
    double mid[WIDTH], slope[WIDTH], inverse[WIDTH];
} KeyScale;

static float widen(uint16_t word) {
    uint32_t bits = (uint32_t)word << 16;
    float value;
    memcpy(&value, &bits, sizeof(value));
    return value;
}

static uint16_t bf16_nearest(float value) {
    uint32_t bits;
    memcpy(&bits, &value, sizeof(bits));
    return (uint16_t)((bits + 0x7fffu + ((bits >> 16) & 1u)) >> 16);
}

static int unpack(const uint16_t *words, float *values) {
    for (int i = 0; i < CELLS; ++i) {
        uint16_t magnitude = words[i] & 0x7fffu;
        if (magnitude > 0x4780u) return 0; /* 2^16, excluding NaN and infinity */
        if (magnitude != 0 && magnitude < 0x2780u) {
            unsigned exponent = magnitude >> 7;
            if (exponent < 72 || (magnitude & ((1u << (79 - exponent)) - 1u))) return 0;
        }
        values[i] = widen(words[i]);
    }
    return 1;
}

static float upper_norm(float squared) {
    return sqrtf(squared) * up_margin;
}

static float maxf(float a, float b) {
    return a > b ? a : b;
}

static float minf(float a, float b) {
    return a < b ? a : b;
}

static int encode(const float *x, float *residual, int bits, uint16_t *mu_out,
                  uint16_t *slope_out, int8_t *high_out, int8_t *shared, float *key_codes,
                  float *proxy_row, float *shifted_row, float *mu_row, float *slope_row) {
    float low[WIDTH], high[WIDTH], mu[WIDTH], slope[WIDTH], divisor[WIDTH];
    memcpy(low, x, sizeof(low));
    memcpy(high, x, sizeof(high));
    for (int row = 1; row < ROWS; ++row) {
        for (int c = 0; c < WIDTH; ++c) {
            float value = x[row * WIDTH + c];
            low[c] = minf(low[c], value);
            high[c] = maxf(high[c], value);
        }
    }

    const int half = 1 << (bits - 1);
    const float midpoint_shift = .5f / (2*half - 1);
    const float lo_step = 1.0f / half, hi_step = 1.0f / (half - 1);
    float mu_sq = 0.0f, slope_sq = 0.0f;
    for (int c = 0; c < WIDTH; ++c) {
        float m = widen(bf16_nearest((low[c] + high[c])*.5f + (high[c] - low[c])*midpoint_shift));
        float s = widen(bf16_nearest(maxf((m - low[c])*lo_step, (high[c] - m)*hi_step)));
        m = rintf(m * 0x1p34f) * 0x1p-34f;
        s = rintf(s * 0x1p34f) * 0x1p-34f;
        if (fabsf(m) > 0x1p16f || s > minf(0x1p16f, 0x1p17f / half)) return 0;
        mu[c] = m;
        slope[c] = s;
        divisor[c] = s != 0.0f ? s : 1.0f;
        mu_out[c] = bf16_nearest(m);
        slope_out[c] = bf16_nearest(s);
        mu_sq += m*m;
        slope_sq += s*s;
    }
    *mu_row = upper_norm(mu_sq);
    *slope_row = upper_norm(slope_sq);

    for (int page = 0; page < PAGES; ++page) {
        float proxy_peak = 0.0f, shifted_peak = 0.0f;
        for (int r = 0; r < PAGE; ++r) {
            int start = (page * PAGE + r) * WIDTH;
            float proxy_sq = 0.0f, shifted_sq = 0.0f;
            for (int c = 0; c < WIDTH; ++c) {
                int i = start + c;
                float shifted = x[i] - mu[c];
                float nearest = rintf(shifted / divisor[c]);
                int code = (int)maxf(-half, minf(half - 1, nearest));
                float product = slope[c] * code;
                float proxy = mu[c] + product;
                residual[i] = shifted - product;
                proxy_sq += proxy * proxy;
                shifted_sq += shifted * shifted;
                if (bits == 10) {
                    high_out[i] = (int8_t)((code + 512) / 4 - 128);
                    shared[i] = (int8_t)((code + 512) % 4);
                    key_codes[i] = (float)code;
                } else {
                    shared[i] = (int8_t)(shared[i] + 4*code);
                }
            }
            proxy_peak = maxf(proxy_peak, proxy_sq);
            shifted_peak = maxf(shifted_peak, shifted_sq);
        }
        proxy_row[page] = upper_norm(proxy_peak);
        shifted_row[page] = upper_norm(shifted_peak);
    }
    return 1;
}

static Geometry geometry(const float *x, int with_operator) {
    float peak = 0.0f, total = 0.0f;
    for (int row = 0; row < PAGE; ++row) {
        float squared = 0.0f;
        for (int c = 0; c < WIDTH; ++c) squared += x[row * WIDTH + c] * x[row * WIDTH + c];
        peak = maxf(peak, squared);
        total += squared;
    }
    Geometry out = { upper_norm(peak), 0.0f, sqrtf(peak) * down_margin };
    if (!with_operator || total == 0.0f) return out;

    float upper[PAGE * PAGE];
    double first[PAGE * PAGE], second[PAGE * PAGE];
    double *g = first, *h = second;
    cblas_ssyrk(CblasRowMajor, CblasUpper, CblasNoTrans, PAGE, WIDTH,
                1.0f, x, WIDTH, 0.0f, upper, PAGE);
    for (int r = 0; r < PAGE; ++r) {
        for (int c = r; c < PAGE; ++c) g[r*PAGE + c] = upper[r*PAGE + c];
        for (int c = r + 1; c < PAGE; ++c) g[c*PAGE + r] = upper[r*PAGE + c];
    }
    float row_sum = 0.0f;
    for (int r = 0; r < PAGE; ++r) {
        float sum = 0.0f;
        for (int c = 0; c < PAGE; ++c) sum += (float)fabs(g[r*PAGE + c]);
        row_sum = maxf(row_sum, sum);
    }

    double radii[3];
    for (int step = 0; step < 3; ++step) {
        cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, PAGE, PAGE,
                    1.0, g, PAGE, 0.0, h, PAGE);
        double trace = 0.0;
        for (int r = 0; r < PAGE; ++r) {
            trace += h[r*PAGE + r];
            for (int c = r + 1; c < PAGE; ++c) h[c*PAGE + r] = h[r*PAGE + c];
        }
        radii[step] = 0x1p-46 * trace;
        double *next = h;
        h = g;
        g = next;
    }
    double squared = 0.0;
    for (int i = 0; i < PAGE * PAGE; ++i) squared += g[i] * g[i];
    double power = sqrt(squared + 0x1p-990);
    for (int step = 2; step >= 0; --step) power = sqrt(power + radii[step]);
    float norm = minf(row_sum, (float)power);
    out.operator_norm = minf(upper_norm(total), upper_norm(norm + 0x1p-16f*total));
    return out;
}

static Geometry residual_geometry(const float *x, float shifted_row) {
    Geometry out = geometry(x, 1);
    float error = (shifted_row + out.row) * 0x1p-22f;
    out.row = (out.row + error) * add_margin;
    out.operator_norm = (out.operator_norm + 8.0f*error) * add_margin;
    return out;
}

static void prepare_key_scale(KeyScale *out, const uint16_t *mid, const uint16_t *slope) {
    for (int c = 0; c < WIDTH; ++c) {
        out->mid[c] = widen(mid[c]);
        out->slope[c] = widen(slope[c]);
        out->inverse[c] = 1.0 / maxf((float)out->slope[c], 0x1p-34f);
    }
}

static Geometry scaled_key_geometry(const float *x, const float *code, const KeyScale *scale) {
    float normed[PAGE * WIDTH];
    float peak = 0.0f;
    for (int r = 0; r < PAGE; ++r) {
        for (int c = 0; c < WIDTH; ++c) {
            int i = r * WIDTH + c;
            double proxy = scale->mid[c] + scale->slope[c] * code[i];
            normed[i] = (float)(((double)x[i] - proxy) * scale->inverse[c]);
            peak = maxf(peak, fabsf(normed[i]));
        }
    }
    if (peak == 0.0f) return (Geometry){0};

    int exponent;
    frexpf(peak, &exponent);
    const float normalize = ldexpf(1.0f, -exponent);
    for (int i = 0; i < PAGE * WIDTH; ++i) {
        float entry = normed[i] * normalize;
        // The kept binary32 entries lie on the ordinary geometry lattice.
        normed[i] = fabsf(entry) < 0x1p-32f ? 0.0f : entry;
    }
    Geometry result = geometry(normed, 1);
    const float margin = 1.0f + 0x1p-19f;
    result.row = ldexpf((result.row + 0x1p-28f)*margin, exponent);
    result.operator_norm = ldexpf((result.operator_norm + 0x1p-26f)*margin, exponent);
    result.operator_norm = minf(result.operator_norm, 8.0f*result.row);
    return result;
}

static int seal_tiles(size_t count, const uint16_t *k, const uint16_t *v, uint16_t *headers,
                      int8_t *packed, float *metadata, float *scales, int with_slope) {
    if (!count || count > 512 || fegetround() != FE_TONEAREST) return -1;
    Work *w = malloc(sizeof(*w));
    if (!w) return -2;
    int status = 0;
    for (size_t t = 0; t < count; ++t) {
        size_t input = t * CELLS;
        if (!unpack(k + input, w->k) || !unpack(v + input, w->v)) { status = -3; break; }
        uint16_t *header = headers + t*WIDTH;
        int8_t *high = packed + input, *shared = high + count*CELLS;
        float kp[PAGES], vp[PAGES], k_shifted[PAGES], v_shifted[PAGES], km, ks, vm, vs;
        if (!encode(w->k, w->kr, 10, header, header + count*WIDTH,
                    high, shared, w->kc, kp, k_shifted, &km, &ks) ||
            !encode(w->v, w->vr, 6, header + 2*count*WIDTH, header + 3*count*WIDTH,
                    NULL, shared, NULL, vp, v_shifted, &vm, &vs)) { status = -4; break; }

        KeyScale key_scale;
        if (with_slope) prepare_key_scale(&key_scale, header, header + count*WIDTH);
        float value_lower = 0.0f, value_upper = 0.0f;
        for (int page = 0; page < PAGES; ++page) {
            int start = page * PAGE * WIDTH;
            Geometry exact_k = geometry(w->k + start, 0), exact_v = geometry(w->v + start, 1);
            Geometry rk = residual_geometry(w->kr + start, k_shifted[page]);
            Geometry rv = residual_geometry(w->vr + start, v_shifted[page]);
            Geometry code = geometry(w->kc + start, 1);
            float fields[] = { maxf(km, kp[page]*add_margin), exact_k.row, exact_v.row,
                               minf(exact_v.operator_norm, 8.0f*exact_v.row),
                               rk.row, minf(rk.operator_norm, 8.0f*rk.row),
                               rv.row, minf(rv.operator_norm, 8.0f*rv.row),
                               code.row, minf(code.operator_norm, 8.0f*code.row) };
            for (int field = 0; field < 10; ++field) {
                if (!(fields[field] <= 0x1p26f)) status = -5;
                metadata[(field*count + t)*PAGES + page] = fields[field];
            }
            if (with_slope) {
                Geometry scaled = scaled_key_geometry(w->k + start, w->kc + start, &key_scale);
                if (!(scaled.row <= 0x1p60f && scaled.operator_norm <= 0x1p60f)) status = -5;
                metadata[(10*count + t)*PAGES + page] = scaled.row;
                metadata[(11*count + t)*PAGES + page] = scaled.operator_norm;
            }
            value_lower = maxf(value_lower, exact_v.lower);
            value_upper = maxf(value_upper, maxf(exact_v.row, vp[page]*add_margin));
        }
        scales[t] = value_lower;
        scales[count + t] = value_upper;
        scales[2*count + t] = (vm + 32.0f*vs) * add_margin;
        if (status) break;
    }
    free(w);
    return status;
}

/* The caller publishes the field-major output only on success. */
int rekv_seal_tiles(size_t count, const uint16_t *k, const uint16_t *v, uint16_t *headers,
                    int8_t *packed, float *metadata, float *scales) {
    return seal_tiles(count, k, v, headers, packed, metadata, scales, 0);
}

/* Same layout with two additional page geometry fields after the first ten. */
int rekv_seal_tiles_slope(size_t count, const uint16_t *k, const uint16_t *v, uint16_t *headers,
                          int8_t *packed, float *metadata, float *scales) {
    return seal_tiles(count, k, v, headers, packed, metadata, scales, 1);
}

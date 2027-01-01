/* SPDX-License-Identifier: GPL-3.0-or-later
 * Unit tests of the engine against closed-form properties of the Butterworth and
 * Chebyshev filters (no external reference needed). Exit code = number of failures.
 */
#include "dspw/dspw.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures = 0;
#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            ++failures;                                                         \
            fprintf(stderr, "%s:%d: CHECK(%s) failed: ", __FILE__, __LINE__, #cond); \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                                \
        }                                                                       \
    } while (0)

#define NGRID 4096

typedef long double ld;

/* One design request; f2 is used by band filters only, n is the prototype order; r is Rp
 * (Chebyshev I) or Rs (Chebyshev II). family and r default to Butterworth. */
typedef struct {
    dspw_type type;
    double fs, f1, f2;
    int n;
    dspw_family family;
    double r;
} spec;

static const char *type_name[] = { "LP", "HP", "BP", "BS" };
#define LAST_TYPE DSPW_BANDSTOP

static dspw_status design(dspw_filter *f, const spec *s)
{
    if (s->family == DSPW_CHEBY1)
        return dspw_cheby1(f, s->type, s->fs, s->f1, s->f2, s->n, s->r);
    if (s->family == DSPW_CHEBY2)
        return dspw_cheby2(f, s->type, s->fs, s->f1, s->f2, s->n, s->r);
    switch (s->type) {
    case DSPW_LOWPASS: return dspw_butter_lowpass(f, s->fs, s->f1, s->n);
    case DSPW_HIGHPASS: return dspw_butter_highpass(f, s->fs, s->f1, s->n);
    case DSPW_BANDPASS: return dspw_butter_bandpass(f, s->fs, s->f1, s->f2, s->n);
    case DSPW_BANDSTOP: return dspw_butter_bandstop(f, s->fs, s->f1, s->f2, s->n);
    }
    return DSPW_E_NULL;
}

static void test_invalid_arguments(void)
{
    dspw_filter f;
    CHECK(dspw_butter_lowpass(NULL, 48000, 1000, 4) == DSPW_E_NULL, "null");
    const double bad_fs[] = { 0.0, -1.0, NAN, INFINITY, -INFINITY };
    for (size_t i = 0; i < sizeof bad_fs / sizeof *bad_fs; ++i)
        CHECK(dspw_butter_lowpass(&f, bad_fs[i], 1.0, 4) == DSPW_E_FS, "fs=%g", bad_fs[i]);
    const double bad_fc[] = { 0.0, -1.0, 24000.0, 30000.0, NAN, INFINITY, -0.0 };
    for (size_t i = 0; i < sizeof bad_fc / sizeof *bad_fc; ++i)
        CHECK(dspw_butter_lowpass(&f, 48000, bad_fc[i], 4) == DSPW_E_FC, "fc=%g", bad_fc[i]);
    const int bad_n[] = { 0, -1, DSPW_MAX_ORDER + 1, 1000 };
    for (size_t i = 0; i < sizeof bad_n / sizeof *bad_n; ++i)
        CHECK(dspw_butter_lowpass(&f, 48000, 1000, bad_n[i]) == DSPW_E_ORDER, "N=%d", bad_n[i]);
    CHECK(dspw_butter_highpass(NULL, 48000, 1000, 4) == DSPW_E_NULL, "HP null");
    for (size_t i = 0; i < sizeof bad_fs / sizeof *bad_fs; ++i)
        CHECK(dspw_butter_highpass(&f, bad_fs[i], 1.0, 4) == DSPW_E_FS, "HP fs=%g", bad_fs[i]);
    for (size_t i = 0; i < sizeof bad_fc / sizeof *bad_fc; ++i)
        CHECK(dspw_butter_highpass(&f, 48000, bad_fc[i], 4) == DSPW_E_FC, "HP fc=%g", bad_fc[i]);
    for (size_t i = 0; i < sizeof bad_n / sizeof *bad_n; ++i)
        CHECK(dspw_butter_highpass(&f, 48000, 1000, bad_n[i]) == DSPW_E_ORDER, "HP N=%d", bad_n[i]);
    /* Band filters: 0 < f1 < f2 < fs/2, prototype order 1..16. */
    const double bad_band[][2] = { { 0.0, 1000.0 }, { -1.0, 1000.0 }, { 1000.0, 1000.0 },
                                   { 2000.0, 1000.0 }, { 1000.0, 24000.0 }, { 1000.0, 30000.0 },
                                   { NAN, 1000.0 }, { 1000.0, NAN }, { 1000.0, INFINITY } };
    const int bad_nb[] = { 0, -1, DSPW_MAX_ORDER / 2 + 1, 1000 };
    for (int t = DSPW_BANDPASS; t <= LAST_TYPE; ++t) {
        const char *T = type_name[t];
        CHECK(design(NULL, &(spec){ (dspw_type)t, 48000, 1000, 2000, 4 }) == DSPW_E_NULL, "%s null", T);
        for (size_t i = 0; i < sizeof bad_fs / sizeof *bad_fs; ++i)
            CHECK(design(&f, &(spec){ (dspw_type)t, bad_fs[i], 0.1, 0.2, 4 }) == DSPW_E_FS,
                  "%s fs=%g", T, bad_fs[i]);
        for (size_t i = 0; i < sizeof bad_band / sizeof *bad_band; ++i)
            CHECK(design(&f, &(spec){ (dspw_type)t, 48000, bad_band[i][0], bad_band[i][1], 4 }) ==
                      DSPW_E_FC,
                  "%s f1=%g f2=%g", T, bad_band[i][0], bad_band[i][1]);
        for (size_t i = 0; i < sizeof bad_nb / sizeof *bad_nb; ++i)
            CHECK(design(&f, &(spec){ (dspw_type)t, 48000, 1000, 2000, bad_nb[i] }) == DSPW_E_ORDER,
                  "%s N=%d", T, bad_nb[i]);
    }
    for (int s = DSPW_OK; s <= DSPW_E_UNSTABLE; ++s)
        CHECK(dspw_status_string((dspw_status)s) != NULL, "status %d", s);
}

#define PI 3.14159265358979323846
#define GAMMA (8.0 * DBL_EPSILON) /* relative error of one stored coefficient (a few roundings) */
#define DB_PER_REL 8.685889638065035 /* 20 / ln 10: dB change per unit relative change of |H| */

static double usage_ideal[8], usage_eval = 0.0; /* max fraction of a bound used, reported */

/* Fails when err > bound; records how much of the bound was used. */
static int within(double err, double bound, double *usage)
{
    *usage = fmax(*usage, err / bound);
    return err <= bound;
}

#define PIL 3.14159265358979323846264338327950288L

/* tan(pi r) with full relative precision as r -> 1/2. */
static ld tan_pi(double r) { return r > 0.25 ? 1.0L / tanl(PIL * (0.5L - r)) : tanl(PIL * r); }

/* The ideal prewarped Butterworth of every type is |H|^2 = 1 / (1 + u^{2N}) with
 * Omega = tan(pi f/fs), w = tan(pi fc/fs) and  LP: u = Omega / w,  HP: u = w / Omega,
 * BP: u = x = (Omega^2 - w1 w2) / ((w2 - w1) Omega),  BS: u = 1/x
 * (docs/math.md, sections 3, 10, 11, 12). Evaluated in long double, independently of the engine,
 * from the same double ratios f/fs and fc/fs the engine sees. */
static ld ideal_u(const spec *s, double fr)
{
    const ld om = tan_pi(fr / s->fs), w1 = tan_pi(s->f1 / s->fs);
    const ld w2 = s->f2 > 0.0 ? tan_pi(s->f2 / s->fs) : 0.0L, w0 = sqrtl(w1 * w2);
    switch (s->type) {
    case DSPW_LOWPASS: return om / w1;
    case DSPW_HIGHPASS: return w1 / om;
    case DSPW_BANDPASS: return (om - w0) * (om + w0) / ((w2 - w1) * om);
    case DSPW_BANDSTOP: return (w2 - w1) * om / ((om - w0) * (om + w0));
    }
    return NAN;
}

/* 20 log10 |H_ideal| (-INFINITY where it underflows). */
static double ideal_db(const spec *s, double fr)
{
    const ld u = fabsl(ideal_u(s, fr));
    if (u == 0.0L)
        return 0.0;
    if (isinf(u))
        return -INFINITY;
    return (double)(-10.0L * log1pl(expl(2.0L * s->n * logl(u))) / logl(10.0L));
}

/* |D(e^{j om})| of a section, evaluated naively (only used inside error bounds). */
static double den_abs(const dspw_biquad *b, double om)
{
    return hypot(1.0 + b->a1 * cos(om) + b->a2 * cos(2.0 * om), b->a1 * sin(om) + b->a2 * sin(2.0 * om));
}

/* First-order bound (dB) of |realised - ideal| at fr: every stored coefficient is off by
 * at most GAMMA relative. g only scales a section; a1, a2 move |D_k| by at most
 * GAMMA (|a1| + |a2|) absolutely (docs/math.md, section 9). Plus the rounding of the
 * cutoff(s) w and the ideal formula (2N log terms). The numerators are exact multiples
 * of g (checked in check_design), so they add nothing beyond GAMMA. Band filters add the
 * rounding of the edges w1, w2 (~4 eps relative each): the ideal's sensitivity to them,
 * N u^{2N-1} / (1 + u^{2N}) |du|, grows like w / (w2 - w1) for narrow bands
 * (docs/math.md, section 11). The band-stop numerator (1, -2 c0, 1) is not an exact
 * multiple of g: its rounding, and the cancellation of its half-angle evaluation near the
 * notch, move |N_k| by < 2 GAMMA (|b0| + |b1| + |b2|) (section 12). */
static double realised_bound_db(const dspw_filter *f, const spec *s, double fr)
{
    const double om = 2.0 * PI * fr / f->fs;
    double rel = 8.0 * f->order * DBL_EPSILON;
    for (int k = 0; k < f->n_sections; ++k) {
        const dspw_biquad *b = &f->sos[k];
        rel += GAMMA + GAMMA * (fabs(b->a1) + fabs(b->a2)) / fmax(den_abs(b, om), DBL_EPSILON);
        if (s->type == DSPW_BANDSTOP) {
            const double nr = b->b0 + b->b1 * cos(om) + b->b2 * cos(2.0 * om);
            const double ni = b->b1 * sin(om) + b->b2 * sin(2.0 * om);
            rel += 2.0 * GAMMA * (fabs(b->b0) + fabs(b->b1) + fabs(b->b2)) /
                   fmax(hypot(nr, ni), DBL_MIN);
        }
    }
    if (s->type >= DSPW_BANDPASS) {
        /* d ln|H| = -N x^{2N-1} / (1 + x^{2N}) dx (BP), N / (x (1 + x^{2N})) dx (BS) */
        const double w1 = (double)tan_pi(s->f1 / s->fs), w2 = (double)tan_pi(s->f2 / s->fs);
        const double omg = (double)tan_pi(fr / s->fs), bw = w2 - w1;
        const double x = fabs((double)(s->type == DSPW_BANDPASS ? ideal_u(s, fr) : 1.0L / ideal_u(s, fr)));
        const double dx = 4.0 * DBL_EPSILON * (2.0 * w1 * w2 / (bw * omg) + x * (w1 + w2) / bw);
        const double lx = log(x), l1 = log1p(exp(2 * s->n * lx));
        if (isfinite(dx) && x > 0.0)
            rel += s->n * dx * exp(s->type == DSPW_BANDPASS ? (2 * s->n - 1) * lx - l1 : -lx - l1);
    }
    return DB_PER_REL * rel + 1e-13; /* + rounding of the dB values themselves */
}

/* Digital band centre f0 = (fs/pi) atan(sqrt(w1 w2)). */
static double band_centre(const spec *s)
{
    return s->fs / PI * atan(sqrt((double)(tan_pi(s->f1 / s->fs) * tan_pi(s->f2 / s->fs))));
}

/* Expected sign of d|H|/df on the segment (fa, fb), or 0 if it is not determined there. */
static int direction(const spec *s, double fa, double fb)
{
    if (s->type >= DSPW_BANDPASS) {
        const double f0 = band_centre(s);
        const int sgn = s->type == DSPW_BANDPASS ? +1 : -1;
        return fb <= f0 ? sgn : fa >= f0 ? -sgn : 0;
    }
    return s->type == DSPW_LOWPASS ? -1 : +1;
}

/* Each pole is a root of its section's denominator: a backward-stable root has
 * residual |p^2 + a1 p + a2| <= c eps (|p|^2 + |a1||p| + |a2|). Poles come out in
 * section order, two per biquad (one for the first-order section). */
static void check_pole_residuals(const dspw_filter *f, const dspw_complex *p, const spec *s)
{
    for (int k = 0, i = 0; k < f->n_sections; ++k) {
        const dspw_biquad *q = &f->sos[k];
        for (int m = 0; m < (q->a2 == 0.0 ? 1 : 2); ++m, ++i) {
            const double re = p[i].re, im = p[i].im, r2 = re * re + im * im;
            const double res = q->a2 == 0.0 ? fabs(re + q->a1)
                                            : hypot(re * re - im * im + q->a1 * re + q->a2,
                                                    2.0 * re * im + q->a1 * im);
            const double scale = r2 + fabs(q->a1) * sqrt(r2) + fabs(q->a2);
            CHECK(res <= 8.0 * DBL_EPSILON * scale, "%s fam %d fs=%g f1=%g N=%d: pole %d residual %.2e",
                  type_name[s->type], (int)s->family, s->fs, s->f1, s->n, i, res);
        }
    }
}

/* Closed-form properties for one design point. */
static void check_design(const spec *s)
{
    dspw_filter f;
    const dspw_status st = design(&f, s);
    const char *T = type_name[s->type];
    CHECK(st == DSPW_OK, "%s fs=%g f1=%g f2=%g N=%d: %s", T, s->fs, s->f1, s->f2, s->n,
          dspw_status_string(st));
    if (st != DSPW_OK)
        return;
    const int order = f.order;
    const int band = s->type >= DSPW_BANDPASS, bs = s->type == DSPW_BANDSTOP;
    CHECK(f.type == s->type && f.proto_order == s->n && order == (band ? 2 : 1) * s->n &&
              f.fc == s->f1 && f.fc2 == (band ? s->f2 : 0.0),
          "%s order/edge fields", T);
    CHECK(f.n_sections == (order + 1) / 2, "sections");
    CHECK(dspw_is_stable(&f), "stable");

    /* Realised magnitude vs the ideal prewarped Butterworth on a grid that includes DC,
     * the edges (-10 log10 2 dB exactly, the point of prewarping) and the band centre. */
    enum { EXTRA = 3 };
    static double fr[NGRID + EXTRA], mag[NGRID + EXTRA], ph[NGRID + EXTRA], bound[NGRID + EXTRA];
    for (int i = 0; i < NGRID; ++i)
        fr[i] = 0.5 * s->fs * i / NGRID;
    fr[NGRID] = s->f1;
    fr[NGRID + 1] = band ? s->f2 : s->f1;
    fr[NGRID + 2] = band ? band_centre(s) : s->f1;
    dspw_freqz(&f, fr, NGRID + EXTRA, mag, ph);
    CHECK(fabs(ideal_db(s, s->f1) + 10.0 * log10(2.0)) < 1e-12, "ideal at f1");
    CHECK(!band || fabs(ideal_db(s, s->f2) + 10.0 * log10(2.0)) < 1e-12, "ideal at f2");
    int bad = -1;
    for (int i = 0; i < NGRID + EXTRA; ++i) {
        bound[i] = realised_bound_db(&f, s, fr[i]);
        const double ideal = ideal_db(s, fr[i]);
        if (ideal < -300.0 || mag[i] <= DSPW_DB_FLOOR)
            continue; /* below the engine's reporting floor */
        if (!within(fabs(mag[i] - ideal), bound[i], &usage_ideal[s->type]) && bad < 0)
            bad = i;
    }
    const int b = bad < 0 ? 0 : bad;
    CHECK(bad < 0, "%s fs=%g f1=%g f2=%g N=%d: |H(%.9g)| = %.12f dB, ideal %.12f, bound %.2e", T,
          s->fs, s->f1, s->f2, s->n, fr[b], mag[b], ideal_db(s, fr[b]), bound[b]);

    /* The Butterworth magnitude is monotonic in u, hence in f on each side of the band
     * centre; the realised filter may deviate from the ideal by the bound at each point. */
    int mono = 1;
    for (int i = 1; i < NGRID; ++i)
        mono &= direction(s, fr[i - 1], fr[i]) * (mag[i] - mag[i - 1]) >= -(bound[i] + bound[i - 1]);
    CHECK(mono, "%s fs=%g f1=%g N=%d: magnitude not monotonic", T, s->fs, s->f1, s->n);

    /* Band-pass: phase 0 at the centre (the prototype's DC), within the same bound (rad). */
    CHECK(s->type != DSPW_BANDPASS || fabs(ph[NGRID + 2]) <= bound[NGRID + 2] / DB_PER_REL,
          "%s f1=%g f2=%g N=%d: phase at f0 = %.3g rad", T, s->f1, s->f2, s->n, ph[NGRID + 2]);

    /* Numerators are exact multiples of g: LP (1, 2, 1), HP (1, -2, 1), BP (1, 0, -1);
     * first order (1, +-1). BS: (1, -2 c0, 1) with c0 = cos om0, b0 == b2 exactly. */
    const double om0 = 2.0 * PI * band_centre(s) / s->fs;
    for (int k = 0; bs && k < f.n_sections; ++k) {
        const dspw_biquad *q = &f.sos[k];
        CHECK(q->b0 > 0.0 && q->b2 == q->b0 && fabs(q->b1 / q->b0 + 2.0 * cos(om0)) <= 16.0 * DBL_EPSILON,
              "%s N=%d section %d numerator (%g, %.17g, %g), c0 %.17g", T, s->n, k, q->b0, q->b1,
              q->b2, cos(om0));
        /* each section has unity gain at DC (keeps the internal states scaled) */
        const double dc = (q->b0 + q->b1 + q->b2) / (1.0 + q->a1 + q->a2);
        const double t = (q->b0 + fabs(q->b1) + q->b2) / fabs(q->b0 + q->b1 + q->b2) +
                         (1.0 + fabs(q->a1) + fabs(q->a2)) / fabs(1.0 + q->a1 + q->a2);
        CHECK(fabs(dc - 1.0) <= 2.0 * GAMMA * t, "%s N=%d section %d: DC gain %.17g", T, s->n, k, dc);
    }
    for (int k = 0; !bs && k < f.n_sections; ++k) {
        const dspw_biquad *q = &f.sos[k];
        const int first = q->a2 == 0.0 && !band;
        const double b1 = band ? 0.0 : (s->type == DSPW_HIGHPASS ? -1.0 : 1.0) * (first ? 1.0 : 2.0);
        const double b2 = first ? 0.0 : band ? -1.0 : 1.0;
        CHECK(q->b0 > 0.0 && q->b1 == b1 * q->b0 && q->b2 == b2 * q->b0,
              "%s N=%d section %d numerator (%g, %g, %g)", T, s->n, k, q->b0, q->b1, q->b2);
    }

    /* All poles strictly inside the unit circle; zeros bit-exactly at z = -1 (LP), +1 (HP),
     * or N at each (BP). */
    dspw_complex p[DSPW_MAX_ORDER], z[DSPW_MAX_ORDER];
    CHECK(dspw_poles(&f, p) == order, "pole count");
    CHECK(dspw_zeros(&f, z) == order, "zero count");
    CHECK(dspw_max_pole_radius(&f) < 1.0, "radius");
    int at_p1 = 0, at_m1 = 0;
    for (int i = 0; i < order; ++i) {
        at_p1 += z[i].re == 1.0 && z[i].im == 0.0;
        at_m1 += z[i].re == -1.0 && z[i].im == 0.0;
    }
    const int want_p1 = s->type == DSPW_LOWPASS || bs ? 0 : s->n, want_m1 = bs ? 0 : order - want_p1;
    CHECK(at_p1 == want_p1 && at_m1 == want_m1, "%s N=%d: %d zeros at +1, %d at -1", T, s->n,
          at_p1, at_m1);
    /* BS: every zero on the unit circle at angle +-om0. cos of the angle is b1/(-2 b0), known
     * to 16 eps (checked above), so the angle to 16 eps / sin om0, plus the root formula's
     * own rounding (a few eps) and om0's (via long double tan_pi, ~1 eps). */
    for (int i = 0; bs && i < order; ++i)
        CHECK(fabs(hypot(z[i].re, z[i].im) - 1.0) <= 4.0 * DBL_EPSILON &&
                  fabs(fabs(atan2(z[i].im, z[i].re)) - om0) <=
                      DBL_EPSILON * (16.0 / sin(om0) + 4.0 * om0 + 4.0),
              "%s N=%d: zero %d = %.17g%+.17gj, om0 %.17g", T, s->n, i, z[i].re, z[i].im, om0);
    check_pole_residuals(&f, p, s);
}

static void test_design_grid(void)
{
    const double ratios[] = { 1e-4, 1e-3, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999 };
    for (int t = DSPW_LOWPASS; t <= DSPW_HIGHPASS; ++t)
        for (int n = 1; n <= DSPW_MAX_ORDER; ++n)
            for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
                check_design(&(spec){ (dspw_type)t, 48000.0, ratios[i] * 48000.0, 0.0, n });
    /* Bands (f1/fs, f2/fs): ordinary, narrow (1 % and 1e-4 relative), wide, near DC,
     * centred on fs/4, and touching Nyquist. */
    const double bands[][2] = { { 0.1, 0.2 },       { 0.01, 0.0101 },  { 0.25 - 1e-5, 0.25 + 1e-5 },
                                { 1e-4, 0.4999 },   { 1e-4, 2e-4 },    { 0.2, 0.3 },
                                { 0.4, 0.49 },      { 0.49, 0.4999 },  { 1e-3, 0.4 },
                                { 0.45, 0.49999 } };
    for (int t = DSPW_BANDPASS; t <= LAST_TYPE; ++t)
        for (int n = 1; n <= DSPW_MAX_ORDER / 2; ++n)
            for (size_t i = 0; i < sizeof bands / sizeof *bands; ++i)
                check_design(&(spec){ (dspw_type)t, 48000.0, bands[i][0] * 48000.0,
                                      bands[i][1] * 48000.0, n });
    /* fs scale invariance: only fc/fs enters the design, and 0.1/1 and 1e8/1e9 round to the
     * same double, so the coefficients must be bit-identical. */
    dspw_filter a, b;
    dspw_butter_lowpass(&a, 1.0, 0.1, 7);
    dspw_butter_lowpass(&b, 1e9, 1e8, 7);
    for (int k = 0; k < a.n_sections; ++k)
        CHECK(memcmp(&a.sos[k], &b.sos[k], sizeof a.sos[k]) == 0, "fs invariance section %d", k);
}

/* Regression (validation.md, issue 1): dspw_freqz against the same coefficients evaluated
 * in long double. Both use the same r = f/fs (a double, the frequency the caller asked
 * for) and the identity of docs/math.md section 5, so the difference is the rounding
 * error of the double algorithm alone. Its forward bound per polynomial is
 * 16 eps T / |P|, with T the magnitude of the terms actually summed; plus 2 eps per
 * log10. The previous cos(om)-based evaluation exceeded this by orders of magnitude. */
static void ld_section(ld c0, ld c1, ld c2, ld s, ld c, int near_pi, ld *re, ld *im, ld *terms)
{
    const ld a = near_pi ? c1 - c0 - c2 : c0 + c1 + c2, m = near_pi ? c * c : s * s;
    const ld t = 2 * (c0 + c2) * m;
    *re = near_pi ? a + t : a - t;
    *im = 2 * (c0 - c2) * s * c;
    /* The engine forms a in two double operations. The first, c0 + c1 (or c1 - c0), is exact
     * when Sterbenz applies (denominators with a1 ~ -+2); otherwise its rounding error,
     * relative to the partial sum, counts too (e.g. a1 ~ 0 in wide band-pass sections). */
    const double c0d = (double)c0, c1d = (double)c1;
    const ld part = near_pi ? c1 - c0 : c0 + c1;
    const double partd = near_pi ? c1d - c0d : c0d + c1d;
    *terms = fabsl(a) + fabsl(t) + fabsl(*im) + ((ld)partd == part ? 0.0L : fabsl(part));
}

/* dspw_freqz at one frequency vs the same coefficients in long double. */
static void eval_vs_long_double(const dspw_filter *fp, double fr, const char *T, double ratio, int order)
{
    const dspw_filter f = *fp;
    const double r = fr / f.fs;
    const ld lr = r;
    const ld s = lr > 0.25L ? cosl(3.14159265358979323846264338327950288L * (0.5L - lr))
                            : sinl(3.14159265358979323846264338327950288L * lr);
    const ld c = lr > 0.25L ? sinl(3.14159265358979323846264338327950288L * (0.5L - lr))
                            : cosl(3.14159265358979323846264338327950288L * lr);
    const int near_pi = c * c < s * s;
    ld log_mag = 0, phase = 0;
    double rel = 0.0, logs = 0.0;
    for (int q = 0; q < f.n_sections; ++q) {
        const dspw_biquad *b = &f.sos[q];
        ld nr, ni, nt, dr, di, dt;
        ld_section(b->b0, b->b1, b->b2, s, c, near_pi, &nr, &ni, &nt);
        ld_section(1, b->a1, b->a2, s, c, near_pi, &dr, &di, &dt);
        log_mag += log10l(hypotl(nr, ni)) - log10l(hypotl(dr, di));
        phase += atan2l(ni, nr) - atan2l(di, dr);
        rel += (double)(16 * nt / hypotl(nr, ni) + 16 * dt / hypotl(dr, di));
        logs += fabs((double)log10l(hypotl(nr, ni))) + fabs((double)log10l(hypotl(dr, di)));
    }
    const ld ref_db = 20 * log_mag;
    if (ref_db < -380 || !isfinite((double)ref_db))
        return;
    double db, ph;
    dspw_freqz(&f, &fr, 1, &db, &ph); /* one point: phase not unwrapped */
    const double bound_db = (DB_PER_REL * rel + 20.0 * 2.0 * logs) * DBL_EPSILON;
    const double bound_ph = (rel + 4.0 * f.n_sections * 3.15) * DBL_EPSILON;
    CHECK(within(fabs(db - (double)ref_db), bound_db, &usage_eval),
          "%s fc/fs=%.10g N=%d f/fs=%.12g: %.15f dB vs long double %.15Lf (bound %.1e)",
          T, ratio, order, r, db, ref_db, bound_db);
    CHECK(within(fabs(ph - (double)phase), bound_ph, &usage_eval),
          "%s fc/fs=%.10g N=%d f/fs=%.12g: phase %.17g vs long double %.17Lg",
          T, ratio, order, r, ph, phase);
}

static void test_evaluator_accuracy(void)
{
#if LDBL_MANT_DIG > DBL_MANT_DIG
    const double ratios[] = { 1e-6, 1e-4, 0.01, 0.1, 0.25, 0.3, 0.49, 0.4999, 0.4999999792 };
    const int orders[] = { 1, 2, 3, 8, 32 };
    for (int t = DSPW_LOWPASS; t <= DSPW_HIGHPASS; ++t)
    for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
        for (size_t j = 0; j < sizeof orders / sizeof *orders; ++j) {
            dspw_filter f;
            const double fs = 48000.0, fc = ratios[i] * fs;
            if (design(&f, &(spec){ (dspw_type)t, fs, fc, 0.0, orders[j] }) != DSPW_OK)
                continue;
            const double probes[] = { 0.0, 0.01 * fc, 0.5 * fc, 0.9 * fc, fc, 1.1 * fc,
                                      fc + 0.5 * (0.5 * fs - fc), 0.5 * fs * (1 - 1e-6),
                                      0.5 * fs * (1 - 1e-9) };
            for (size_t k = 0; k < sizeof probes / sizeof *probes; ++k)
                eval_vs_long_double(&f, probes[k], type_name[t], ratios[i], orders[j]);
        }
    /* Band filters through the same comparison (probes around both edges and the centre). */
    const double bands[][2] = { { 0.1, 0.2 }, { 0.01, 0.0101 }, { 1e-4, 0.4999 }, { 0.49, 0.4999 } };
    for (int t = DSPW_BANDPASS; t <= LAST_TYPE; ++t)
        for (size_t i = 0; i < sizeof bands / sizeof *bands; ++i)
            for (int n = 1; n <= DSPW_MAX_ORDER / 2; n += 5) {
                const spec sp = { (dspw_type)t, 1.0, bands[i][0], bands[i][1], n };
                dspw_filter f;
                if (design(&f, &sp) != DSPW_OK)
                    continue;
                const double f0 = band_centre(&sp);
                const double probes[] = { 1e-9, 0.5 * sp.f1, sp.f1, 0.5 * (sp.f1 + f0), f0,
                                          0.5 * (f0 + sp.f2), sp.f2, 0.5 * (sp.f2 + 0.5),
                                          0.5 * (1 - 1e-9) };
                for (size_t k = 0; k < sizeof probes / sizeof *probes; ++k)
                    eval_vs_long_double(&f, probes[k], type_name[t], bands[i][0], n);
            }
#else
    printf("long double has no extra precision here: evaluator accuracy test skipped\n");
#endif
}

/* Regression (validation.md, issue 2): the stability triangle must be decided exactly
 * on the stored coefficients. a2 = 0.75 + 2^-53 makes 1 + a2 round to 1.75 = |a1|, so
 * the former test |a1| < 1 + a2 called this stable section (poles 1 - 4.4e-16 and
 * 0.75 + ...) unstable. a2 = 0.75 exactly puts a pole on z = 1. */
static void test_stability_boundary(void)
{
    dspw_filter g = { .fs = 1, .fc = 0.1, .order = 2, .n_sections = 1,
                      .sos = { { 1, 0, 0, -1.75, 0.75 + 0x1p-53 } } };
    CHECK(dspw_is_stable(&g), "a1 = -1.75, a2 = 0.75 + 2^-53 is stable");
    g.sos[0].a1 = 1.75; /* mirror image: poles near z = -1 */
    CHECK(dspw_is_stable(&g), "a1 = +1.75, a2 = 0.75 + 2^-53 is stable");
    g.sos[0].a2 = 0.75;
    CHECK(!dspw_is_stable(&g), "a1 = 1.75, a2 = 0.75: pole on z = -1");
    g.sos[0].a1 = -1.75;
    CHECK(!dspw_is_stable(&g), "a1 = -1.75, a2 = 0.75: pole on z = 1");
    g.sos[0].a1 = 0.0;
    g.sos[0].a2 = 1.0;
    CHECK(!dspw_is_stable(&g), "a2 = 1: poles on the unit circle");
}

static int cmp_double(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Phase limits of the analog prototype, which the bilinear map sends to DC and fs/2:
 * LP 0 -> -N pi/2, HP +N pi/2 -> 0, BP +N pi/2 -> -N pi/2, BS 0 -> 0 (each zero at z = +1
 * adds +pi/2 near DC; N is the prototype order).
 * The phase must reach them for every order, with no step of pi/2 or more on a linear +
 * logarithmic grid (it is continuous on (0, fs/2), docs/math.md section 5). */
static void test_phase_limit(void)
{
    enum { M = 4096 };
    static double fr[2 * M], ph[2 * M];
    const double ratios[] = { 1e-3, 0.1, 0.4 };
    for (int t = DSPW_LOWPASS; t <= LAST_TYPE; ++t)
        for (int n = 1; n <= (t < DSPW_BANDPASS ? DSPW_MAX_ORDER : DSPW_MAX_ORDER / 2); ++n)
            for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i) {
                dspw_filter f;
                const double fc = ratios[i];
                /* band: [fc, 1.2 fc] */
                const spec sp = { (dspw_type)t, 1.0, fc, t >= DSPW_BANDPASS ? 1.2 * fc : 0.0, n };
                design(&f, &sp);
                const double top = 0.5 * (1.0 - 1e-9), lo = 1e-9 * fc;
                for (int k = 0; k < M; ++k) {
                    fr[2 * k] = 0.5 * (k + 1) / (M + 1);
                    fr[2 * k + 1] = lo * exp(log(top / lo) * k / (M - 1));
                }
                qsort(fr, 2 * M, sizeof *fr, cmp_double);
                dspw_freqz(&f, fr, 2 * M, NULL, ph);
                /* BS: the N double zeros on the unit circle at f0 make one jump of +N pi there
                 * (each section's real numerator phasor changes sign), as in the analog filter. */
                double max_step = 0.0, notch_step = 0.0;
                const double f0 = t == DSPW_BANDSTOP ? band_centre(&sp) : -1.0;
                for (int k = 1; k < 2 * M; ++k) {
                    if (fr[k - 1] < f0 && f0 <= fr[k])
                        notch_step = ph[k] - ph[k - 1];
                    else
                        max_step = fmax(max_step, fabs(ph[k] - ph[k - 1]));
                }
                CHECK(t != DSPW_BANDSTOP || fabs(notch_step - n * PI) < 0.5 * PI,
                      "BS N=%d fc/fs=%g: step at the notch %g rad", n, fc, notch_step);
                CHECK(max_step < 0.5 * PI, "%s N=%d fc/fs=%g: phase step %g rad", type_name[t], n,
                      fc, max_step);
                /* At f = 1e-9 fc and f = fs/2 (1 - 1e-9) the distance to the limit is O(N 1e-9). */
                const double at0 = t == DSPW_LOWPASS || t == DSPW_BANDSTOP ? 0.0 : n * 0.5 * PI;
                const double atnyq = t == DSPW_HIGHPASS || t == DSPW_BANDSTOP ? 0.0 : -n * 0.5 * PI;
                CHECK(fabs(ph[0] - at0) < 1e-6 * n, "%s N=%d fc/fs=%g: phase near DC %.9f deg",
                      type_name[t], n, fc, ph[0] * 180.0 / PI);
                CHECK(fabs(ph[2 * M - 1] - atnyq) < 1e-6 * n, "%s N=%d fc/fs=%g: phase %.9f deg",
                      type_name[t], n, fc, ph[2 * M - 1] * 180.0 / PI);
            }
}

/* Regression: the phase is the sum of per-section phases, continuous on [0, fs/2] for
 * ANY grid (docs/math.md section 5). The former unwrapping along the array assumed phase
 * steps < pi between neighbours and inserted false 2 pi jumps on coarse grids, e.g. the
 * 2048-point linear grid at fc = 10 Hz, fs = 48 kHz, N = 6 (step 11.7 Hz > fc). */
static void test_phase_any_grid(void)
{
    /* Pure delay H = z^-8 (four sections b = (0, 0, 1), a = 0): phase -8 om exactly, also
     * on a 9-point grid where it moves by more than pi between neighbours. */
    dspw_filter d = { .fs = 1.0, .fc = 0.1, .order = 8, .n_sections = 4 };
    for (int k = 0; k < 4; ++k)
        d.sos[k] = (dspw_biquad){ 0.0, 0.0, 1.0, 0.0, 0.0 };
    double fr[9], ph[9], db[9];
    for (int i = 0; i < 9; ++i)
        fr[i] = 0.5 * i / 9.0;
    dspw_freqz(&d, fr, 9, db, ph);
    for (int i = 0; i < 9; ++i) {
        CHECK(fabs(ph[i] + 8.0 * 2.0 * PI * fr[i]) < 1e-13, "z^-8 at f=%g: phase %.17g", fr[i], ph[i]);
        CHECK(fabs(db[i]) < 1e-13, "z^-8 at f=%g: %g dB", fr[i], db[i]);
    }
    /* Butterworth: every point evaluated alone equals the same point inside a coarse
     * grid, so the result cannot depend on the neighbours. */
    const spec cases[] = { { DSPW_LOWPASS, 48000.0, 10.0, 0, 6 }, { DSPW_LOWPASS, 1.0, 1e-3, 0, 32 },
                           { DSPW_LOWPASS, 1.0, 0.4999, 0, 32 }, { DSPW_HIGHPASS, 48000.0, 10.0, 0, 6 },
                           { DSPW_HIGHPASS, 1.0, 0.4999, 0, 32 }, { DSPW_BANDPASS, 48000.0, 10.0, 12.0, 8 },
                           { DSPW_BANDPASS, 1.0, 0.49, 0.4999, 16 }, { DSPW_BANDSTOP, 48000.0, 10.0, 12.0, 8 },
                           { DSPW_BANDSTOP, 1.0, 0.1, 0.3, 16 } };
    for (size_t c = 0; c < sizeof cases / sizeof *cases; ++c) {
        dspw_filter f;
        design(&f, &cases[c]);
        double g[16], pg[16];
        for (int i = 0; i < 16; ++i)
            g[i] = 0.5 * cases[c].fs * i / 16.0;
        dspw_freqz(&f, g, 16, NULL, pg);
        for (int i = 0; i < 16; ++i) {
            double one;
            dspw_freqz(&f, &g[i], 1, NULL, &one);
            CHECK(pg[i] == one, "%s f1=%g N=%d: phase at %g depends on the grid (%.17g vs %.17g)",
                  type_name[cases[c].type], cases[c].f1, cases[c].n, g[i], pg[i], one);
        }
    }
}

/* sum h = H(1) and s[n] = sum_{m <= n} h[m]; the step settles to H(1) (1 for LP, 0 for HP
 * and BP, 1 for BS). */
static void check_time_domain(const spec *sp, double h1)
{
    enum { N = 8192 };
    static double h[N], s[N];
    dspw_filter f;
    design(&f, sp);
    dspw_impulse_response(&f, h, N);
    dspw_step_response(&f, s, N);
    double sum = 0.0, max_diff = 0.0;
    for (int i = 0; i < N; ++i) {
        sum += h[i];
        max_diff = fmax(max_diff, fabs(sum - s[i]));
    }
    /* 1e-12: below the worst-case accumulation bound n eps = 1.8e-12, ~500x the observed
     * 2e-15; a 1e-12 relative error in one DF2T coefficient is detected. */
    const char *T = type_name[sp->type];
    CHECK(fabs(sum - h1) < 1e-12, "%s: sum h = %.17g (H(1) = %g)", T, sum, h1);
    CHECK(max_diff < 1e-12, "%s: step != cumulative impulse, max diff %g", T, max_diff);
    CHECK(fabs(s[N - 1] - h1) < 1e-12, "%s: step final value %.17g", T, s[N - 1]);
    CHECK(h[0] > 0.0, "%s: h[0] = prod b0 > 0", T);
}

static void test_time_domain(void)
{
    enum { N = 8192 };
    static double x[N], y[N];
    check_time_domain(&(spec){ DSPW_LOWPASS, 48000, 4800, 0, 6 }, 1.0);
    check_time_domain(&(spec){ DSPW_HIGHPASS, 48000, 4800, 0, 6 }, 0.0);
    check_time_domain(&(spec){ DSPW_HIGHPASS, 48000, 4800, 0, 5 }, 0.0);
    check_time_domain(&(spec){ DSPW_BANDPASS, 48000, 2400, 7200, 3 }, 0.0);
    check_time_domain(&(spec){ DSPW_BANDPASS, 48000, 2400, 7200, 4 }, 0.0);
    check_time_domain(&(spec){ DSPW_BANDSTOP, 48000, 2400, 7200, 3 }, 1.0);
    check_time_domain(&(spec){ DSPW_BANDSTOP, 48000, 2400, 7200, 4 }, 1.0);

    /* Block processing and in-place processing equal sample-by-sample. */
    dspw_filter f;
    dspw_butter_lowpass(&f, 48000, 4800, 6);
    for (int i = 0; i < N; ++i)
        x[i] = sin(0.01 * i * i) + (i % 7 == 0);
    dspw_state st;
    dspw_state_reset(&st);
    dspw_process(&f, &st, x, y, 100);
    dspw_process(&f, &st, x + 100, y + 100, N - 100);
    dspw_state_reset(&st);
    dspw_process(&f, &st, x, x, N);
    int same = 1;
    for (int i = 0; i < N; ++i)
        same &= x[i] == y[i];
    CHECK(same, "block / in-place processing differs");
}

/* Extremes must never produce NaN; they either succeed stably or report E_UNSTABLE. */
static void test_extremes(void)
{
    const double fs = 48000.0;
    const double near_nyq[] = { nextafter(0.5 * fs, 0.0), 0.5 * fs * (1.0 - 1e-12),
                                0.5 * fs * (1.0 - 1e-9), 0.5 * fs * (1.0 - 1e-6) };
    const double tiny[] = { fs * 1e-15, fs * 1e-12, fs * 1e-9, DBL_MIN };
    for (int n = 1; n <= DSPW_MAX_ORDER; n += 31 /* 1 and 32 */) {
        for (int pass = 0; pass < 2; ++pass) {
            const double *fcs = pass ? tiny : near_nyq;
            for (int i = 0; i < 4; ++i) {
                for (int t = DSPW_LOWPASS; t <= DSPW_HIGHPASS; ++t) {
                dspw_filter f;
                const dspw_status st = design(&f, &(spec){ (dspw_type)t, fs, fcs[i], 0.0, n });
                CHECK(st == DSPW_OK || st == DSPW_E_UNSTABLE, "%s fc=%.17g N=%d: %s", type_name[t],
                      fcs[i], n, dspw_status_string(st));
                printf("extreme %s fc/fs=%.17g N=%2d: %s", type_name[t], fcs[i] / fs, n,
                       dspw_status_string(st));
                if (st != DSPW_OK) {
                    putchar('\n');
                    continue;
                }
                printf(", max|p| = %.17g\n", dspw_max_pole_radius(&f));
                int finite = 1;
                for (int k = 0; k < f.n_sections; ++k)
                    finite &= isfinite(f.sos[k].b0) && isfinite(f.sos[k].b1) &&
                              isfinite(f.sos[k].a1) && isfinite(f.sos[k].a2);
                CHECK(finite, "fc=%.17g N=%d: non-finite coefficient", fcs[i], n);
                CHECK(dspw_max_pole_radius(&f) < 1.0, "fc=%.17g N=%d: radius", fcs[i], n);
                }
            }
        }
    }
    /* Band filters: very narrow bands, edges touching DC or Nyquist. */
    const double ext_bands[][2] = { { 0.25, nextafter(0.25, 1.0) }, { 0.25, 0.25 + 1e-12 },
                                    { 0.25, 0.25 + 1e-9 }, { 1e-15, 2e-15 }, { 1e-12, 0.49 },
                                    { 0.1, nextafter(0.5, 0.0) }, { DBL_MIN, 0.4 },
                                    { 0.5 - 1e-9, nextafter(0.5, 0.0) } };
    for (int t = DSPW_BANDPASS; t <= LAST_TYPE; ++t)
        for (int n = 1; n <= DSPW_MAX_ORDER / 2; n += 15 /* 1 and 16 */)
            for (size_t i = 0; i < sizeof ext_bands / sizeof *ext_bands; ++i) {
                dspw_filter f;
                const dspw_status st =
                    design(&f, &(spec){ (dspw_type)t, 1.0, ext_bands[i][0], ext_bands[i][1], n });
                CHECK(st == DSPW_OK || st == DSPW_E_UNSTABLE, "%s f1=%.17g f2=%.17g N=%d: %s",
                      type_name[t], ext_bands[i][0], ext_bands[i][1], n, dspw_status_string(st));
                printf("extreme %s f1/fs=%.17g f2/fs=%.17g N=%2d: %s\n", type_name[t],
                       ext_bands[i][0], ext_bands[i][1], n, dspw_status_string(st));
                if (st != DSPW_OK)
                    continue;
                int finite = 1;
                for (int k = 0; k < f.n_sections; ++k)
                    finite &= isfinite(f.sos[k].b0) && isfinite(f.sos[k].b1) &&
                              isfinite(f.sos[k].b2) && isfinite(f.sos[k].a1) && isfinite(f.sos[k].a2);
                CHECK(finite, "%s f1=%.17g N=%d: non-finite coefficient", type_name[t],
                      ext_bands[i][0], n);
                CHECK(dspw_max_pole_radius(&f) < 1.0, "%s f1=%.17g N=%d: radius", type_name[t],
                      ext_bands[i][0], n);
            }
    /* An unstable realisation is reported, not hidden. */
    dspw_filter f;
    CHECK(dspw_butter_lowpass(&f, fs, DBL_MIN, 32) == DSPW_E_UNSTABLE, "DBL_MIN cutoff");
    /* Hand-made section on the unit circle. */
    dspw_filter g = { .fs = 1, .fc = 0.1, .order = 2, .n_sections = 1,
                      .sos = { { 1, 0, 0, 0, 1 } } };
    CHECK(!dspw_is_stable(&g), "pole on unit circle");
    g.sos[0].a2 = NAN;
    CHECK(!dspw_is_stable(&g), "NaN coefficient");
}

/* ---------------------------------------------------------------------------------------
 * Chebyshev type I and II (docs/math.md, section 13).
 *
 * Ideal response, with u the prototype frequency of ideal_u (LP Omega/w, HP w/Omega, BP x,
 * BS 1/x) and e2 = 10^(r/10) - 1:
 *   type I:   |H|^2 = 1 / (1 + e2 T_N(u)^2)          (f1, f2: |H| = -Rp dB, passband edges)
 *   type II:  |H|^2 = 1 / (1 + e2 / T_N(1/u)^2)      (f1, f2: |H| = -Rs dB, stopband edges)
 * in long double from the same doubles the engine sees (f/fs, f1/fs, f2/fs, r).
 * ------------------------------------------------------------------------------------- */
static const char *family_name[] = { "BW", "C1", "C2" };
static double usage_cheb[3][4], usage_zero = 0.0;

/* |T_N(x)|. Inside [-1, 1] as 2^(N-1) prod (x - x_k) over the roots x_k = cos((2k+1) pi / 2N),
 * the middle one exactly 0 for odd N: relative accuracy near the roots, where cos(N acos x)
 * would lose it (x ~ 1e-6 near Nyquist for odd type II gave 1e-13 relative error). */
static ld cheb_t(int n, ld x)
{
    x = fabsl(x);
    if (x > 1.0L)
        return coshl(n * acoshl(x));
    ld t = 1.0L;
    for (int k = 0; k < n; ++k)
        t *= 2.0L * (x - (2 * k + 1 == n ? 0.0L : cosl(PIL * (2 * k + 1) / (2.0L * n))));
    return fabsl(t) / 2.0L;
}

/* ln|H_ideal| with w1, w2 and e2 scaled by sc[0..2] (for the sensitivity term). */
static ld cheb_ln_ideal(const spec *s, double fr, const ld sc[3])
{
    const ld om = tan_pi(fr / s->fs), w1 = tan_pi(s->f1 / s->fs) * sc[0];
    const ld w2 = s->f2 > 0.0 ? tan_pi(s->f2 / s->fs) * sc[1] : 0.0L, p0 = w1 * w2;
    const ld e2 = expm1l((ld)s->r * logl(10.0L) / 10.0L) * sc[2];
    ld u = 0;
    switch (s->type) {
    case DSPW_LOWPASS: u = om / w1; break;
    case DSPW_HIGHPASS: u = w1 / om; break;
    case DSPW_BANDPASS: u = (om * om - p0) / ((w2 - w1) * om); break;
    case DSPW_BANDSTOP: u = (w2 - w1) * om / (om * om - p0); break;
    }
    if (s->family == DSPW_CHEBY1) {
        const ld t = cheb_t(s->n, u);
        return -0.5L * log1pl(e2 * t * t);
    }
    const ld t = cheb_t(s->n, 1.0L / u);
    return -0.5L * log1pl(e2 / (t * t));
}

static double cheb_ideal_db(const spec *s, double fr)
{
    static const ld one[3] = { 1, 1, 1 };
    return (double)(cheb_ln_ideal(s, fr, one) * 20.0L / logl(10.0L));
}

/* Numerator with b0 == b2 and zeros on the unit circle away from +-1. */
static int circle_numerator(const dspw_biquad *b)
{
    return b->b0 == b->b2 && b->b1 != 2.0 * b->b0 && b->b1 != -2.0 * b->b0 && b->a2 != 0.0;
}

/* First-order bound (dB) of |realised - ideal|: the coefficient terms of realised_bound_db
 * (GAMMA per stored coefficient, section 9), the numerator term for zero pairs on the unit
 * circle (section 12), and the rounding of the design parameters w1, w2 (4 eps each) and
 * e2 (expm1 of a rounded argument: eps (8 + 2 a e^a / expm1(a)), which also stands for the
 * roundings of asinh, / N, sinh, cosh) times the ideal's sensitivity to them, taken by a
 * finite difference in long double. */
static double cheb_bound_db(const dspw_filter *f, const spec *s, double fr)
{
    const double om = 2.0 * PI * fr / f->fs;
    double rel = 8.0 * f->order * DBL_EPSILON;
    for (int k = 0; k < f->n_sections; ++k) {
        const dspw_biquad *b = &f->sos[k];
        rel += GAMMA + GAMMA * (fabs(b->a1) + fabs(b->a2)) / fmax(den_abs(b, om), DBL_EPSILON);
        if (circle_numerator(b)) {
            const double nr = b->b0 + b->b1 * cos(om) + b->b2 * cos(2.0 * om);
            const double ni = b->b1 * sin(om) + b->b2 * sin(2.0 * om);
            rel += 2.0 * GAMMA * (fabs(b->b0) + fabs(b->b1) + fabs(b->b2)) / fmax(hypot(nr, ni), DBL_MIN);
        }
    }
    const double a = s->r * log(10.0) / 10.0;
    const double delta[3] = { 4.0 * DBL_EPSILON, 4.0 * DBL_EPSILON,
                              DBL_EPSILON * (8.0 + 2.0 * a * exp(a) / expm1(a)) };
    static const ld one[3] = { 1, 1, 1 };
    const ld h = 1e-7L, l0 = cheb_ln_ideal(s, fr, one);
    for (int i = 0; i < (s->f2 > 0.0 ? 3 : 2); ++i) {
        const int pi = s->f2 > 0.0 ? i : (i == 0 ? 0 : 2);
        ld sc[3] = { 1, 1, 1 };
        sc[pi] += h;
        const double sens = (double)(fabsl(cheb_ln_ideal(s, fr, sc) - l0) / h);
        if (isfinite(sens))
            rel += 2.0 * sens * delta[pi]; /* 2: margin on the finite difference */
    }
    return DB_PER_REL * rel + 1e-13;
}

/* Product of the sections at z = 1 (the value the step response settles to). */
static double dc_gain(const dspw_filter *f)
{
    double g = 1.0;
    for (int k = 0; k < f->n_sections; ++k) {
        const dspw_biquad *b = &f->sos[k];
        g *= (b->b0 + b->b1 + b->b2) / (1.0 + b->a1 + b->a2);
    }
    return g;
}

static int cmp_double(const void *a, const void *b);

/* Expected angles in (0, pi) of the zeros on the unit circle away from +-1, in long double
 * (upper half-plane, one per conjugate pair), and the counts at exactly +1 and -1. */
static int cheb_zero_angles(const spec *s, double *ang, int *at_p1, int *at_m1)
{
    const int n = s->n, band = s->type >= DSPW_BANDPASS;
    const ld w1 = tan_pi(s->f1 / s->fs), w2 = band ? tan_pi(s->f2 / s->fs) : 0.0L;
    const ld bw = w2 - w1, p0 = w1 * w2;
    int m = 0;
    *at_p1 = *at_m1 = 0;
    /* Zeros at infinity of the prototype: all N for type I, one for odd N in type II. */
    const int n_inf = s->family == DSPW_CHEBY1 ? n : n % 2;
    switch (s->type) {
    case DSPW_LOWPASS: *at_m1 = n_inf; break;
    case DSPW_HIGHPASS: *at_p1 = n_inf; break;
    case DSPW_BANDPASS: *at_p1 = *at_m1 = n_inf; break;
    case DSPW_BANDSTOP:
        for (int i = 0; i < n_inf; ++i)
            ang[m++] = (double)(2.0L * atanl(sqrtl(p0)));
        break;
    }
    if (s->family == DSPW_CHEBY2)
        for (int k = 0; k < n / 2; ++k) {
            const ld oz = 1.0L / cosl(PIL * (2 * k + 1) / (2.0L * n));
            switch (s->type) {
            case DSPW_LOWPASS: ang[m++] = (double)(2.0L * atanl(w1 * oz)); break;
            case DSPW_HIGHPASS: ang[m++] = (double)(2.0L * atanl(w1 / oz)); break;
            default: {
                const ld b = s->type == DSPW_BANDPASS ? bw * oz : bw / oz;
                const ld y = 0.5L * (b + sqrtl(b * b + 4.0L * p0));
                ang[m++] = (double)(2.0L * atanl(y));
                ang[m++] = (double)(2.0L * atanl(p0 / y));
            }
            }
        }
    qsort(ang, (size_t)m, sizeof *ang, cmp_double);
    return m;
}

static void check_cheby(const spec *s)
{
    dspw_filter f;
    const dspw_status st = design(&f, s);
    const char *T = type_name[s->type], *F = family_name[s->family];
    const int band = s->type >= DSPW_BANDPASS;
    CHECK(st == DSPW_OK, "%s %s fs=%g f1=%g f2=%g N=%d r=%g: %s", F, T, s->fs, s->f1, s->f2, s->n,
          s->r, dspw_status_string(st));
    if (st != DSPW_OK)
        return;
    CHECK(f.type == s->type && f.family == s->family && f.proto_order == s->n &&
              f.order == (band ? 2 : 1) * s->n && f.n_sections == (f.order + 1) / 2 &&
              f.fc == s->f1 && f.fc2 == (band ? s->f2 : 0.0) && f.ripple_db == s->r,
          "%s %s fields", F, T);

    /* The characteristic frequencies are where the ideal is exactly -r dB. */
    CHECK(fabs(cheb_ideal_db(s, s->f1) + s->r) < 1e-12 * fmax(1.0, s->r), "%s ideal at f1", F);
    CHECK(!band || fabs(cheb_ideal_db(s, s->f2) + s->r) < 1e-12 * fmax(1.0, s->r), "%s ideal at f2", F);

    /* Grid: linear, the edges, the band centre and the passband reference (DC, Nyquist, f0). */
    enum { EXTRA = 4 };
    static double fr[NGRID + EXTRA], mag[NGRID + EXTRA], ph[NGRID + EXTRA];
    for (int i = 0; i < NGRID; ++i)
        fr[i] = 0.5 * s->fs * i / NGRID;
    const double f0 = band ? band_centre(s) : 0.0;
    const double fref = s->type == DSPW_HIGHPASS ? 0.5 * s->fs : s->type == DSPW_BANDPASS ? f0 : 0.0;
    fr[NGRID] = s->f1;
    fr[NGRID + 1] = band ? s->f2 : s->f1;
    fr[NGRID + 2] = band ? f0 : s->f1;
    fr[NGRID + 3] = fref;
    dspw_freqz(&f, fr, NGRID + EXTRA, mag, ph);
    int bad = -1, bad_level = -1;
    double worst = 0.0;
    for (int i = 0; i < NGRID + EXTRA; ++i) {
        const double ideal = cheb_ideal_db(s, fr[i]), b = cheb_bound_db(&f, s, fr[i]);
        if (ideal < -300.0 || mag[i] <= DSPW_DB_FLOOR)
            continue;
        const double use = fabs(mag[i] - ideal) / b;
        if (!within(fabs(mag[i] - ideal), b, &usage_cheb[s->family][s->type]) && use > worst)
            worst = use, bad = i;
        /* Ripple and attenuation: type I stays in [-Rp, 0] dB where |u| <= 1 (passband) and
         * below -Rp beyond; type II stays below -Rs where |u| >= 1 (stopband) and in
         * [-Rs, 0] dB before it. */
        const ld u = fabsl(ideal_u(s, fr[i]));
        const int pass = s->family == DSPW_CHEBY1 ? u <= 1.0L : u < 1.0L;
        const int ok = pass ? mag[i] <= b && mag[i] >= -s->r - b : mag[i] <= -s->r + b;
        if (!ok && bad_level < 0)
            bad_level = i;
    }
    const int k = bad < 0 ? 0 : bad;
    CHECK(bad < 0, "%s %s fs=%g f1=%g f2=%g N=%d r=%g: |H(%.9g)| = %.12f dB, ideal %.12f, %.2fx bound",
          F, T, s->fs, s->f1, s->f2, s->n, s->r, fr[k], mag[k], cheb_ideal_db(s, fr[k]), worst);
    const int l = bad_level < 0 ? 0 : bad_level;
    CHECK(bad_level < 0, "%s %s f1=%g N=%d r=%g: ripple/attenuation violated at %.9g: %.12f dB",
          F, T, s->f1, s->n, s->r, fr[l], mag[l]);

    /* Gain normalisation at the passband reference: type I 0 dB (odd N) or -Rp (even N),
     * type II 0 dB; the phase there is 0 modulo 2 pi (the prototype's DC gain is real > 0). */
    const double gref = s->family == DSPW_CHEBY1 && s->n % 2 == 0 ? -s->r : 0.0;
    const double bref = cheb_bound_db(&f, s, fref);
    CHECK(fabs(mag[NGRID + 3] - gref) <= bref, "%s %s N=%d r=%g: reference gain %.15f dB, expected %g",
          F, T, s->n, s->r, mag[NGRID + 3], gref);
    CHECK(fabs(remainder(ph[NGRID + 3], 2.0 * PI)) <= bref / DB_PER_REL + 1e-15,
          "%s %s N=%d r=%g: reference phase %.3g rad", F, T, s->n, s->r, ph[NGRID + 3]);

    /* Poles inside the unit circle, backward-stable roots. */
    dspw_complex p[DSPW_MAX_ORDER], z[DSPW_MAX_ORDER];
    CHECK(dspw_poles(&f, p) == f.order && dspw_zeros(&f, z) == f.order, "root counts");
    CHECK(dspw_max_pole_radius(&f) < 1.0, "%s %s radius", F, T);
    check_pole_residuals(&f, p, s);

    /* Zeros: the exact ones at +-1 bit-exactly, the rest on the unit circle (within 4 eps:
     * b0 == b2) at the expected angles. c = cos(angle) carries ~8 eps, so the angle
     * ~8 eps / sin; the edges' rounding moves it by < 4 eps. */
    double want[DSPW_MAX_ORDER], got[DSPW_MAX_ORDER];
    int want_p1, want_m1, n_got = 0, at_p1 = 0, at_m1 = 0;
    const int n_want = cheb_zero_angles(s, want, &want_p1, &want_m1);
    for (int i = 0; i < f.order; ++i) {
        if (z[i].im == 0.0 && (z[i].re == 1.0 || z[i].re == -1.0)) {
            at_p1 += z[i].re == 1.0, at_m1 += z[i].re == -1.0;
            continue;
        }
        CHECK(fabs(hypot(z[i].re, z[i].im) - 1.0) <= 4.0 * DBL_EPSILON, "%s %s N=%d: |zero| - 1 = %.2e",
              F, T, s->n, hypot(z[i].re, z[i].im) - 1.0);
        if (z[i].im > 0.0 && n_got < DSPW_MAX_ORDER)
            got[n_got++] = atan2(z[i].im, z[i].re);
    }
    qsort(got, (size_t)n_got, sizeof *got, cmp_double);
    CHECK(at_p1 == want_p1 && at_m1 == want_m1 && n_got == n_want,
          "%s %s N=%d: zeros %d at +1, %d at -1, %d pairs (expected %d, %d, %d)", F, T, s->n, at_p1,
          at_m1, n_got, want_p1, want_m1, n_want);
    for (int i = 0; n_got == n_want && i < n_got; ++i) {
        const double tol = DBL_EPSILON * (16.0 / sin(want[i]) + 8.0);
        CHECK(within(fabs(got[i] - want[i]), tol, &usage_zero), "%s %s f1=%g N=%d: zero angle %.17g, expected %.17g",
              F, T, s->f1, s->n, got[i], want[i]);
    }
}

static void test_cheby_grid(void)
{
    const double ratios[] = { 1e-3, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499 };
    const int orders[] = { 1, 2, 3, 4, 5, 6, 7, 8, 11, 16, 32 };
    const double bands[][2] = { { 0.1, 0.2 }, { 0.01, 0.0101 }, { 0.25 - 1e-5, 0.25 + 1e-5 },
                                { 1e-3, 0.4 }, { 0.2, 0.3 }, { 0.45, 0.499 } };
    const int band_orders[] = { 1, 2, 3, 4, 5, 8, 16 };
    const double rs[2][3] = { { 0.01, 0.5, 3.0 }, { 20.0, 40.0, 80.0 } };
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam)
        for (int j = 0; j < 3; ++j) {
            const double r = rs[fam - DSPW_CHEBY1][j];
            for (int t = DSPW_LOWPASS; t <= DSPW_HIGHPASS; ++t)
                for (size_t a = 0; a < sizeof orders / sizeof *orders; ++a)
                    for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
                        check_cheby(&(spec){ (dspw_type)t, 48000.0, ratios[i] * 48000.0, 0.0, orders[a],
                                             (dspw_family)fam, r });
            for (int t = DSPW_BANDPASS; t <= DSPW_BANDSTOP; ++t)
                for (size_t a = 0; a < sizeof band_orders / sizeof *band_orders; ++a)
                    for (size_t i = 0; i < sizeof bands / sizeof *bands; ++i)
                        check_cheby(&(spec){ (dspw_type)t, 48000.0, bands[i][0] * 48000.0,
                                             bands[i][1] * 48000.0, band_orders[a], (dspw_family)fam, r });
        }
}

static void test_cheby_misc(void)
{
    dspw_filter f;
    /* Invalid arguments. */
    const double bad_r[] = { 0.0, -0.0, -1.0, NAN, INFINITY, -INFINITY };
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam) {
        dspw_status (*fn)(dspw_filter *, dspw_type, double, double, double, int, double) =
            fam == DSPW_CHEBY1 ? dspw_cheby1 : dspw_cheby2;
        const char *F = family_name[fam];
        CHECK(fn(NULL, DSPW_LOWPASS, 48000, 1000, 0, 4, 1) == DSPW_E_NULL, "%s null", F);
        CHECK(fn(&f, (dspw_type)4, 48000, 1000, 2000, 4, 1) == DSPW_E_TYPE, "%s type 4", F);
        CHECK(fn(&f, (dspw_type)-1, 48000, 1000, 2000, 4, 1) == DSPW_E_TYPE, "%s type -1", F);
        for (size_t i = 0; i < sizeof bad_r / sizeof *bad_r; ++i)
            CHECK(fn(&f, DSPW_LOWPASS, 48000, 1000, 0, 4, bad_r[i]) == DSPW_E_RIPPLE, "%s r=%g", F, bad_r[i]);
        CHECK(fn(&f, DSPW_LOWPASS, 0.0, 1000, 0, 4, 1) == DSPW_E_FS, "%s fs", F);
        CHECK(fn(&f, DSPW_HIGHPASS, 48000, 24000, 0, 4, 1) == DSPW_E_FC, "%s fc = fs/2", F);
        CHECK(fn(&f, DSPW_LOWPASS, 48000, 1000, NAN, 4, 1) == DSPW_OK, "%s LP ignores f2", F);
        CHECK(fn(&f, DSPW_BANDPASS, 48000, 2000, 1000, 4, 1) == DSPW_E_FC, "%s f1 > f2", F);
        CHECK(fn(&f, DSPW_BANDSTOP, 48000, 1000, 24000, 4, 1) == DSPW_E_FC, "%s f2 = fs/2", F);
        CHECK(fn(&f, DSPW_LOWPASS, 48000, 1000, 0, 33, 1) == DSPW_E_ORDER, "%s N=33", F);
        CHECK(fn(&f, DSPW_BANDPASS, 48000, 1000, 2000, 17, 1) == DSPW_E_ORDER, "%s band N=17", F);
        CHECK(fn(&f, DSPW_LOWPASS, 48000, 1000, 0, 0, 1) == DSPW_E_ORDER, "%s N=0", F);
    }
    for (int st = DSPW_OK; st <= DSPW_E_TYPE; ++st)
        CHECK(dspw_status_string((dspw_status)st) != NULL, "status %d", st);

    /* Time domain: sum h = s[inf] = H(1) for both families, odd and even N, all types. */
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam)
        for (int t = DSPW_LOWPASS; t <= DSPW_BANDSTOP; ++t)
            for (int n = 3; n <= 4; ++n) {
                const spec sp = { (dspw_type)t, 48000, 2400, 7200, n, (dspw_family)fam, fam == DSPW_CHEBY1 ? 1.0 : 40.0 };
                design(&f, &sp);
                check_time_domain(&sp, dc_gain(&f));
            }

#if LDBL_MANT_DIG > DBL_MANT_DIG
    /* The evaluator on Chebyshev sections (high-Q poles, zeros on the circle). */
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam)
        for (int t = DSPW_LOWPASS; t <= DSPW_BANDSTOP; ++t)
            for (int n = 1; n <= 16; n += 5) {
                const spec sp = { (dspw_type)t, 1.0, 0.1, 0.13, n, (dspw_family)fam, fam == DSPW_CHEBY1 ? 3.0 : 60.0 };
                if (design(&f, &sp) != DSPW_OK)
                    continue;
                for (int k = 1; k < 64; ++k)
                    eval_vs_long_double(&f, 0.5 * k / 64.0, family_name[fam], 0.1, n);
                eval_vs_long_double(&f, 0.1, family_name[fam], 0.1, n);
                eval_vs_long_double(&f, 0.13, family_name[fam], 0.1, n);
            }
#endif

    /* Extremes: OK with finite coefficients and max|p| < 1, or E_UNSTABLE; never NaN. */
    const double edges[][2] = { { 0.5 - 1e-9, 0.0 }, { nextafter(0.5, 0.0), 0.0 }, { 1e-12, 0.0 },
                                { 0.25, nextafter(0.25, 1.0) }, { 0.25, 0.25 + 1e-9 }, { 1e-12, 0.49 },
                                { 0.1, nextafter(0.5, 0.0) } };
    const double rr[2][4] = { { 1e-12, 1e-3, 20.0, 200.0 }, { 1e-3, 1.0, 150.0, 300.0 } };
    int n_ok = 0, n_unstable = 0;
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam)
        for (int t = DSPW_LOWPASS; t <= DSPW_BANDSTOP; ++t)
            for (size_t e = 0; e < sizeof edges / sizeof *edges; ++e)
                for (int j = 0; j < 4; ++j)
                    for (int n = 1; n <= 16; n += 15) {
                        const int band = t >= DSPW_BANDPASS;
                        if (band != (edges[e][1] > 0.0))
                            continue;
                        const spec sp = { (dspw_type)t, 1.0, edges[e][0], edges[e][1], n, (dspw_family)fam,
                                          rr[fam - DSPW_CHEBY1][j] };
                        const dspw_status st = design(&f, &sp);
                        CHECK(st == DSPW_OK || st == DSPW_E_UNSTABLE, "%s %s f1=%.17g N=%d r=%g: %s",
                              family_name[fam], type_name[t], sp.f1, n, sp.r, dspw_status_string(st));
                        if (st != DSPW_OK) {
                            n_unstable += st == DSPW_E_UNSTABLE;
                            continue;
                        }
                        ++n_ok;
                        int finite = 1;
                        for (int k = 0; k < f.n_sections; ++k)
                            finite &= isfinite(f.sos[k].b0) && isfinite(f.sos[k].b1) && isfinite(f.sos[k].b2) &&
                                      isfinite(f.sos[k].a1) && isfinite(f.sos[k].a2);
                        CHECK(finite && dspw_max_pole_radius(&f) < 1.0, "%s %s f1=%.17g N=%d r=%g: not finite/stable",
                              family_name[fam], type_name[t], sp.f1, n, sp.r);
                    }
    printf("chebyshev extremes: %d ok, %d unstable\n", n_ok, n_unstable);
}

int main(void)
{
    test_invalid_arguments();
    test_design_grid();
    test_time_domain();
    test_extremes();
    test_evaluator_accuracy();
    test_stability_boundary();
    test_phase_limit();
    test_phase_any_grid();
    test_cheby_misc();
    test_cheby_grid();
    printf("max fraction of bound used: realised vs ideal");
    for (int t = DSPW_LOWPASS; t <= LAST_TYPE; ++t)
        printf(" %s %.3g", type_name[t], usage_ideal[t]);
    printf(", evaluator vs long double %.3g\n", usage_eval);
    printf("chebyshev realised vs ideal:");
    for (int fam = DSPW_CHEBY1; fam <= DSPW_CHEBY2; ++fam)
        for (int t = DSPW_LOWPASS; t <= LAST_TYPE; ++t)
            printf(" %s-%s %.3g", family_name[fam], type_name[t], usage_cheb[fam][t]);
    printf(", zero angles %.3g\n", usage_zero);
    printf("%d failure(s)\n", failures);
    return failures != 0;
}

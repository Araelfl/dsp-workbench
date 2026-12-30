/* SPDX-License-Identifier: GPL-3.0-or-later
 * Unit tests of the engine against closed-form properties of the Butterworth
 * low-pass (no external reference needed). Exit code = number of failures.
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
    for (int s = DSPW_OK; s <= DSPW_E_UNSTABLE; ++s)
        CHECK(dspw_status_string((dspw_status)s) != NULL, "status %d", s);
}

#define PI 3.14159265358979323846
#define GAMMA (8.0 * DBL_EPSILON) /* relative error of one stored coefficient (a few roundings) */
#define DB_PER_REL 8.685889638065035 /* 20 / ln 10: dB change per unit relative change of |H| */

static double usage_ideal = 0.0, usage_eval = 0.0; /* max fraction of a bound used, reported */

/* Fails when err > bound; records how much of the bound was used. */
static int within(double err, double bound, double *usage)
{
    *usage = fmax(*usage, err / bound);
    return err <= bound;
}

/* tan(pi r) with full relative precision as r -> 1/2. */
static double tan_pi(double r) { return r > 0.25 ? 1.0 / tan(PI * (0.5 - r)) : tan(PI * r); }

/* Ideal prewarped Butterworth, |H|^2 = 1 / (1 + (tan(pi f/fs) / w)^{2N}), in dB,
 * with w = tan(pi fc/fs). Returns -INFINITY below double range. */
static double ideal_db(double fs, double fc, int order, double fr)
{
    const double w = tan_pi(fc / fs);
    const double x = exp(2.0 * order * log(tan_pi(fr / fs) / w));
    return fr == 0.0 ? 0.0 : -10.0 * log1p(x) / log(10.0);
}

/* First-order bound (dB) of |realised - ideal| at fr: every stored coefficient is off by
 * at most GAMMA relative. g only scales a section; a1, a2 move |D_k| by at most
 * GAMMA (|a1| + |a2|) absolutely (docs/math.md, section 9). Plus the rounding of the
 * ideal formula itself (2N log terms). */
static double realised_bound_db(const dspw_filter *f, double fr)
{
    const double om = 2.0 * PI * fr / f->fs;
    double rel = 8.0 * f->order * DBL_EPSILON;
    for (int k = 0; k < f->n_sections; ++k) {
        const dspw_biquad *b = &f->sos[k];
        const double d = hypot(1.0 + b->a1 * cos(om) + b->a2 * cos(2.0 * om),
                               b->a1 * sin(om) + b->a2 * sin(2.0 * om));
        rel += GAMMA + GAMMA * (fabs(b->a1) + fabs(b->a2)) / fmax(d, DBL_EPSILON);
    }
    return DB_PER_REL * rel + 1e-13; /* + rounding of the dB values themselves */
}

/* Closed-form properties for one design point. */
static void check_design(double fs, double fc, int order)
{
    dspw_filter f;
    const dspw_status st = dspw_butter_lowpass(&f, fs, fc, order);
    CHECK(st == DSPW_OK, "fs=%g fc=%g N=%d: %s", fs, fc, order, dspw_status_string(st));
    if (st != DSPW_OK)
        return;
    CHECK(f.n_sections == (order + 1) / 2, "sections");
    CHECK(dspw_is_stable(&f), "stable");

    /* Realised magnitude vs the ideal prewarped Butterworth on a grid that includes
     * DC (0 dB) and fc (-10 log10 2 dB exactly, the point of prewarping). */
    static double fr[NGRID + 1], mag[NGRID + 1], bound[NGRID + 1];
    for (int i = 0; i < NGRID; ++i)
        fr[i] = 0.5 * fs * i / NGRID;
    fr[NGRID] = fc;
    dspw_freqz(&f, fr, NGRID + 1, mag, NULL);
    CHECK(fabs(ideal_db(fs, fc, order, fc) + 10.0 * log10(2.0)) < 1e-12, "ideal at fc");
    int bad = -1;
    for (int i = 0; i <= NGRID; ++i) {
        bound[i] = realised_bound_db(&f, fr[i]);
        const double ideal = ideal_db(fs, fc, order, fr[i]);
        if (ideal < -300.0 || mag[i] <= DSPW_DB_FLOOR)
            continue; /* below the engine's reporting floor */
        if (!within(fabs(mag[i] - ideal), bound[i], &usage_ideal) && bad < 0)
            bad = i;
    }
    CHECK(bad < 0, "fs=%g fc=%g N=%d: |H(%.9g)| = %.12f dB, ideal %.12f, bound %.2e", fs, fc,
          order, fr[bad < 0 ? 0 : bad], mag[bad < 0 ? 0 : bad],
          ideal_db(fs, fc, order, fr[bad < 0 ? 0 : bad]), bound[bad < 0 ? 0 : bad]);

    /* Butterworth magnitude is monotonically non-increasing on [0, fs/2); the realised
     * filter may deviate from the ideal by the bound at each of the two points. */
    int mono = 1;
    for (int i = 1; i < NGRID; ++i)
        mono &= mag[i] <= mag[i - 1] + bound[i] + bound[i - 1];
    CHECK(mono, "fs=%g fc=%g N=%d: magnitude not monotonic", fs, fc, order);

    /* N poles strictly inside the unit circle, N zeros at z = -1. */
    dspw_complex p[DSPW_MAX_ORDER], z[DSPW_MAX_ORDER];
    CHECK(dspw_poles(&f, p) == order, "pole count");
    CHECK(dspw_zeros(&f, z) == order, "zero count");
    CHECK(dspw_max_pole_radius(&f) < 1.0, "radius");
    for (int i = 0; i < order; ++i)
        CHECK(z[i].re == -1.0 && z[i].im == 0.0, "zero %d = %g%+gj", i, z[i].re, z[i].im);
    /* Each pole is a root of its section's denominator: a backward-stable root has
     * residual |p^2 + a1 p + a2| <= c eps (|p|^2 + |a1||p| + |a2|). Poles come out in
     * section order, two per biquad (one for the first-order section). */
    for (int k = 0, i = 0; k < f.n_sections; ++k) {
        const dspw_biquad *b = &f.sos[k];
        for (int m = 0; m < (b->a2 == 0.0 ? 1 : 2); ++m, ++i) {
            const double re = p[i].re, im = p[i].im, r2 = re * re + im * im;
            const double res = b->a2 == 0.0 ? fabs(re + b->a1)
                                            : hypot(re * re - im * im + b->a1 * re + b->a2,
                                                    2.0 * re * im + b->a1 * im);
            const double scale = r2 + fabs(b->a1) * sqrt(r2) + fabs(b->a2);
            CHECK(res <= 8.0 * DBL_EPSILON * scale, "fs=%g fc=%g N=%d: pole %d residual %.2e", fs,
                  fc, order, i, res);
        }
    }
}

static void test_design_grid(void)
{
    const double ratios[] = { 1e-4, 1e-3, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999 };
    for (int n = 1; n <= DSPW_MAX_ORDER; ++n)
        for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
            check_design(48000.0, ratios[i] * 48000.0, n);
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
typedef long double ld;
static void ld_section(ld c0, ld c1, ld c2, ld s, ld c, int near_pi, ld *re, ld *im, ld *terms)
{
    const ld a = near_pi ? c1 - c0 - c2 : c0 + c1 + c2, m = near_pi ? c * c : s * s;
    const ld t = 2 * (c0 + c2) * m;
    *re = near_pi ? a + t : a - t;
    *im = 2 * (c0 - c2) * s * c;
    *terms = fabsl(a) + fabsl(t) + fabsl(*im);
}

static void test_evaluator_accuracy(void)
{
#if LDBL_MANT_DIG > DBL_MANT_DIG
    const double ratios[] = { 1e-6, 1e-4, 0.01, 0.1, 0.25, 0.3, 0.49, 0.4999, 0.4999999792 };
    const int orders[] = { 1, 2, 3, 8, 32 };
    for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
        for (size_t j = 0; j < sizeof orders / sizeof *orders; ++j) {
            dspw_filter f;
            const double fs = 48000.0, fc = ratios[i] * fs;
            if (dspw_butter_lowpass(&f, fs, fc, orders[j]) != DSPW_OK)
                continue;
            const double probes[] = { 0.0, 0.01 * fc, 0.5 * fc, 0.9 * fc, fc, 1.1 * fc,
                                      fc + 0.5 * (0.5 * fs - fc), 0.5 * fs * (1 - 1e-6),
                                      0.5 * fs * (1 - 1e-9) };
            for (size_t k = 0; k < sizeof probes / sizeof *probes; ++k) {
                const double r = probes[k] / fs;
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
                    continue;
                double db, ph;
                dspw_freqz(&f, &probes[k], 1, &db, &ph); /* one point: phase not unwrapped */
                const double bound_db = (DB_PER_REL * rel + 20.0 * 2.0 * logs) * DBL_EPSILON;
                const double bound_ph = (rel + 4.0 * f.n_sections * 3.15) * DBL_EPSILON;
                CHECK(within(fabs(db - (double)ref_db), bound_db, &usage_eval),
                      "fc/fs=%.10g N=%d f/fs=%.12g: %.15f dB vs long double %.15Lf (bound %.1e)",
                      ratios[i], orders[j], r, db, ref_db, bound_db);
                CHECK(within(fabs(ph - (double)phase), bound_ph, &usage_eval),
                      "fc/fs=%.10g N=%d f/fs=%.12g: phase %.17g vs long double %.17Lg", ratios[i],
                      orders[j], r, ph, phase);
            }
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

/* The analog phase tends to -N pi/2 as Omega -> infinity, which the bilinear map sends
 * to fs/2: the unwrapped phase must approach -N x 90 deg for every order. Also guards
 * the unwrapping hypothesis (docs/math.md section 5) on a linear + logarithmic grid. */
static void test_phase_limit(void)
{
    enum { M = 4096 };
    static double fr[2 * M], ph[2 * M];
    const double ratios[] = { 1e-3, 0.1, 0.4 };
    for (int n = 1; n <= DSPW_MAX_ORDER; ++n)
        for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i) {
            dspw_filter f;
            const double fc = ratios[i];
            dspw_butter_lowpass(&f, 1.0, fc, n);
            const double top = 0.5 * (1.0 - 1e-9), lo = 1e-3 * fc;
            for (int k = 0; k < M; ++k) {
                fr[2 * k] = 0.5 * k / M;
                fr[2 * k + 1] = lo * exp(log(top / lo) * k / (M - 1));
            }
            qsort(fr, 2 * M, sizeof *fr, cmp_double);
            dspw_freqz(&f, fr, 2 * M, NULL, ph);
            double max_step = 0.0;
            for (int k = 1; k < 2 * M; ++k)
                max_step = fmax(max_step, fabs(ph[k] - ph[k - 1]));
            CHECK(max_step < 0.5 * PI, "N=%d fc/fs=%g: phase step %g rad, unwrapping unsafe", n,
                  fc, max_step);
            /* At f = fs/2 (1 - d) the phase is -N pi/2 + O(N d); d = 1e-9 here. */
            CHECK(fabs(ph[2 * M - 1] + n * 0.5 * PI) < 1e-6 * n, "N=%d fc/fs=%g: phase %.9f deg", n,
                  fc, ph[2 * M - 1] * 180.0 / PI);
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
    const double cases[][3] = { { 48000.0, 10.0, 6 }, { 1.0, 1e-3, 32 }, { 1.0, 0.4999, 32 } };
    for (size_t c = 0; c < sizeof cases / sizeof *cases; ++c) {
        dspw_filter f;
        dspw_butter_lowpass(&f, cases[c][0], cases[c][1], (int)cases[c][2]);
        double g[16], pg[16];
        for (int i = 0; i < 16; ++i)
            g[i] = 0.5 * cases[c][0] * i / 16.0;
        dspw_freqz(&f, g, 16, NULL, pg);
        for (int i = 0; i < 16; ++i) {
            double one;
            dspw_freqz(&f, &g[i], 1, NULL, &one);
            CHECK(pg[i] == one, "fc=%g N=%g: phase at %g depends on the grid (%.17g vs %.17g)",
                  cases[c][1], cases[c][2], g[i], pg[i], one);
        }
    }
}

static void test_time_domain(void)
{
    enum { N = 8192 };
    static double h[N], s[N], x[N], y[N];
    dspw_filter f;
    dspw_butter_lowpass(&f, 48000, 4800, 6);
    dspw_impulse_response(&f, h, N);
    dspw_step_response(&f, s, N);

    double sum = 0.0, max_diff = 0.0;
    for (int i = 0; i < N; ++i) {
        sum += h[i];
        max_diff = fmax(max_diff, fabs(sum - s[i]));
    }
    /* 1e-12: below the worst-case accumulation bound n eps = 1.8e-12, ~500x the observed
     * 2e-15; a 1e-12 relative error in one DF2T coefficient is detected. */
    CHECK(fabs(sum - 1.0) < 1e-12, "sum h = %.17g (H(1) = 1)", sum);
    CHECK(max_diff < 1e-12, "step != cumulative impulse, max diff %g", max_diff);
    CHECK(fabs(s[N - 1] - 1.0) < 1e-12, "step final value %.17g", s[N - 1]);
    CHECK(h[0] > 0.0, "h[0] = prod b0 > 0");

    /* Block processing and in-place processing equal sample-by-sample. */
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
                dspw_filter f;
                const dspw_status st = dspw_butter_lowpass(&f, fs, fcs[i], n);
                CHECK(st == DSPW_OK || st == DSPW_E_UNSTABLE, "fc=%.17g N=%d: %s", fcs[i], n,
                      dspw_status_string(st));
                printf("extreme fc/fs=%.17g N=%2d: %s", fcs[i] / fs, n, dspw_status_string(st));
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
    printf("max fraction of bound used: realised vs ideal %.3g, evaluator vs long double %.3g\n",
           usage_ideal, usage_eval);
    printf("%d failure(s)\n", failures);
    return failures != 0;
}

/* SPDX-License-Identifier: GPL-3.0-or-later
 * Unit tests of the engine against closed-form properties of the Butterworth
 * low-pass (no external reference needed). Exit code = number of failures.
 */
#include "dspw/dspw.h"

#include <float.h>
#include <math.h>
#include <stdio.h>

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

    /* DC gain 0 dB and exactly -10 log10(2) dB at fc (consequence of prewarping). */
    const double probe[2] = { 0.0, fc };
    double db[2];
    dspw_freqz(&f, probe, 2, db, NULL);
    /* Each section's 1 + a1 + a2 ~ w^2 (near Nyquist 1 - a1 + a2 ~ 1/w^2) carries an
     * absolute rounding error of a few eps (docs/math.md, section 9), so the attainable
     * dB accuracy of the realised filter degrades as 1/min(w, 1/w)^2. */
    const double w = tan(3.14159265358979323846 * fc / fs), wm = fmin(w, 1.0 / w);
    const double tol = 1e-9 + 8.69 * f.n_sections * 4.0 * DBL_EPSILON / (wm * wm);
    CHECK(fabs(db[0]) < tol, "fs=%g fc=%g N=%d: DC %.3e dB (tol %.1e)", fs, fc, order, db[0], tol);
    CHECK(fabs(db[1] + 10.0 * log10(2.0)) < tol + 1e-9, "fs=%g fc=%g N=%d: |H(fc)| %.12f dB",
          fs, fc, order, db[1]);

    /* Butterworth magnitude is monotonically non-increasing on [0, fs/2). */
    static double fr[NGRID], mag[NGRID];
    for (int i = 0; i < NGRID; ++i)
        fr[i] = 0.5 * fs * i / NGRID;
    dspw_freqz(&f, fr, NGRID, mag, NULL);
    int mono = 1;
    for (int i = 1; i < NGRID; ++i)
        mono &= mag[i] <= mag[i - 1] + tol; /* realised ripple bounded by the same conditioning */
    CHECK(mono, "fs=%g fc=%g N=%d: magnitude not monotonic", fs, fc, order);

    /* N poles strictly inside the unit circle, N zeros at z = -1. */
    dspw_complex p[DSPW_MAX_ORDER], z[DSPW_MAX_ORDER];
    CHECK(dspw_poles(&f, p) == order, "pole count");
    CHECK(dspw_zeros(&f, z) == order, "zero count");
    CHECK(dspw_max_pole_radius(&f) < 1.0, "radius");
    for (int i = 0; i < order; ++i)
        CHECK(z[i].re == -1.0 && z[i].im == 0.0, "zero %d = %g%+gj", i, z[i].re, z[i].im);
}

static void test_design_grid(void)
{
    const double ratios[] = { 1e-4, 1e-3, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999 };
    for (int n = 1; n <= DSPW_MAX_ORDER; ++n)
        for (size_t i = 0; i < sizeof ratios / sizeof *ratios; ++i)
            check_design(48000.0, ratios[i] * 48000.0, n);
    /* fs scale invariance: same normalised design for any fs. */
    dspw_filter a, b;
    dspw_butter_lowpass(&a, 1.0, 0.1, 7);
    dspw_butter_lowpass(&b, 1e9, 1e8, 7);
    for (int k = 0; k < a.n_sections; ++k)
        CHECK(fabs(a.sos[k].a1 - b.sos[k].a1) < 1e-14 && fabs(a.sos[k].a2 - b.sos[k].a2) < 1e-14,
              "fs invariance section %d", k);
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
    printf("%d failure(s)\n", failures);
    return failures != 0;
}

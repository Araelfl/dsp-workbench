/* SPDX-License-Identifier: GPL-3.0-or-later
 * Analysis of a realised SOS cascade: frequency response, roots, stability.
 * Derivation in docs/math.md, sections 5-7.
 */
#include "dspw/dspw.h"

#include <math.h>

#define DSPW_PI 3.14159265358979323846

/* e^{j om} P(e^{j om}) for P(z) = c0 + c1 z^-1 + c2 z^-2, with s = sin(om/2), c = cos(om/2).
 * Real part (c0 + c2) cos om + c1, written around om = 0 or om = pi so that the
 * coefficient sum c0 +- c1 + c2 is formed exactly (docs/math.md, section 5). */
static void section_eval(double c0, double c1, double c2, double s, double c, int near_pi,
                         double *re, double *im)
{
    *re = near_pi ? (c1 - c0 - c2) + 2.0 * (c0 + c2) * c * c
                  : (c0 + c1 + c2) - 2.0 * (c0 + c2) * s * s;
    *im = 2.0 * (c0 - c2) * s * c;
}

void dspw_freqz(const dspw_filter *f, const double *freq_hz, size_t n,
                double *mag_db, double *phase_rad)
{
    if (!f || !freq_hz)
        return;
    for (size_t i = 0; i < n; ++i) {
        /* Half angle om/2 = pi r. Above r = 1/4 use the complement pi (1/2 - r), exact
         * by Sterbenz, so cos(om/2) keeps full relative precision near Nyquist. */
        const double r = freq_hz[i] / f->fs;
        double s, c;
        if (r > 0.25 && r <= 0.5) {
            s = cos(DSPW_PI * (0.5 - r));
            c = sin(DSPW_PI * (0.5 - r));
        } else {
            s = sin(DSPW_PI * r);
            c = cos(DSPW_PI * r);
        }
        const int near_pi = c * c < s * s;
        double log_mag = 0.0; /* sum of log10 |H_k|, avoids under/overflow of the product */
        /* The common factor e^{-j om} cancels in every N_k / D_k. Each remaining phasor has
         * Im = (c0 - c2) sin om, of constant sign for 0 < om < pi, so no atan2 below crosses
         * its branch cut and the sum is the continuous phase on [0, fs/2] for any grid. */
        double phase = 0.0;
        int zero = 0;
        for (int k = 0; k < f->n_sections; ++k) {
            const dspw_biquad *b = &f->sos[k];
            double nr, ni, dr, di;
            section_eval(b->b0, b->b1, b->b2, s, c, near_pi, &nr, &ni);
            section_eval(1.0, b->a1, b->a2, s, c, near_pi, &dr, &di);
            const double num = hypot(nr, ni);
            if (num == 0.0)
                zero = 1;
            else
                log_mag += log10(num) - log10(hypot(dr, di));
            phase += atan2(ni, nr) - atan2(di, dr);
        }
        if (mag_db) {
            const double db = 20.0 * log_mag;
            mag_db[i] = (zero || db < DSPW_DB_FLOOR) ? DSPW_DB_FLOOR : db;
        }
        if (phase_rad)
            phase_rad[i] = phase;
    }
}

/* Roots of c0 x^2 + c1 x + c2 (c0 != 0), numerically stable form. */
static void quad_roots(double c0, double c1, double c2, dspw_complex *r)
{
    const double disc = c1 * c1 - 4.0 * c0 * c2;
    if (disc < 0.0) {
        const double re = -c1 / (2.0 * c0), im = sqrt(-disc) / (2.0 * fabs(c0));
        r[0] = (dspw_complex){ re, im };
        r[1] = (dspw_complex){ re, -im };
    } else {
        const double q = -0.5 * (c1 + copysign(sqrt(disc), c1));
        if (q == 0.0) { /* c1 = c2 = 0 */
            r[0] = r[1] = (dspw_complex){ 0.0, 0.0 };
        } else {
            r[0] = (dspw_complex){ q / c0, 0.0 };
            r[1] = (dspw_complex){ c2 / q, 0.0 };
        }
    }
}

/* Multiply by z^2:  c0 + c1 z^-1 + c2 z^-2  ->  c0 z^2 + c1 z + c2. */
static int section_roots(double c0, double c1, double c2, dspw_complex *out)
{
    if (c2 == 0.0) { /* first order: c0 z + c1 */
        if (c0 == 0.0)
            return 0;
        out[0] = (dspw_complex){ -c1 / c0, 0.0 };
        return 1;
    }
    if (c0 == 0.0) { /* degenerate numerator: c1 z + c2 */
        if (c1 == 0.0)
            return 0;
        out[0] = (dspw_complex){ -c2 / c1, 0.0 };
        return 1;
    }
    quad_roots(c0, c1, c2, out);
    return 2;
}

int dspw_poles(const dspw_filter *f, dspw_complex *out)
{
    int n = 0;
    for (int k = 0; f && out && k < f->n_sections; ++k)
        n += section_roots(1.0, f->sos[k].a1, f->sos[k].a2, out + n);
    return n;
}

int dspw_zeros(const dspw_filter *f, dspw_complex *out)
{
    int n = 0;
    for (int k = 0; f && out && k < f->n_sections; ++k)
        n += section_roots(f->sos[k].b0, f->sos[k].b1, f->sos[k].b2, out + n);
    return n;
}

int dspw_is_stable(const dspw_filter *f)
{
    if (!f)
        return 0;
    for (int k = 0; k < f->n_sections; ++k) {
        const double a1 = f->sos[k].a1, a2 = f->sos[k].a2;
        /* Jury / Schur-Cohn for 1 + a1 z^-1 + a2 z^-2; also false for NaN.
         * |a1| - a2 < 1 instead of |a1| < 1 + a2: near the boundary with a2 -> 1 the
         * subtraction is exact (Sterbenz), while 1 + a2 would round. */
        if (!(fabs(a2) < 1.0 && fabs(a1) - a2 < 1.0))
            return 0;
    }
    return 1;
}

double dspw_max_pole_radius(const dspw_filter *f)
{
    dspw_complex p[DSPW_MAX_ORDER];
    const int n = dspw_poles(f, p);
    double r = 0.0;
    for (int i = 0; i < n; ++i)
        r = fmax(r, hypot(p[i].re, p[i].im));
    return r;
}

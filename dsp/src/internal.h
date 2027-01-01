/* SPDX-License-Identifier: GPL-3.0-or-later
 * Shared between the engine's source files; not part of the public API.
 */
#ifndef DSPW_INTERNAL_H
#define DSPW_INTERNAL_H

#include "dspw/dspw.h"

#include <math.h>

#define DSPW_PI 3.14159265358979323846

/* tan(pi r) for 0 < r < 1/2 with full relative precision: above r = 1/4 the complement
 * 1/2 - r is exact (Sterbenz), while pi r rounded near pi/2 would give tan a relative error
 * of about eps tan(pi r). The high-pass stopband level is proportional to w^-2N, so that
 * error would show directly there (docs/math.md, section 9). */
static inline double dspw_tan_pi(double r)
{
    return r > 0.25 ? 1.0 / tan(DSPW_PI * (0.5 - r)) : tan(DSPW_PI * r);
}

/* sqrt of x + jy, principal branch, without cancellation. */
static inline void dspw_csqrt(double x, double y, double *re, double *im)
{
    const double t = sqrt(0.5 * (hypot(x, y) + fabs(x)));
    if (t == 0.0) {
        *re = *im = 0.0;
    } else if (x >= 0.0) {
        *re = t;
        *im = y / (2.0 * t);
    } else {
        *re = fabs(y) / (2.0 * t);
        *im = copysign(t, y);
    }
}

/* e^{j om} P(e^{j om}) for P(z) = c0 + c1 z^-1 + c2 z^-2, with s = sin(om/2), c = cos(om/2).
 * Real part (c0 + c2) cos om + c1, written around om = 0 or om = pi so that the
 * coefficient sum c0 +- c1 + c2 is formed exactly (docs/math.md, section 5). */
static inline void dspw_section_eval(double c0, double c1, double c2, double s, double c,
                                     int near_pi, double *re, double *im)
{
    *re = near_pi ? (c1 - c0 - c2) + 2.0 * (c0 + c2) * c * c
                  : (c0 + c1 + c2) - 2.0 * (c0 + c2) * s * s;
    *im = 2.0 * (c0 - c2) * s * c;
}

/* Design result check: the stability triangle on the stored coefficients, and the computed
 * pole radius < 1. They differ only when a pole is within rounding of |z| = 1 (e.g. a real
 * pole 1e-22 from -1 that the root formula returns as exactly -1); such a design is reported
 * as unstable, so that dspw_max_pole_radius of an accepted design is always < 1. */
static inline int dspw_realised_stable(const dspw_filter *f)
{
    return dspw_is_stable(f) && dspw_max_pole_radius(f) < 1.0;
}

#endif /* DSPW_INTERNAL_H */

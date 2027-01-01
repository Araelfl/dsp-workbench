/* SPDX-License-Identifier: GPL-3.0-or-later
 * Shared between the engine's source files; not part of the public API.
 */
#ifndef DSPW_INTERNAL_H
#define DSPW_INTERNAL_H

#define DSPW_PI 3.14159265358979323846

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

#endif /* DSPW_INTERNAL_H */

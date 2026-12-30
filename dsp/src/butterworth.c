/* SPDX-License-Identifier: GPL-3.0-or-later
 * Butterworth low-pass design: analog prototype -> prewarped bilinear transform -> SOS.
 * Derivation in docs/math.md, sections 2-4.
 */
#include "dspw/dspw.h"

#include <math.h>

#define DSPW_PI 3.14159265358979323846

const char *dspw_status_string(dspw_status s)
{
    switch (s) {
    case DSPW_OK: return "ok";
    case DSPW_E_NULL: return "null pointer argument";
    case DSPW_E_FS: return "sampling frequency must be finite and > 0";
    case DSPW_E_FC: return "cutoff must be finite and in (0, fs/2)";
    case DSPW_E_ORDER: return "order must be in [1, 32]";
    case DSPW_E_UNSTABLE: return "realised filter is unstable (pole radius rounds to >= 1)";
    }
    return "unknown status";
}

dspw_status dspw_butter_lowpass(dspw_filter *f, double fs, double fc, int order)
{
    if (!f)
        return DSPW_E_NULL;
    if (!isfinite(fs) || fs <= 0.0)
        return DSPW_E_FS;
    if (!isfinite(fc) || fc <= 0.0 || fc >= 0.5 * fs)
        return DSPW_E_FC;
    if (order < 1 || order > DSPW_MAX_ORDER)
        return DSPW_E_ORDER;

    /* Prewarped cutoff normalised by 2 fs:  w = Wc / (2 fs) = tan(pi fc / fs).
     * Working with q = s / (2 fs) makes the bilinear map z = (1 + q) / (1 - q)
     * independent of fs, so fs never enters the arithmetic beyond this ratio. */
    const double w = tan(DSPW_PI * (fc / fs));
    const int n_pairs = order / 2;
    dspw_filter r = { .fs = fs, .fc = fc, .order = order, .n_sections = 0 };

    /* Odd order: real analog pole q = -w  ->  z = (1 - w) / (1 + w).
     * H1(z) = g (1 + z^-1) / (1 + a1 z^-1), g = w / (1 + w) gives H1(1) = 1. */
    if (order % 2) {
        const double g = w / (1.0 + w);
        r.sos[r.n_sections++] = (dspw_biquad){
            .b0 = g, .b1 = g, .b2 = 0.0, .a1 = -(1.0 - w) / (1.0 + w), .a2 = 0.0
        };
    }

    /* Conjugate pairs, lowest Q first (k = n_pairs-1 is farthest from the jw axis).
     * Analog pole angle theta_k = pi/2 + pi (2k + 1) / (2N), upper half-plane. */
    for (int k = n_pairs - 1; k >= 0; --k) {
        const double theta = 0.5 * DSPW_PI + DSPW_PI * (2.0 * k + 1.0) / (2.0 * order);
        const double qr = w * cos(theta); /* < 0 */
        const double qi = w * sin(theta); /* > 0 */
        /* Closed forms avoid the cancellations of computing p and then 1 + a1 + a2. */
        const double d = (1.0 - qr) * (1.0 - qr) + qi * qi;       /* |1 - q|^2 */
        const double a1 = -2.0 * (1.0 - w) * (1.0 + w) / d;       /* -2 Re p */
        const double a2 = ((1.0 + qr) * (1.0 + qr) + qi * qi) / d; /* |p|^2 */
        const double g = w * w / d;                               /* (1 + a1 + a2) / 4 */
        r.sos[r.n_sections++] = (dspw_biquad){
            .b0 = g, .b1 = 2.0 * g, .b2 = g, .a1 = a1, .a2 = a2
        };
    }

    *f = r;
    return dspw_is_stable(f) ? DSPW_OK : DSPW_E_UNSTABLE;
}

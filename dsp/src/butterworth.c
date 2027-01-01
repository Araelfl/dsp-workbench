/* SPDX-License-Identifier: GPL-3.0-or-later
 * Butterworth low-pass design: analog prototype -> prewarped bilinear transform -> SOS.
 * Derivation in docs/math.md, sections 2-4.
 */
#include "dspw/dspw.h"

#include "internal.h"

#include <math.h>

const char *dspw_status_string(dspw_status s)
{
    switch (s) {
    case DSPW_OK: return "ok";
    case DSPW_E_NULL: return "null pointer argument";
    case DSPW_E_FS: return "sampling frequency must be finite and > 0";
    case DSPW_E_FC: return "cutoffs must be finite, in (0, fs/2), with f1 < f2";
    case DSPW_E_ORDER: return "order must be in [1, 32] (band filters: prototype [1, 16])";
    case DSPW_E_UNSTABLE: return "realised filter is unstable (pole radius rounds to >= 1)";
    }
    return "unknown status";
}

/* tan(pi r) for 0 < r < 1/2 with full relative precision: above r = 1/4 the complement
 * 1/2 - r is exact (Sterbenz), while pi r rounded near pi/2 would give tan a relative error
 * of about eps tan(pi r). The high-pass stopband level is proportional to w^-2N, so that
 * error would show directly there (docs/math.md, section 9). */
static double tan_pi(double r) { return r > 0.25 ? 1.0 / tan(DSPW_PI * (0.5 - r)) : tan(DSPW_PI * r); }

/* Low-pass and high-pass share the poles: for Butterworth w / s_k = w conj(s_k), and the
 * pole set is closed under conjugation (docs/math.md, section 10). Only numerators and
 * gains differ. */
static dspw_status lowpass_highpass(dspw_filter *f, dspw_type type, double fs, double fc,
                                    int order)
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
    const double w = tan_pi(fc / fs);
    const int hp = type == DSPW_HIGHPASS;
    const int n_pairs = order / 2;
    dspw_filter r = { .type = type, .fs = fs, .fc = fc, .proto_order = order, .order = order };

    /* Odd order: real analog pole q = -w  ->  z = (1 - w) / (1 + w).
     * LP: H1(z) = g (1 + z^-1) / (1 + a1 z^-1), g = w / (1 + w) gives H1(1) = 1.
     * HP: H1(z) = g (1 - z^-1) / (1 + a1 z^-1), g = 1 / (1 + w) gives H1(-1) = 1. */
    if (order % 2) {
        const double g = (hp ? 1.0 : w) / (1.0 + w);
        r.sos[r.n_sections++] = (dspw_biquad){
            .b0 = g, .b1 = hp ? -g : g, .b2 = 0.0, .a1 = -(1.0 - w) / (1.0 + w), .a2 = 0.0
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
        /* LP: (1 + a1 + a2) / 4 = w^2 / d.  HP: (1 - a1 + a2) / 4 = 1 / d. */
        const double g = hp ? 1.0 / d : w * w / d;
        r.sos[r.n_sections++] = (dspw_biquad){
            .b0 = g, .b1 = hp ? -2.0 * g : 2.0 * g, .b2 = g, .a1 = a1, .a2 = a2
        };
    }

    *f = r;
    return dspw_is_stable(f) ? DSPW_OK : DSPW_E_UNSTABLE;
}

dspw_status dspw_butter_lowpass(dspw_filter *f, double fs, double fc, int order)
{
    return lowpass_highpass(f, DSPW_LOWPASS, fs, fc, order);
}

dspw_status dspw_butter_highpass(dspw_filter *f, double fs, double fc, int order)
{
    return lowpass_highpass(f, DSPW_HIGHPASS, fs, fc, order);
}

/* Section of a band design from one analog pole q (with its conjugate, or the real pair of an
 * odd prototype, given as sum S = q1 + q2 and product P = q1 q2 of the two analog poles).
 * Bilinear map of (q - q1)(q - q2):  d = |1 - q|^2 = 1 - S + P,
 * a1 = -2 (1 - P) / d,  a2 = (1 + S + P) / d  (docs/math.md, section 11). The caller passes
 * d, 1 - P and 1 + S + P in cancellation-free forms. */
static void band_den(dspw_biquad *b, double d, double one_minus_p, double one_plus_s_p)
{
    b->a1 = -2.0 * one_minus_p / d;
    b->a2 = one_plus_s_p / d;
}

/* Band-pass numerator g (1 - z^-2). The analog band-pass bw^N q^N / prod (q - q_i) maps to
 * bw^N (1 - z^-2)^N / (prod (1 - q_i) prod (1 - p_i z^-1)), so g = bw / d per section gives
 * the cascade unity gain at the centre (docs/math.md, section 11). Computed from the analog
 * poles, not from the rounded a1, a2: normalising on the stored coefficients would turn
 * their rounding near om0 into a gain error at every frequency. */
static void bandpass_num(dspw_biquad *b, double bw, double d)
{
    b->b0 = bw / d;
    b->b1 = 0.0;
    b->b2 = -b->b0;
}

/* Band-stop numerator g (1 - 2 c0 z^-1 + z^-2): the bilinear map of q^2 + p0 is
 * (1 + p0) (1 - 2 c0 z^-1 + z^-2) with c0 = cos om0 = (1 - p0) / (1 + p0). Dividing the
 * section's (q - q1)(q - q2) = d (...) and normalising its DC gain p0 / P to 1 gives
 * g = P (1 + p0) / (d p0). b0 == b2 exactly, so the zeros have product 1 (unit circle). */
static void bandstop_num(dspw_biquad *b, double P, double p0, double c0, double d)
{
    b->b0 = P / p0 * ((1.0 + p0) / d);
    b->b1 = -2.0 * c0 * b->b0;
    b->b2 = b->b0;
}

/* sqrt of x + jy, principal branch, without cancellation. */
static void csqrt_(double x, double y, double *re, double *im)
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

static dspw_status band(dspw_filter *f, dspw_type type, double fs, double f1, double f2, int n)
{
    if (!f)
        return DSPW_E_NULL;
    if (!isfinite(fs) || fs <= 0.0)
        return DSPW_E_FS;
    if (!isfinite(f1) || !isfinite(f2) || f1 <= 0.0 || f2 <= f1 || f2 >= 0.5 * fs)
        return DSPW_E_FC;
    if (n < 1 || n > DSPW_MAX_ORDER / 2)
        return DSPW_E_ORDER;

    /* Prewarped edges; the prototype q -> (q^2 + w0^2) / (bw q) puts the -3 dB points at both. */
    const double w1 = tan_pi(f1 / fs), w2 = tan_pi(f2 / fs);
    const double bw = w2 - w1, p0 = w1 * w2, w0 = sqrt(p0);
    const double c0 = (1.0 - w0) * (1.0 + w0) / (1.0 + p0);
    const int bp = type == DSPW_BANDPASS;
    dspw_filter r = { .type = type, .fs = fs, .fc = f1, .fc2 = f2, .proto_order = n, .order = 2 * n };

    /* Odd prototype: pole -1 gives q^2 + bw q + p0 = 0, i.e. S = -bw, P = p0 (the two poles
     * may be real or a conjugate pair; the formulas hold for both). */
    if (n % 2) {
        dspw_biquad *b = &r.sos[r.n_sections++];
        const double d = (1.0 + bw) + p0;
        band_den(b, d, (1.0 - w0) * (1.0 + w0), (1.0 - bw) + p0);
        if (bp)
            bandpass_num(b, bw, d);
        else
            bandstop_num(b, p0, p0, c0, d);
    }

    /* Each prototype pole s_k in the upper half-plane gives the roots of q^2 - bw s_k q + p0:
     * q1 (upper half-plane) and q2 = p0 / q1 (lower). The sections are {q1, conj q1} and
     * {conj q2, q2}; conj q2 = (p0 / |q1|^2) q1 has the angle of q1. */
    for (int k = n / 2 - 1; k >= 0; --k) {
        const double theta = 0.5 * DSPW_PI + DSPW_PI * (2.0 * k + 1.0) / (2.0 * n);
        const double ar = bw * cos(theta), ai = bw * sin(theta); /* bw s_k */
        double tr, ti;
        csqrt_((ar - ai) * (ar + ai) - 4.0 * p0, 2.0 * ar * ai, &tr, &ti);
        /* Root of larger modulus first (no cancellation), the other from the product. */
        const double sg = ar * tr + ai * ti >= 0.0 ? 1.0 : -1.0;
        const double q1r = 0.5 * (ar + sg * tr), q1i = 0.5 * (ai + sg * ti);
        const double m2 = q1r * q1r + q1i * q1i, sc = p0 / m2;
        const double qs[2][2] = { { q1r, fabs(q1i) }, { sc * q1r, sc * fabs(q1i) } };
        for (int j = 0; j < 2; ++j) {
            const double qr = qs[j][0], qi = qs[j][1], m = hypot(qr, qi);
            dspw_biquad *b = &r.sos[r.n_sections++];
            const double d = (1.0 - qr) * (1.0 - qr) + qi * qi;
            band_den(b, d, (1.0 - m) * (1.0 + m), (1.0 + qr) * (1.0 + qr) + qi * qi);
            if (bp)
                bandpass_num(b, bw, d);
            else
                bandstop_num(b, qr * qr + qi * qi, p0, c0, d);
        }
    }

    *f = r;
    return dspw_is_stable(f) ? DSPW_OK : DSPW_E_UNSTABLE;
}

dspw_status dspw_butter_bandpass(dspw_filter *f, double fs, double f1, double f2, int order)
{
    return band(f, DSPW_BANDPASS, fs, f1, f2, order);
}

dspw_status dspw_butter_bandstop(dspw_filter *f, double fs, double f1, double f2, int order)
{
    return band(f, DSPW_BANDSTOP, fs, f1, f2, order);
}

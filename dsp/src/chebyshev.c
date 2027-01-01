/* SPDX-License-Identifier: GPL-3.0-or-later
 * Chebyshev type I and II design, all four types: analog prototype -> frequency transform
 * in q = s / (2 fs) -> prewarped bilinear map -> SOS. Derivation in docs/math.md, section 13.
 */
#include "dspw/dspw.h"

#include "internal.h"

#include <math.h>

#define LN10 2.30258509299404568402

/* One section of the normalised prototype (passband edge 1 for type I, stopband edge 1 for
 * type II): a conjugate pole pair (pr < 0, pi > 0) or, for odd N, the real pole -sigma.
 * zero: the pair has the finite zeros +-j oz (type II). share makes the section's DC gain 1:
 * |p|^2 / oz^2, |p|^2 without zeros, sigma for the real pole. */
typedef struct {
    int real, zero;
    double pr, pi, oz, share; /* share unused for the real pole (sigma = -pr) */
} proto_section;

/* Denominator 1 + a1 z^-1 + a2 z^-2 of the bilinear map of (q - q)(q - conj q), q = qr + j qi,
 * in cancellation-free form (as in butterworth.c); returns d = |1 - q|^2. */
static double pair_den(dspw_biquad *b, double qr, double qi)
{
    const double d = (1.0 - qr) * (1.0 - qr) + qi * qi, m = hypot(qr, qi);
    b->a1 = -2.0 * (1.0 - m) * (1.0 + m) / d;
    b->a2 = ((1.0 + qr) * (1.0 + qr) + qi * qi) / d;
    return d;
}

/* Numerator g (1 - 2 c z^-1 + z^-2): the bilinear map of q^2 + y^2 is
 * (1 + y^2)(1 - 2 c z^-1 + z^-2), c = (1 - y^2) / (1 + y^2). g0 is the section's gain
 * without that factor. b0 == b2 exactly: the zeros have product 1 (unit circle). */
static void circle_num(dspw_biquad *b, double y, double g0)
{
    const double y2 = y * y;
    b->b0 = g0 * (1.0 + y2);
    b->b1 = -2.0 * ((1.0 - y) * (1.0 + y) / (1.0 + y2)) * b->b0;
    b->b2 = b->b0;
}

/* Numerator g (1 + s1 z^-1)(1 + s2 z^-1) for zeros at z = -s1, -s2 in {+1, -1}. */
static void pm_num(dspw_biquad *b, double s1, double s2, double g)
{
    b->b0 = g;
    b->b1 = (s1 + s2) * g;
    b->b2 = s1 * s2 * g;
}

/* Roots q1 (larger modulus) and q2 = p0 / q1 of q^2 - a q + p0 (a complex), returned as the
 * upper-half-plane representatives of the two conjugate pairs {q1, conj q1}, {q2, conj q2}. */
static void band_roots(double ar, double ai, double p0, double q[2][2])
{
    double tr, ti;
    dspw_csqrt((ar - ai) * (ar + ai) - 4.0 * p0, 2.0 * ar * ai, &tr, &ti);
    const double sg = ar * tr + ai * ti >= 0.0 ? 1.0 : -1.0; /* no cancellation */
    const double q1r = 0.5 * (ar + sg * tr), q1i = 0.5 * (ai + sg * ti);
    const double sc = p0 / (q1r * q1r + q1i * q1i);
    q[0][0] = q1r, q[0][1] = fabs(q1i);
    q[1][0] = sc * q1r, q[1][1] = sc * fabs(q1i);
}

/* The two zero heights +-j Y, +-j p0/Y of a band filter from a prototype zero pair: the roots
 * of y^2 - b y - p0 (b = bw oz for BP, bw / oz for BS). Larger one first, the other from the
 * product (no cancellation). */
static void band_zeros(double b, double p0, double y[2])
{
    y[0] = 0.5 * (b + sqrt(b * b + 4.0 * p0));
    y[1] = p0 / y[0];
}

static dspw_status cheby(dspw_filter *f, dspw_family family, dspw_type type, double fs, double f1,
                         double f2, int n, double r_db)
{
    const int band = type == DSPW_BANDPASS || type == DSPW_BANDSTOP;
    if (!f)
        return DSPW_E_NULL;
    if (type < DSPW_LOWPASS || type > DSPW_BANDSTOP)
        return DSPW_E_TYPE;
    if (!isfinite(fs) || fs <= 0.0)
        return DSPW_E_FS;
    if (!isfinite(f1) || f1 <= 0.0 || f1 >= 0.5 * fs ||
        (band && (!isfinite(f2) || f2 <= f1 || f2 >= 0.5 * fs)))
        return DSPW_E_FC;
    if (n < 1 || n > (band ? DSPW_MAX_ORDER / 2 : DSPW_MAX_ORDER))
        return DSPW_E_ORDER;
    if (!isfinite(r_db) || r_db <= 0.0)
        return DSPW_E_RIPPLE;

    /* e2 = 10^(r/10) - 1: eps^2 (type I) or 1/delta^2 (type II), without cancellation for
     * small r. mu = asinh(1/eps) / N (type I), asinh(1/delta) / N (type II). */
    const double e2 = expm1(r_db * (LN10 / 10.0));
    const double mu = asinh(family == DSPW_CHEBY1 ? 1.0 / sqrt(e2) : sqrt(e2)) / n;
    const double sh = sinh(mu), ch = cosh(mu);
    if (!(e2 > 0.0) || !(sh > 0.0) || !isfinite(ch))
        return DSPW_E_RIPPLE; /* r so small or large that the prototype is not representable */

    /* Prototype, lowest Q first. Type I poles s_k = -sh sin th + j ch cos th,
     * th = pi (2k + 1) / (2N); type II poles are their reciprocals (with its own mu), zeros
     * +-j / cos th. */
    proto_section ps[DSPW_MAX_ORDER / 2 + 1];
    int np = 0;
    if (n % 2)
        ps[np++] = (proto_section){ .real = 1, .pr = family == DSPW_CHEBY1 ? -sh : -1.0 / sh };
    for (int k = n / 2 - 1; k >= 0; --k) {
        const double th = DSPW_PI * (2.0 * k + 1.0) / (2.0 * n);
        const double rr = -sh * sin(th), ri = ch * cos(th), m2 = rr * rr + ri * ri;
        proto_section p = { 0 };
        if (family == DSPW_CHEBY1) {
            p.pr = rr, p.pi = ri, p.share = m2;
        } else {
            p.pr = rr / m2, p.pi = ri / m2; /* 1 / conj(r): upper half-plane */
            p.zero = 1, p.oz = 1.0 / cos(th);
            p.share = 1.0 / (m2 * p.oz * p.oz);
        }
        ps[np++] = p;
    }

    const double w1 = dspw_tan_pi(f1 / fs);
    const double w2 = band ? dspw_tan_pi(f2 / fs) : 0.0;
    const double bw = w2 - w1, p0 = w1 * w2, w0 = sqrt(p0);
    dspw_filter r = { .type = type, .family = family, .fs = fs, .fc = f1, .fc2 = band ? f2 : 0.0,
                      .ripple_db = r_db, .proto_order = n, .order = band ? 2 * n : n };

    for (int i = 0; i < np; ++i) {
        const proto_section *p = &ps[i];
        const double m2 = p->pr * p->pr + p->pi * p->pi;
        if (p->real) {
            const double sg = -p->pr; /* sigma > 0 */
            dspw_biquad *b = &r.sos[r.n_sections++];
            if (type == DSPW_LOWPASS || type == DSPW_HIGHPASS) {
                /* LP: sigma / (s + sigma), s = q / w -> pole q = -w sigma, zero at infinity.
                 * HP: s = w / q -> q / (q + w / sigma), zero at q = 0. */
                const double x = type == DSPW_LOWPASS ? w1 * sg : w1 / sg;
                const double g = (type == DSPW_LOWPASS ? x : 1.0) / (1.0 + x);
                *b = (dspw_biquad){ .b0 = g, .b1 = type == DSPW_LOWPASS ? g : -g,
                                    .a1 = -(1.0 - x) / (1.0 + x) };
            } else {
                /* BP: sigma bw q / (q^2 + bw sigma q + p0); BS: (q^2 + p0) / (q^2 + (bw / sigma) q
                 * + p0). Sum S = -t, product p0 of the two analog poles, t = bw sigma or bw/sigma. */
                const double t = type == DSPW_BANDPASS ? bw * sg : bw / sg;
                const double d = (1.0 + t) + p0;
                b->a1 = -2.0 * (1.0 - w0) * (1.0 + w0) / d;
                b->a2 = ((1.0 - t) + p0) / d;
                if (type == DSPW_BANDPASS)
                    pm_num(b, 1.0, -1.0, sg * bw / d);
                else
                    circle_num(b, w0, 1.0 / d);
            }
            continue;
        }
        switch (type) {
        case DSPW_LOWPASS: {
            /* s = q / w: poles w p; zeros +-j w oz. share / ((s - p)(s - conj p)) has coefficient
             * share w^2 in q; with zeros share (s^2 + oz^2) / (...) = share (q^2 + w^2 oz^2) / (...). */
            dspw_biquad *b = &r.sos[r.n_sections++];
            const double d = pair_den(b, w1 * p->pr, w1 * p->pi);
            if (p->zero)
                circle_num(b, w1 * p->oz, p->share / d);
            else
                pm_num(b, 1.0, 1.0, p->share * w1 * w1 / d);
            break;
        }
        case DSPW_HIGHPASS: {
            /* s = w / q: poles w / p (upper representative w p / |p|^2), zeros +-j w / oz; the
             * analog section is monic (share |p|^2 cancels), zeros at q = 0 if none. */
            dspw_biquad *b = &r.sos[r.n_sections++];
            const double d = pair_den(b, w1 * p->pr / m2, w1 * p->pi / m2);
            if (p->zero)
                circle_num(b, w1 / p->oz, 1.0 / d);
            else
                pm_num(b, -1.0, -1.0, p->share / m2 / d);
            break;
        }
        default: {
            /* BP: poles from q^2 - bw p q + p0, coefficient share bw^2 split sqrt(share) bw per
             * section (share without bw^2 with zeros). BS: from q^2 - (bw / p) q + p0, monic. */
            const int bp = type == DSPW_BANDPASS;
            double q[2][2], y[2] = { w0, w0 };
            if (bp)
                band_roots(bw * p->pr, bw * p->pi, p0, q);
            else
                band_roots(bw * p->pr / m2, -bw * p->pi / m2, p0, q);
            if (p->zero)
                band_zeros(bp ? bw * p->oz : bw / p->oz, p0, y);
            for (int j = 0; j < 2; ++j) {
                dspw_biquad *b = &r.sos[r.n_sections++];
                const double d = pair_den(b, q[j][0], q[j][1]);
                const double c = bp ? sqrt(p->share) : 1.0;
                if (bp && !p->zero)
                    pm_num(b, 1.0, -1.0, c * bw / d);
                else
                    circle_num(b, y[j], c / d);
            }
        }
        }
    }

    /* Type I, even N: the prototype's DC gain is 1 / sqrt(1 + eps^2), the passband minimum. */
    if (family == DSPW_CHEBY1 && n % 2 == 0) {
        const double k = 1.0 / sqrt(1.0 + e2);
        r.sos[0].b0 *= k, r.sos[0].b1 *= k, r.sos[0].b2 *= k;
    }

    *f = r;
    return dspw_realised_stable(f) ? DSPW_OK : DSPW_E_UNSTABLE;
}

dspw_status dspw_cheby1(dspw_filter *f, dspw_type type, double fs, double f1, double f2, int order,
                        double rp_db)
{
    return cheby(f, DSPW_CHEBY1, type, fs, f1, f2, order, rp_db);
}

dspw_status dspw_cheby2(dspw_filter *f, dspw_type type, double fs, double f1, double f2, int order,
                        double rs_db)
{
    return cheby(f, DSPW_CHEBY2, type, fs, f1, f2, order, rs_db);
}

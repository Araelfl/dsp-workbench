/* SPDX-License-Identifier: GPL-3.0-or-later
 *
 * DSP Workbench engine: digital filter design and analysis in portable C17.
 * No dynamic allocation, no global state, depends only on <math.h>.
 * See docs/math.md for the equations behind every function.
 */
#ifndef DSPW_DSPW_H
#define DSPW_DSPW_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define DSPW_MAX_ORDER 32
#define DSPW_MAX_SECTIONS ((DSPW_MAX_ORDER + 1) / 2)
/* Magnitudes below 10^(DSPW_DB_FLOOR/20) (including exact zeros) are reported as this. */
#define DSPW_DB_FLOOR (-400.0)

typedef enum {
    DSPW_OK = 0,
    DSPW_E_NULL,    /* a required pointer argument is NULL */
    DSPW_E_FS,      /* sampling frequency not finite or <= 0 */
    DSPW_E_FC,      /* cutoff not finite or outside the open interval (0, fs/2) */
    DSPW_E_ORDER,   /* order outside [1, DSPW_MAX_ORDER] */
    DSPW_E_UNSTABLE /* realised coefficients put a pole on or outside |z| = 1 */
} dspw_status;

typedef struct {
    double re, im;
} dspw_complex;

/* One section:  H(z) = (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2).
 * A first-order section has b2 = a2 = 0. a0 is always 1 and not stored. */
typedef struct {
    double b0, b1, b2, a1, a2;
} dspw_biquad;

/* Cascade of second-order sections (SOS). The overall response is the product
 * of the sections; the overall gain is distributed (each section has unity DC gain). */
typedef struct {
    double fs;      /* sampling frequency [Hz] */
    double fc;      /* -3.0103 dB cutoff frequency [Hz] */
    int order;      /* filter order N */
    int n_sections; /* ceil(N / 2) */
    dspw_biquad sos[DSPW_MAX_SECTIONS];
} dspw_filter;

/* Delay-line state for dspw_process (transposed direct form II, two per section). */
typedef struct {
    double z[DSPW_MAX_SECTIONS][2];
} dspw_state;

const char *dspw_status_string(dspw_status s);

/* Design an N-th order Butterworth low-pass by the bilinear transform with the
 * cutoff prewarped, so that |H(e^{j 2 pi fc / fs})| = 1/sqrt(2) exactly (up to rounding).
 * On any error *f is left unchanged, except for DSPW_E_UNSTABLE, where *f holds the
 * (unusable) coefficients for inspection. */
dspw_status dspw_butter_lowpass(dspw_filter *f, double fs, double fc, int order);

/* Frequency response at n frequencies freq_hz[i] (Hz, any order, any value).
 * mag_db[i] = 20 log10 |H|, floored at DSPW_DB_FLOOR.
 * phase_rad[i] = arg H as the sum of per-section phases: a continuous function of f on
 * [0, fs/2], independent of the grid (no unwrapping, no density requirement). Outside
 * [0, fs/2] each section contributes its principal value. Either output may be NULL. */
void dspw_freqz(const dspw_filter *f, const double *freq_hz, size_t n,
                double *mag_db, double *phase_rad);

/* Roots of each section's denominator / numerator, computed from the stored
 * coefficients (i.e. the poles and zeros actually realised in double precision).
 * out must hold DSPW_MAX_ORDER entries. Returns the number of roots written. */
int dspw_poles(const dspw_filter *f, dspw_complex *out);
int dspw_zeros(const dspw_filter *f, dspw_complex *out);

/* 1 if every section satisfies the stability triangle |a2| < 1, |a1| < 1 + a2. */
int dspw_is_stable(const dspw_filter *f);

/* Largest pole magnitude max|p_k| (computed from dspw_poles). */
double dspw_max_pole_radius(const dspw_filter *f);

void dspw_state_reset(dspw_state *st);

/* Filter n samples; in == out (in-place) is allowed. State carries across calls. */
void dspw_process(const dspw_filter *f, dspw_state *st, const double *in, double *out, size_t n);

/* h[k] for k = 0..n-1 (unit impulse input, zero initial state). */
void dspw_impulse_response(const dspw_filter *f, double *out, size_t n);

/* s[k] for k = 0..n-1 (unit step input, zero initial state). */
void dspw_step_response(const dspw_filter *f, double *out, size_t n);

#ifdef __cplusplus
}
#endif

#endif /* DSPW_DSPW_H */

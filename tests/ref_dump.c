/* SPDX-License-Identifier: GPL-3.0-or-later
 * Test helper: prints one design as plain text for tests/reference_scipy.py.
 * Usage: ref_dump fs fc order n_freq n_time
 */
#include "dspw/dspw.h"

#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv)
{
    if (argc != 6) {
        fprintf(stderr, "usage: %s fs fc order n_freq n_time\n", argv[0]);
        return 2;
    }
    const double fs = strtod(argv[1], NULL), fc = strtod(argv[2], NULL);
    const int order = atoi(argv[3]);
    const long nf = atol(argv[4]), nt = atol(argv[5]);
    if (nf < 1 || nt < 1 || nf > 1000000 || nt > 1000000) {
        fprintf(stderr, "n_freq, n_time must be in [1, 1e6]\n");
        return 2;
    }
    dspw_filter f;
    const dspw_status st = dspw_butter_lowpass(&f, fs, fc, order);
    printf("status %d\n", (int)st);
    if (st != DSPW_OK)
        return 0;

    for (int k = 0; k < f.n_sections; ++k)
        printf("sos %.17g %.17g %.17g %.17g %.17g\n", f.sos[k].b0, f.sos[k].b1, f.sos[k].b2,
               f.sos[k].a1, f.sos[k].a2);
    dspw_complex r[DSPW_MAX_ORDER];
    for (int i = 0, n = dspw_poles(&f, r); i < n; ++i)
        printf("pole %.17g %.17g\n", r[i].re, r[i].im);
    for (int i = 0, n = dspw_zeros(&f, r); i < n; ++i)
        printf("zero %.17g %.17g\n", r[i].re, r[i].im);

    double *fr = malloc((size_t)nf * sizeof *fr), *db = malloc((size_t)nf * sizeof *db),
           *ph = malloc((size_t)nf * sizeof *ph), *h = malloc((size_t)nt * sizeof *h),
           *s = malloc((size_t)nt * sizeof *s);
    if (!fr || !db || !ph || !h || !s)
        return 3;
    for (long i = 0; i < nf; ++i)
        fr[i] = 0.5 * fs * (double)i / (double)nf;
    dspw_freqz(&f, fr, (size_t)nf, db, ph);
    for (long i = 0; i < nf; ++i)
        printf("freq %.17g %.17g %.17g\n", fr[i], db[i], ph[i]);
    dspw_impulse_response(&f, h, (size_t)nt);
    dspw_step_response(&f, s, (size_t)nt);
    for (long i = 0; i < nt; ++i)
        printf("time %.17g %.17g\n", h[i], s[i]);
    free(fr), free(db), free(ph), free(h), free(s);
    return 0;
}

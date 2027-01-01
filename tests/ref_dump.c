/* SPDX-License-Identifier: GPL-3.0-or-later
 * Test helper: prints one design as plain text for tests/reference_scipy.py.
 * Usage: ref_dump type fs f1 f2 order n_freq n_time [family r_db]  < n_freq frequencies [Hz]
 *   type: lowpass | highpass | bandpass | bandstop; f2 is ignored by low-pass and high-pass.
 *   family: butter (default) | cheby1 | cheby2; r_db is Rp (cheby1) or Rs (cheby2).
 */
#include "dspw/dspw.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc != 8 && argc != 10) {
        fprintf(stderr, "usage: %s type fs f1 f2 order n_freq n_time [family r_db]\n", argv[0]);
        return 2;
    }
    const char *type = argv[1];
    const double fs = strtod(argv[2], NULL), fc = strtod(argv[3], NULL), f2 = strtod(argv[4], NULL);
    const int order = atoi(argv[5]);
    const long nf = atol(argv[6]), nt = atol(argv[7]);
    if (nf < 1 || nt < 1 || nf > 1000000 || nt > 1000000) {
        fprintf(stderr, "n_freq, n_time must be in [1, 1e6]\n");
        return 2;
    }
    dspw_filter f;
    dspw_status st;
    const char *family = argc == 10 ? argv[8] : "butter";
    const double r_db = argc == 10 ? strtod(argv[9], NULL) : 0.0;
    const char *types[] = { "lowpass", "highpass", "bandpass", "bandstop" };
    int t = 0;
    while (t < 4 && strcmp(type, types[t]))
        ++t;
    if (strcmp(family, "butter")) {
        if (t == 4 || (strcmp(family, "cheby1") && strcmp(family, "cheby2"))) {
            fprintf(stderr, "unknown type %s or family %s\n", type, family);
            return 2;
        }
        st = (family[5] == '1' ? dspw_cheby1 : dspw_cheby2)(&f, (dspw_type)t, fs, fc, f2, order, r_db);
    } else if (!strcmp(type, "lowpass"))
        st = dspw_butter_lowpass(&f, fs, fc, order);
    else if (!strcmp(type, "highpass"))
        st = dspw_butter_highpass(&f, fs, fc, order);
    else if (!strcmp(type, "bandpass"))
        st = dspw_butter_bandpass(&f, fs, fc, f2, order);
    else if (!strcmp(type, "bandstop"))
        st = dspw_butter_bandstop(&f, fs, fc, f2, order);
    else {
        fprintf(stderr, "unknown type %s\n", type);
        return 2;
    }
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
        if (scanf("%lf", &fr[i]) != 1)
            return 4;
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

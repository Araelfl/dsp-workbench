/* SPDX-License-Identifier: GPL-3.0-or-later
 * Time-domain filtering of an SOS cascade, transposed direct form II (docs/math.md, section 8).
 */
#include "dspw/dspw.h"

void dspw_state_reset(dspw_state *st)
{
    if (st)
        *st = (dspw_state){ 0 };
}

void dspw_process(const dspw_filter *f, dspw_state *st, const double *in, double *out, size_t n)
{
    if (!f || !st || !in || !out)
        return;
    for (size_t i = 0; i < n; ++i) {
        double x = in[i];
        for (int k = 0; k < f->n_sections; ++k) {
            const dspw_biquad *b = &f->sos[k];
            double *z = st->z[k];
            const double y = b->b0 * x + z[0];
            z[0] = b->b1 * x - b->a1 * y + z[1];
            z[1] = b->b2 * x - b->a2 * y;
            x = y;
        }
        out[i] = x;
    }
}

static void response(const dspw_filter *f, double *out, size_t n, int step)
{
    if (!f || !out)
        return;
    dspw_state st;
    dspw_state_reset(&st);
    for (size_t i = 0; i < n; ++i) {
        const double x = (step || i == 0) ? 1.0 : 0.0;
        dspw_process(f, &st, &x, &out[i], 1);
    }
}

void dspw_impulse_response(const dspw_filter *f, double *out, size_t n) { response(f, out, n, 0); }

void dspw_step_response(const dspw_filter *f, double *out, size_t n) { response(f, out, n, 1); }

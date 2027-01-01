#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reference test: compare the C engine (via ref_dump) with scipy.signal
(butter, cheby1, cheby2).

scipy is used only here, as an independent implementation. Exit 77 (CTest SKIP)
when numpy/scipy are not installed.
Usage: reference_scipy.py /path/to/ref_dump

Tolerances are first-order error bounds computed per case (docs/math.md §9),
not fixed constants, so a well-conditioned design is held to ~1e-14 while an
ill-conditioned one gets exactly the slack its conditioning implies. Each check
prints the fraction of its bound actually used.

Two kinds of comparison are kept apart:
  design      our coefficients vs scipy's (both roundings of the same ideal filter)
  arithmetic  our evaluation / filtering vs scipy's, on OUR coefficients
"""
import subprocess
import sys

try:
    import numpy as np
    from scipy import signal
except ImportError as e:
    print(f"SKIP: {e}")
    sys.exit(77)

EPS = np.finfo(float).eps
GAMMA = 8 * EPS  # per-coefficient relative error of one design (a few roundings)

# (fs, fc, order): typical audio, odd/even, fc = fs/4 (w = 1), near Nyquist,
# very low cutoff, maximum order, non-audio scales. Run for low-pass and high-pass.
LP_HP = [
    (48000.0, 1000.0, n) for n in range(1, 11)
] + [
    (44100.0, 11025.0, 5),
    (48000.0, 23900.0, 4),
    (48000.0, 23999.0, 8),
    (48000.0, 23999.999, 8),
    (48000.0, 10.0, 2),
    (48000.0, 10.0, 6),
    (48000.0, 0.1, 4),
    (1000.0, 1.0, 4),
    (1.0, 0.2, 32),
    (1.0, 1e-3, 32),
    (2e9, 3.3e8, 9),
]
# (fs, (f1, f2), prototype order): ordinary, narrow near DC, wide, near Nyquist, narrow
# at fs/4, 1 % relative bandwidth, maximum prototype order, non-audio scale.
BANDS = [
    (48000.0, (1000.0, 2000.0), n) for n in range(1, 9)
] + [
    (48000.0, (10.0, 12.0), 4),
    (48000.0, (100.0, 20000.0), 5),
    (48000.0, (23000.0, 23999.0), 6),
    (48000.0, (11900.0, 12100.0), 8),
    (1.0, (0.01, 0.0101), 3),
    (1.0, (0.2, 0.3), 16),
    (2e9, (1e8, 3e8), 7),
]
# Chebyshev: odd and even orders, near Nyquist and DC, narrow and wide bands, the maximum
# orders, small and large Rp / Rs.
CHEB_LP_HP = [
    (48000.0, 1000.0, n) for n in (1, 2, 3, 4, 7, 8)
] + [
    (48000.0, 23900.0, 5),
    (48000.0, 23999.0, 6),
    (48000.0, 10.0, 4),
    (1.0, 0.2, 32),
    (1.0, 1e-3, 16),
]
CHEB_BANDS = [
    (48000.0, (1000.0, 2000.0), n) for n in (1, 2, 3, 6)
] + [
    (48000.0, (10.0, 12.0), 4),
    (48000.0, (100.0, 20000.0), 5),
    (48000.0, (23000.0, 23999.0), 3),
    (1.0, (0.01, 0.0101), 3),
    (1.0, (0.2, 0.3), 16),
]
CHEB_R = {"cheby1": (0.1, 1.0, 3.0), "cheby2": (20.0, 40.0, 80.0)}
# (family, r, btype, fs, edges, prototype order); r is Rp (cheby1) or Rs (cheby2) in dB
CASES = [("butter", 0.0, t, fs, (fc,), n) for t in ("lowpass", "highpass") for fs, fc, n in LP_HP] + \
        [("butter", 0.0, t, fs, e, n) for t in ("bandpass", "bandstop") for fs, e, n in BANDS]
for fam, rs in CHEB_R.items():
    for i, (fs, fc, n) in enumerate(CHEB_LP_HP):
        for t in ("lowpass", "highpass"):
            CASES.append((fam, rs[i % 3], t, fs, (fc,), n))
    for i, (fs, e, n) in enumerate(CHEB_BANDS):
        for t in ("bandpass", "bandstop"):
            CASES.append((fam, rs[(i + 1) % 3], t, fs, e, n))
NT = 4096
failures = 0
usage_max = {}


def check(name, tag, err, bound):
    """err, bound: arrays (or scalars) of the same shape; fail where err > bound."""
    global failures
    err, bound = np.atleast_1d(err), np.atleast_1d(bound)
    if err.size == 0:
        failures += 1
        print(f"FAIL {tag}: {name} has nothing to compare")
        return 0.0
    u = float(np.max(err / bound))
    usage_max[name] = max(usage_max.get(name, 0.0), u)
    if u > 1.0:
        failures += 1
        i = int(np.argmax(err / bound))
        print(f"FAIL {tag}: {name} error {err[i]:.3e} > bound {bound[i]:.3e}")
    return u


def freq_grid(fs, edges):
    """Linear grid plus points approaching each edge geometrically from both sides, so
    that narrow bands (e.g. a high-pass 1 Hz below Nyquist) are sampled too."""
    g = [np.linspace(0.0, fs / 2, 2048, endpoint=False), np.array(edges)]
    t = np.geomspace(1e-9, 1.0, 64, endpoint=False)
    for e in edges:
        g += [e - e * t, e + (fs / 2 - e) * t]
    f = np.unique(np.concatenate(g))
    return f[(f >= 0) & (f < fs / 2)]


def cheb_t(n, x):
    """|T_N(x)| (inf where it overflows)."""
    x = np.abs(x)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.abs(np.where(x <= 1, np.cos(n * np.arccos(np.minimum(x, 1))),
                               np.cosh(n * np.arccosh(np.maximum(x, 1)))))


def ideal_abs(fam, r, btype, fs, edges, n, f, scale=(1.0, 1.0)):
    """|H| of the ideal prewarped filter (docs/math.md sections 3, 10-13), with the
    prewarped edges w_i optionally scaled, to measure the sensitivity to them."""
    om = np.tan(np.pi * f / fs)
    w = [np.tan(np.pi * e / fs) * s for e, s in zip(edges, scale)]
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        u = {"lowpass": lambda: om / w[0], "highpass": lambda: w[0] / om,
             "bandpass": lambda: (om ** 2 - w[0] * w[-1]) / ((w[-1] - w[0]) * om),
             "bandstop": lambda: (w[-1] - w[0]) * om / (om ** 2 - w[0] * w[-1])}[btype]()
        if fam == "butter":
            return 1.0 / np.sqrt(1.0 + np.abs(u) ** (2 * n))
        e2 = np.expm1(r * np.log(10) / 10)
        if fam == "cheby1":
            return 1.0 / np.sqrt(1.0 + e2 * cheb_t(n, u) ** 2)
        return 1.0 / np.sqrt(1.0 + e2 / cheb_t(n, 1.0 / u) ** 2)


def cutoff_terms(fam, r, btype, fs, edges, n, f):
    """Relative error of |H| caused by scipy computing w = tan(pi fe/fs) in double:
    x = pi fe/fs rounds to x (1 + eps), so tan(x) is off by eps x / (sin x cos x) relative,
    plus 1 eps for tan itself. Sensitivity d ln|H| / d ln w from the ideal formula."""
    out = np.zeros_like(f)
    h0 = ideal_abs(fam, r, btype, fs, edges, n, f)
    for i, e in enumerate(edges):
        x = np.pi * e / fs
        rel_w = EPS * (1 + x / (np.sin(x) * np.cos(x)))
        sc = [1.0] * len(edges)
        sc[i] = 1 + 1e-7
        with np.errstate(divide="ignore", invalid="ignore"):
            sens = np.abs(np.log(ideal_abs(fam, r, btype, fs, edges, n, f, sc) / h0)) / 1e-7
        out += 2 * np.nan_to_num(sens, nan=0.0) * rel_w  # 2: margin on the finite difference
    return out


def transform_factors(fam, r, btype, fs, edges, n):
    """Relative error of each analog root scipy's lp2bp_zpk / lp2bs_zpk produces: the smaller
    root of q^2 - 2a q + w0^2 (a = B s / 2 for BP, B / (2 s) for BS, s a prototype pole or
    zero) is computed as a - sqrt(a^2 - w0^2), which cancels when |a| > w0, losing
    ~eps |a|^2 / w0^2. 2 is the margin. Ours takes the product of the roots (math.md §11)."""
    if len(edges) == 1:
        return np.zeros(0)
    w1, w2 = (np.tan(np.pi * e / fs) for e in edges)
    z, p, _ = {"butter": lambda: signal.buttap(n), "cheby1": lambda: signal.cheb1ap(n, r),
               "cheby2": lambda: signal.cheb2ap(n, r)}[fam]()
    s_all = np.concatenate([p, z])
    a = (w2 - w1) * np.abs(s_all) / 2 if btype == "bandpass" else (w2 - w1) / (2 * np.abs(s_all))
    return 2 * EPS * np.maximum(1.0, a * a / (w1 * w2))


def transform_terms(fam, r, btype, fs, edges, n):
    """Relative error of |H| from those roots: each moves ln|H| by <= its relative error
    away from the roots (for Butterworth: 2 N eps max(1, (B / 2 w0)^2), as before)."""
    return float(np.sum(transform_factors(fam, r, btype, fs, edges, n)))


def section_terms(sos, f, fs):
    """First-order relative error bound of H at f:
    B(f) = GAMMA * sum_k [ (|b0|+|b1|+|b2|) / |N_k| + (1+|a1|+|a2|) / |D_k| ].
    It bounds both a GAMMA-relative perturbation of every coefficient (design
    rounding) and the error of evaluating each polynomial naively (scipy)."""
    z1 = np.exp(-2j * np.pi * f / fs)
    b = np.zeros_like(f)
    for s in sos:
        num = np.abs(s[0] + s[1] * z1 + s[2] * z1 * z1)
        den = np.abs(1 + s[4] * z1 + s[5] * z1 * z1)
        b += GAMMA * ((abs(s[0]) + abs(s[1]) + abs(s[2])) / np.maximum(num, 1e-300)
                      + (1 + abs(s[4]) + abs(s[5])) / np.maximum(den, 1e-300))
    return b


def sosfilt_ld(sos, x):
    """Transposed direct form II cascade in long double (80-bit on x86-64): the reference
    impulse response of a design without double-precision filtering noise."""
    y = np.array(x, dtype=np.longdouble)
    for s in sos:
        b0, b1, b2, _, a1, a2 = (np.longdouble(v) for v in s)
        z1 = z2 = np.longdouble(0)
        out = np.empty_like(y)
        for i, v in enumerate(y):
            w = b0 * v + z1
            z1 = b1 * v - a1 * w + z2
            z2 = b2 * v - a2 * w
            out[i] = w
        y = out
    return y


def match_roots(a, b):
    """Pairs each root of a with its nearest unused root of b; returns |a_i - b_match|."""
    b = list(b)
    out = []
    for x in a:
        i = int(np.argmin([abs(x - y) for y in b]))
        out.append(abs(x - b.pop(i)))
    return np.array(out)


for fam, r, btype, fs, edges, n in CASES:
    f1, f2 = edges[0], edges[-1]
    grid = freq_grid(fs, edges)
    out = subprocess.run([sys.argv[1], btype, repr(fs), repr(f1), repr(f2), str(n), str(len(grid)),
                          str(NT), fam, repr(r)], input=" ".join(f"{x:.17g}" for x in grid),
                         check=True, capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        key, *vals = line.split()
        rows.setdefault(key, []).append([float(v) for v in vals])
    fam_tag = {"butter": "", "cheby1": f"C1 Rp={r:g} ", "cheby2": f"C2 Rs={r:g} "}[fam]
    tag = f"{fam_tag}{btype[0].upper()}{'P' if btype.endswith('pass') else 'S'} fs={fs:g} f={','.join(f'{e:g}' for e in edges)} N={n}"
    wn = edges[0] if len(edges) == 1 else list(edges)
    if rows["status"][0][0] != 0:
        failures += 1
        print(f"FAIL {tag}: status {rows['status']}")
        continue

    sos = np.array([[b0, b1, b2, 1.0, a1, a2] for b0, b1, b2, a1, a2 in rows["sos"]])
    args = (n, wn) if fam == "butter" else (n, r, wn)
    sos_ref = getattr(signal, fam)(*args, btype, fs=fs, output="sos")
    z_ref, p_ref, _ = getattr(signal, fam)(*args, btype, fs=fs, output="zpk")

    # Poles vs scipy's directly computed poles. A conjugate pair moves by
    # |da1 p + da2| / |p - conj(p)| under coefficient errors da (first order);
    # a first-order section by |da1|. Our root formula adds the same order again.
    p = np.array([complex(re, im) for re, im in rows["pole"]])
    zz = np.array([complex(re, im) for re, im in rows["zero"]])
    err_p = match_roots(p, p_ref)
    t_rel = float(np.max(transform_factors(fam, r, btype, fs, edges, n), initial=0.0))
    bound_p = []
    for pk in p:
        s = min(sos, key=lambda s: abs(pk * pk + s[4] * pk + s[5]))  # owning section
        sep = 2 * abs(pk.imag) if s[5] != 0 else 1.0
        bound_p.append(3 * GAMMA * (abs(s[4]) * abs(pk) + abs(s[5]) + 1) / max(sep, 1e-300)
                       + t_rel * abs(pk * pk - 1) / 2)  # scipy's root error, |dz/dq| |q|
    u_p = check("poles", tag, err_p, np.array(bound_p))
    # Zeros at z = +1 and -1 are exact on both sides (scipy maps s = 0 and s = inf to exactly
    # +1 and -1): the counts must agree. The others lie on the unit circle (ours within
    # 4 eps: b0 == b2) and match scipy's to the rounding of their cos (~16 eps each side,
    # checked in test_dsp.c) over sin(angle), plus scipy's cutoff error (cutoff_terms).
    exact = (zz.imag == 0) & (np.abs(zz.real) == 1)
    ref_exact = np.isclose(np.abs(z_ref - 1), 0, atol=1e-13) | np.isclose(np.abs(z_ref + 1), 0, atol=1e-13)
    n_p1, n_m1 = np.sum(zz[exact].real == 1), np.sum(zz[exact].real == -1)
    if (len(zz) != len(p) or n_p1 != np.sum(np.isclose(z_ref[ref_exact], 1))
            or n_m1 != np.sum(np.isclose(z_ref[ref_exact], -1))
            or np.any(np.abs(np.abs(zz[~exact]) - 1) > 4 * EPS)):
        failures += 1
        print(f"FAIL {tag}: zeros at +-1 or on the unit circle differ from scipy")
    elif np.any(~exact):
        zc = zz[~exact]
        rel_w = sum(EPS * (1 + x / (np.sin(x) * np.cos(x))) for x in (np.pi * np.array(edges) / fs))
        check("zeros", tag, match_roots(zc, z_ref[~ref_exact]),
              40 * EPS / np.abs(np.sin(np.angle(zc))) + 2 * rel_w)

    f, db, ph = np.array(rows["freq"]).T
    h = 10.0 ** (db / 20.0) * np.exp(1j * ph)
    _, h_ref = signal.sosfreqz(sos_ref, worN=f, fs=fs)      # scipy design, scipy evaluation
    _, h_same = signal.sosfreqz(sos, worN=f, fs=fs)         # our design, scipy evaluation
    bnd = section_terms(sos, f, fs)
    bnd_ref = section_terms(sos_ref, f, fs)
    # The engine reports |H| below -400 dB as -400 dB (DSPW_DB_FLOOR): compare above it.
    live = db > -400.0
    # design: two independent roundings of the same ideal filter -> B(f) |H| per side,
    # plus the evaluation error of each side (< B(f) |H| each), plus scipy's cutoff error.
    # Each side's B comes from its own sections: for band-pass scipy pairs the zeros as
    # (1, 2, 1) and (1, -2, 1), which cancel when evaluated near Nyquist or DC, while ours
    # are (1, 0, -1).
    scipy_terms = cutoff_terms(fam, r, btype, fs, edges, n, f) + transform_terms(fam, r, btype, fs, edges, n)
    bnd_d = 2 * bnd + 2 * bnd_ref + scipy_terms
    u_h = check("H design", tag, np.abs(h - h_ref)[live], (bnd_d * np.abs(h_ref))[live])
    # arithmetic: same coefficients, so only evaluation errors (scipy's naive one dominates).
    u_e = check("H arith", tag, np.abs(h - h_same)[live], 2 * (bnd * np.abs(h_same))[live])
    sig = np.abs(h_ref) > 1e-5  # dB and phase are compared where the response is not negligible
    u_db = check("dB", tag, np.abs(db[sig] - 20 * np.log10(np.abs(h_ref[sig]))),
                 8.6859 * bnd_d[sig])
    # Reference phase: np.unwrap on a grid dense enough that scipy's phase moves < pi/4
    # between neighbours (asserted), sampled at our frequencies. Unwrapping on our coarse
    # grid would itself be ambiguous where the transition band falls between points.
    t_e = np.geomspace(1e-12, 1.0, 50000, endpoint=False)
    dense = np.unique(np.concatenate(
        [f, np.linspace(0, fs / 2, 200001, endpoint=False),
         np.geomspace(f1 * 1e-4, fs / 2 * (1 - 1e-12), 200000),          # dense near DC
         fs / 2 - np.geomspace(fs / 2 * 1e-12, fs / 2 - f1 * 1e-4, 200000)]  # near Nyquist
        + [e - e * t_e for e in edges] + [e + (fs / 2 - e) * t_e for e in edges]  # edges
        + [fz + d * fs * np.geomspace(1e-13, 1e-2, 2000) for fz in  # scipy's zeros on the circle
           np.abs(np.angle(z_ref[np.abs(z_ref.imag) > 0])) * fs / (2 * np.pi) for d in (-1, 1)]))
    dense = dense[(dense >= 0) & (dense < fs / 2)]
    _, hd = signal.sosfreqz(sos_ref, worN=dense, fs=fs)
    # |H| is monotonic on each side of the band (BS: of the notch), so the compared region
    # |H| > 1e-5 is one interval (BS: at most two, split by the notch); outside it scipy's
    # own phase is rounding noise near the zeros. Unwrap inside each interval only.
    pre = np.abs(hd) > 1e-5
    idx = np.flatnonzero(pre)
    parts = np.split(idx, np.flatnonzero(np.diff(idx) != 1) + 1)
    # Type II has zeros on the unit circle in the stopband: one interval per stopband lobe.
    assert len(parts) <= (2 if btype == "bandstop" else 1) or fam != "butter", f"{tag}: |H| > 1e-5 splits"
    phd = np.full(len(dense), np.nan)
    lab = np.full(len(dense), -1)
    for j, q in enumerate(parts):
        phd[q] = np.unwrap(np.angle(hd[q]))
        lab[q] = j
    assert np.nanmax(np.abs(np.diff(phd))) < np.pi / 4, f"{tag}: reference grid too coarse"
    ph_ref = phd[np.searchsorted(dense, f)][sig]
    lab_f = lab[np.searchsorted(dense, f)][sig]
    dph = ph[sig] - ph_ref
    # LP: the first interval starts at DC, where both phases are 0, so they must agree exactly.
    # Otherwise the unwrapped reference starts at an arbitrary branch: remove ONE constant
    # multiple of 2 pi per interval (BS: the notch jump of N pi is compared modulo 2 pi);
    # a spurious 2 pi jump inside an interval would still fail. The absolute branch (limits
    # at DC and fs/2, the notch jump) is checked in test_dsp.c.
    for j in range(len(parts)):
        m = lab_f == j
        if np.any(m) and not (btype == "lowpass" and j == 0):
            dph[m] -= 2 * np.pi * np.round(dph[m][0] / (2 * np.pi))
    # |dH / H| bounds both d ln|H| and d arg H, so the phase gets the design bound of H
    # (scipy's cutoff and transform errors included).
    u_ph = check("phase", tag, np.abs(dph), bnd_d[sig])

    # Time domain, arithmetic: same coefficients through scipy's sosfilt. Both run
    # TDF-II in double, in the same operation order: expected bit-identical.
    imp, stp = np.array(rows["time"]).T
    x = np.zeros(NT)
    x[0] = 1.0
    imp_same = signal.sosfilt(sos, x)
    stp_same = signal.sosfilt(sos, np.ones(NT))
    gain = np.sum(np.abs(imp_same))
    u_i = check("h arith", tag, np.max(np.abs(imp - imp_same)), 16 * EPS * len(sos) * gain * gain)
    u_s = check("step arith", tag, np.max(np.abs(stp - stp_same)),
                16 * EPS * len(sos) * gain * gain * max(1.0, np.max(np.abs(stp_same))))
    # Time domain, roundoff: ours vs the same coefficients filtered in long double. TDF-II
    # section k forms its states from b x_k and a y_k, so each sample injects at most
    # 4 eps (sum|b| max|x_k| + (|a1| + |a2|) max|y_k|); the injection reaches the output
    # through 1/A_k and the later sections, whose impulse response has l1 norm G_k.
    # (The previous noise-gain model, 16 eps K (sum|h|)^2, was 17x too small for the
    # high-Q sections of Chebyshev I, N = 32.)
    imp_ld = sosfilt_ld(sos, x)
    xs, roundoff = x, 0.0
    for k, sk in enumerate(sos):
        yk = signal.sosfilt(sk, xs)
        g = signal.sosfilt(np.vstack([[1, 0, 0, 1, sk[4], sk[5]], sos[k + 1:]]), x)
        roundoff += 4 * EPS * (np.sum(np.abs(sk[:3])) * np.max(np.abs(xs))
                               + (abs(sk[4]) + abs(sk[5])) * np.max(np.abs(yk))) * np.sum(np.abs(g))
        xs = yk
    u_ro = check("h roundoff", tag, np.max(np.abs(imp - imp_ld.astype(float))), roundoff)
    # Time domain, design: |dh[n]| <= mean over w of |dH|  (inverse DTFT), exact arithmetic:
    # both designs filtered in long double, so the engine's and scipy's double-precision
    # filtering noise (checked above) does not enter.
    imp_ref = sosfilt_ld(sos_ref, x)
    _, hw = signal.sosfreqz(sos_ref, worN=8192, fs=fs)
    w = np.linspace(0, fs / 2, 8192, endpoint=False)
    u_id = check("h design", tag, float(np.max(np.abs(imp_ld - imp_ref))),
                 np.mean((2 * (section_terms(sos, w, fs) + section_terms(sos_ref, w, fs))
                          + cutoff_terms(fam, r, btype, fs, edges, n, w)
                          + transform_terms(fam, r, btype, fs, edges, n)) * np.abs(hw))
                 + 1e-17 * gain)  # long double rounding
    print(f"{tag:30s} used: poles {u_p:.1e} H {u_h:.1e} Harith {u_e:.1e} dB {u_db:.1e} "
          f"phase {u_ph:.1e} h {u_i:.1e} step {u_s:.1e} hround {u_ro:.1e} hdesign {u_id:.1e}")

print("max fraction of bound used:", {k: f"{v:.2e}" for k, v in usage_max.items()})
print(f"{failures} failure(s), scipy {__import__('scipy').__version__}")
sys.exit(1 if failures else 0)

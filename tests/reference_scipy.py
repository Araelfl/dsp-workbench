#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reference test: compare the C engine (via ref_dump) with scipy.signal.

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
# (btype, fs, edges, prototype order)
CASES = [(t, fs, (fc,), n) for t in ("lowpass", "highpass") for fs, fc, n in LP_HP] + \
        [(t, fs, e, n) for t in ("bandpass", "bandstop") for fs, e, n in BANDS]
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


def ideal_abs(btype, fs, edges, n, f, scale=(1.0, 1.0)):
    """|H| of the ideal prewarped Butterworth (docs/math.md sections 3, 10), with the
    prewarped edges w_i optionally scaled, to measure the sensitivity to them."""
    om = np.tan(np.pi * f / fs)
    w = [np.tan(np.pi * e / fs) * s for e, s in zip(edges, scale)]
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        u = {"lowpass": lambda: om / w[0], "highpass": lambda: w[0] / om,
             "bandpass": lambda: (om ** 2 - w[0] * w[-1]) / ((w[-1] - w[0]) * om),
             "bandstop": lambda: (w[-1] - w[0]) * om / (om ** 2 - w[0] * w[-1])}[btype]()
        return 1.0 / np.sqrt(1.0 + np.abs(u) ** (2 * n))


def cutoff_terms(btype, fs, edges, n, f):
    """Relative error of |H| caused by scipy computing w = tan(pi fe/fs) in double:
    x = pi fe/fs rounds to x (1 + eps), so tan(x) is off by eps x / (sin x cos x) relative,
    plus 1 eps for tan itself. Sensitivity d ln|H| / d ln w from the ideal formula."""
    out = np.zeros_like(f)
    h0 = ideal_abs(btype, fs, edges, n, f)
    for i, e in enumerate(edges):
        x = np.pi * e / fs
        rel_w = EPS * (1 + x / (np.sin(x) * np.cos(x)))
        sc = [1.0] * len(edges)
        sc[i] = 1 + 1e-7
        with np.errstate(divide="ignore", invalid="ignore"):
            sens = np.abs(np.log(ideal_abs(btype, fs, edges, n, f, sc) / h0)) / 1e-7
        out += 2 * np.nan_to_num(sens, nan=0.0) * rel_w  # 2: margin on the finite difference
    return out


def transform_terms(btype, fs, edges, n):
    """Relative error of |H| from scipy's lp2bp_zpk / lp2bs_zpk: the smaller root of
    q^2 - a q + w0^2 (|a| ~ B/2) is computed as a - sqrt(a^2 - w0^2), which cancels when
    B > 2 w0 (a wide band in the prewarped domain), losing ~eps (B / 2 w0)^2 relative in
    each of the N small poles. Their effect on ln|H| is <= 1 away from the poles; 2 is the
    margin. Ours takes the product of the roots (docs/math.md section 11)."""
    if len(edges) == 1:
        return 0.0
    w1, w2 = (np.tan(np.pi * e / fs) for e in edges)
    r = (w2 - w1) / (2 * np.sqrt(w1 * w2))
    return 2 * n * EPS * max(1.0, r * r)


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


for btype, fs, edges, n in CASES:
    f1, f2 = edges[0], edges[-1]
    grid = freq_grid(fs, edges)
    out = subprocess.run([sys.argv[1], btype, repr(fs), repr(f1), repr(f2), str(n), str(len(grid)),
                          str(NT)], input=" ".join(f"{x:.17g}" for x in grid),
                         check=True, capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        key, *vals = line.split()
        rows.setdefault(key, []).append([float(v) for v in vals])
    tag = f"{btype[0].upper()}{'P' if btype.endswith('pass') else 'S'} fs={fs:g} f={','.join(f'{e:g}' for e in edges)} N={n}"
    wn = edges[0] if len(edges) == 1 else list(edges)
    if rows["status"][0][0] != 0:
        failures += 1
        print(f"FAIL {tag}: status {rows['status']}")
        continue

    sos = np.array([[b0, b1, b2, 1.0, a1, a2] for b0, b1, b2, a1, a2 in rows["sos"]])
    sos_ref = signal.butter(n, wn, btype, fs=fs, output="sos")
    z_ref, p_ref, _ = signal.butter(n, wn, btype, fs=fs, output="zpk")

    # Poles vs scipy's directly computed poles. A conjugate pair moves by
    # |da1 p + da2| / |p - conj(p)| under coefficient errors da (first order);
    # a first-order section by |da1|. Our root formula adds the same order again.
    p = np.array([complex(re, im) for re, im in rows["pole"]])
    zz = np.array([complex(re, im) for re, im in rows["zero"]])
    err_p = match_roots(p, p_ref)
    bound_p = []
    for pk in p:
        s = min(sos, key=lambda s: abs(pk * pk + s[4] * pk + s[5]))  # owning section
        sep = 2 * abs(pk.imag) if s[5] != 0 else 1.0
        bound_p.append(3 * GAMMA * (abs(s[4]) * abs(pk) + abs(s[5]) + 1) / max(sep, 1e-300))
    u_p = check("poles", tag, err_p, np.array(bound_p))
    if btype == "bandstop":
        # On the unit circle at e^{+-j om0}; both sides round cos om0 (~16 eps in ours,
        # checked in test_dsp.c), so the angles agree to ~32 eps / sin om0.
        om0 = np.angle(z_ref[np.argmax(z_ref.imag)])
        if len(zz) != len(p) or np.max(np.abs(np.abs(zz) - 1)) > 4 * EPS:
            failures += 1
            print(f"FAIL {tag}: zeros not on the unit circle")
        check("zeros", tag, match_roots(zz, z_ref), np.full(len(zz), 40 * EPS / np.sin(om0)))
    else:
        # Exact: N at z = +1 for HP and BP, the rest at z = -1; scipy agrees.
        n_p1 = {"lowpass": 0, "highpass": n, "bandpass": n}[btype]
        ok = len(zz) == len(p) and np.all(zz.imag == 0) and np.all(np.abs(zz.real) == 1)
        ok = ok and np.sum(zz.real == 1) == n_p1 and np.sum(np.isclose(z_ref, 1)) == n_p1
        if not ok:
            failures += 1
            print(f"FAIL {tag}: zeros not exactly at +-1 ({n_p1} at +1 expected)")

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
    scipy_terms = cutoff_terms(btype, fs, edges, n, f) + transform_terms(btype, fs, edges, n)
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
        + [e - e * t_e for e in edges] + [e + (fs / 2 - e) * t_e for e in edges]))  # edges
    dense = dense[(dense >= 0) & (dense < fs / 2)]
    _, hd = signal.sosfreqz(sos_ref, worN=dense, fs=fs)
    # |H| is monotonic on each side of the band (BS: of the notch), so the compared region
    # |H| > 1e-5 is one interval (BS: at most two, split by the notch); outside it scipy's
    # own phase is rounding noise near the zeros. Unwrap inside each interval only.
    pre = np.abs(hd) > 1e-5
    idx = np.flatnonzero(pre)
    parts = np.split(idx, np.flatnonzero(np.diff(idx) != 1) + 1)
    assert len(parts) <= (2 if btype == "bandstop" else 1), f"{tag}: |H| > 1e-5 splits"
    phd = np.full(len(dense), np.nan)
    lab = np.full(len(dense), -1)
    for j, q in enumerate(parts):
        phd[q] = np.unwrap(np.angle(hd[q]))
        lab[q] = j
    assert np.nanmax(np.abs(np.diff(phd))) < np.pi / 4, f"{tag}: reference grid too coarse"
    ph_ref = phd[np.searchsorted(dense, f)][sig]
    lab_f = lab[np.searchsorted(dense, f)][sig]
    dph = ph[sig] - ph_ref
    # LP: the interval starts at DC, where both phases are 0, so they must agree exactly.
    # Otherwise the unwrapped reference starts at an arbitrary branch: remove ONE constant
    # multiple of 2 pi per interval (BS: the notch jump of N pi is compared modulo 2 pi);
    # a spurious 2 pi jump inside an interval would still fail. The absolute branch (limits
    # at DC and fs/2, the notch jump) is checked in test_dsp.c.
    if btype != "lowpass":
        for j in range(len(parts)):
            m = lab_f == j
            if np.any(m):
                dph[m] -= 2 * np.pi * np.round(dph[m][0] / (2 * np.pi))
    u_ph = check("phase", tag, np.abs(dph), 2 * (bnd + bnd_ref)[sig])

    # Time domain, arithmetic: same coefficients through scipy's sosfilt. Both run
    # TDF-II; rounding noise accumulates with the noise gain sum|h| of the cascade.
    imp, stp = np.array(rows["time"]).T
    x = np.zeros(NT)
    x[0] = 1.0
    imp_same = signal.sosfilt(sos, x)
    stp_same = signal.sosfilt(sos, np.ones(NT))
    gain = np.sum(np.abs(imp_same))
    u_i = check("h arith", tag, np.max(np.abs(imp - imp_same)), 16 * EPS * len(sos) * gain * gain)
    u_s = check("step arith", tag, np.max(np.abs(stp - stp_same)),
                16 * EPS * len(sos) * gain * gain * max(1.0, np.max(np.abs(stp_same))))
    # Time domain, design: |dh[n]| <= mean over w of |dH|  (inverse DTFT). scipy's design is
    # filtered in long double: its own double-precision sosfilt adds noise that depends on
    # its section pairing (3e-11 for BS f=23000,23999 N=6, 25x our arithmetic term).
    imp_ref = sosfilt_ld(sos_ref, x).astype(float)
    _, hw = signal.sosfreqz(sos_ref, worN=8192, fs=fs)
    w = np.linspace(0, fs / 2, 8192, endpoint=False)
    u_id = check("h design", tag, np.max(np.abs(imp - imp_ref)),
                 np.mean((2 * (section_terms(sos, w, fs) + section_terms(sos_ref, w, fs))
                          + cutoff_terms(btype, fs, edges, n, w)
                          + transform_terms(btype, fs, edges, n)) * np.abs(hw))
                 + 16 * EPS * len(sos) * gain * gain)
    print(f"{tag:30s} used: poles {u_p:.1e} H {u_h:.1e} Harith {u_e:.1e} dB {u_db:.1e} "
          f"phase {u_ph:.1e} h {u_i:.1e} step {u_s:.1e} hdesign {u_id:.1e}")

print("max fraction of bound used:", {k: f"{v:.2e}" for k, v in usage_max.items()})
print(f"{failures} failure(s), scipy {__import__('scipy').__version__}")
sys.exit(1 if failures else 0)

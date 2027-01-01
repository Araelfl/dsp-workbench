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
# (btype, fs, edges, prototype order)
CASES = [(t, fs, (fc,), n) for t in ("lowpass", "highpass") for fs, fc, n in LP_HP]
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
        u = {"lowpass": lambda: om / w[0], "highpass": lambda: w[0] / om}[btype]()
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
    # Zeros are exact: at z = -1 (LP) or z = +1 (HP), where scipy puts them too.
    zexp = {"lowpass": -1.0, "highpass": 1.0}[btype]
    if not (np.all(zz == zexp) and len(zz) == len(p) and np.allclose(z_ref, zexp)):
        failures += 1
        print(f"FAIL {tag}: zeros not exactly at {zexp:+g}")

    f, db, ph = np.array(rows["freq"]).T
    h = 10.0 ** (db / 20.0) * np.exp(1j * ph)
    _, h_ref = signal.sosfreqz(sos_ref, worN=f, fs=fs)      # scipy design, scipy evaluation
    _, h_same = signal.sosfreqz(sos, worN=f, fs=fs)         # our design, scipy evaluation
    bnd = section_terms(sos, f, fs)
    # The engine reports |H| below -400 dB as -400 dB (DSPW_DB_FLOOR): compare above it.
    live = db > -400.0
    # design: two independent roundings of the same ideal filter -> 2 B(f) |H|,
    # plus the evaluation error of each side (< B(f) |H| each), plus scipy's cutoff error.
    bnd_d = 4 * bnd + cutoff_terms(btype, fs, edges, n, f)
    u_h = check("H design", tag, np.abs(h - h_ref)[live], (bnd_d * np.abs(h_ref))[live])
    # arithmetic: same coefficients, so only evaluation errors (scipy's naive one dominates).
    u_e = check("H arith", tag, np.abs(h - h_same)[live], 2 * (bnd * np.abs(h_same))[live])
    sig = np.abs(h_ref) > 1e-5  # dB and phase are compared where the response is not negligible
    u_db = check("dB", tag, np.abs(db[sig] - 20 * np.log10(np.abs(h_ref[sig]))),
                 8.6859 * bnd_d[sig])
    # Reference phase: np.unwrap on a grid dense enough that scipy's phase moves < pi/4
    # between neighbours (asserted), sampled at our frequencies. Unwrapping on our coarse
    # grid would itself be ambiguous where the transition band falls between points.
    dense = np.unique(np.concatenate([
        f, np.linspace(0, fs / 2, 200001, endpoint=False),
        np.geomspace(f1 * 1e-4, fs / 2 * (1 - 1e-12), 200000),          # dense near DC
        fs / 2 - np.geomspace(fs / 2 * 1e-12, fs / 2 - f1 * 1e-4, 200000)]))  # near Nyquist
    _, hd = signal.sosfreqz(sos_ref, worN=dense, fs=fs)
    # |H| is monotonic on each side of the band, so the compared region |H| > 1e-5 is one
    # interval; outside it scipy's own phase is rounding noise near the zeros. Unwrap only
    # inside it.
    pre = np.abs(hd) > 1e-5
    phd = np.full(len(dense), np.nan)
    phd[pre] = np.unwrap(np.angle(hd[pre]))
    assert np.all(np.diff(np.flatnonzero(pre)) == 1), f"{tag}: |H| > 1e-5 is not one interval"
    assert np.max(np.abs(np.diff(phd[pre]))) < np.pi / 4, f"{tag}: reference grid too coarse"
    ph_ref = phd[np.searchsorted(dense, f)]
    dph = ph[sig] - ph_ref[sig]
    # LP: the interval starts at DC, where both phases are 0, so they must agree exactly.
    # Otherwise the unwrapped reference starts at an arbitrary branch: remove ONE constant
    # multiple of 2 pi; a spurious 2 pi jump inside the band would still fail. The absolute
    # branch (limits at DC and fs/2) is checked in test_dsp.c.
    if btype != "lowpass":
        dph -= 2 * np.pi * np.round(dph[0] / (2 * np.pi))
    u_ph = check("phase", tag, np.abs(dph), 4 * bnd[sig])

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
    # Time domain, design: |dh[n]| <= mean over w of |dH|  (inverse DTFT).
    imp_ref = signal.sosfilt(sos_ref, x)
    _, hw = signal.sosfreqz(sos_ref, worN=8192, fs=fs)
    w = np.linspace(0, fs / 2, 8192, endpoint=False)
    u_id = check("h design", tag, np.max(np.abs(imp - imp_ref)),
                 np.mean(4 * section_terms(sos, w, fs) * np.abs(hw)) + 16 * EPS * len(sos) * gain * gain)
    print(f"{tag:30s} used: poles {u_p:.1e} H {u_h:.1e} Harith {u_e:.1e} dB {u_db:.1e} "
          f"phase {u_ph:.1e} h {u_i:.1e} step {u_s:.1e} hdesign {u_id:.1e}")

print("max fraction of bound used:", {k: f"{v:.2e}" for k, v in usage_max.items()})
print(f"{failures} failure(s), scipy {__import__('scipy').__version__}")
sys.exit(1 if failures else 0)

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
# very low cutoff, maximum order, non-audio scales.
CASES = [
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
NF, NT = 2048, 4096
failures = 0
usage_max = {}


def check(name, tag, err, bound):
    """err, bound: arrays (or scalars) of the same shape; fail where err > bound."""
    global failures
    err, bound = np.atleast_1d(err), np.atleast_1d(bound)
    u = float(np.max(err / bound))
    usage_max[name] = max(usage_max.get(name, 0.0), u)
    if u > 1.0:
        failures += 1
        i = int(np.argmax(err / bound))
        print(f"FAIL {tag}: {name} error {err[i]:.3e} > bound {bound[i]:.3e}")
    return u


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


for fs, fc, n in CASES:
    out = subprocess.run([sys.argv[1], repr(fs), repr(fc), str(n), str(NF), str(NT)],
                         check=True, capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        key, *vals = line.split()
        rows.setdefault(key, []).append([float(v) for v in vals])
    tag = f"fs={fs:g} fc={fc:g} N={n}"
    if rows["status"][0][0] != 0:
        failures += 1
        print(f"FAIL {tag}: status {rows['status']}")
        continue

    sos = np.array([[b0, b1, b2, 1.0, a1, a2] for b0, b1, b2, a1, a2 in rows["sos"]])
    sos_ref = signal.butter(n, fc, fs=fs, output="sos")
    z_ref, p_ref, _ = signal.butter(n, fc, fs=fs, output="zpk")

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
    if not (np.all(zz == -1.0) and len(zz) == n and np.allclose(z_ref, -1.0)):
        failures += 1
        print(f"FAIL {tag}: zeros not exactly at -1")

    f, db, ph = np.array(rows["freq"]).T
    h = 10.0 ** (db / 20.0) * np.exp(1j * ph)
    _, h_ref = signal.sosfreqz(sos_ref, worN=f, fs=fs)      # scipy design, scipy evaluation
    _, h_same = signal.sosfreqz(sos, worN=f, fs=fs)         # our design, scipy evaluation
    bnd = section_terms(sos, f, fs)
    # The engine reports |H| below -400 dB as -400 dB (DSPW_DB_FLOOR): compare above it.
    live = db > -400.0
    # design: two independent roundings of the same ideal filter -> 2 B(f) |H|,
    # plus the evaluation error of each side (< B(f) |H| each).
    u_h = check("H design", tag, np.abs(h - h_ref)[live], 4 * (bnd * np.abs(h_ref))[live])
    # arithmetic: same coefficients, so only evaluation errors (scipy's naive one dominates).
    u_e = check("H arith", tag, np.abs(h - h_same)[live], 2 * (bnd * np.abs(h_same))[live])
    sig = np.abs(h_ref) > 1e-5  # dB and phase are compared where the response is not negligible
    u_db = check("dB", tag, np.abs(db[sig] - 20 * np.log10(np.abs(h_ref[sig]))),
                 8.6859 * 4 * bnd[sig])
    # Reference phase: np.unwrap on a grid dense enough that scipy's phase moves < pi/4
    # between neighbours (asserted), sampled at our frequencies. Unwrapping on our coarse
    # grid would itself be ambiguous where the transition band falls between points.
    dense = np.unique(np.concatenate([
        f, np.linspace(0, fs / 2, 200001, endpoint=False),
        np.geomspace(fc * 1e-4, fs / 2 * (1 - 1e-12), 200000),          # dense near DC
        fs / 2 - np.geomspace(fs / 2 * 1e-12, fs / 2 - fc * 1e-4, 200000)]))  # near Nyquist
    _, hd = signal.sosfreqz(sos_ref, worN=dense, fs=fs)
    phd = np.unwrap(np.angle(hd))
    # |H| is monotonic, so the compared region |H| > 1e-5 is a prefix of the band; beyond
    # it scipy's own phase is rounding noise near the zeros at z = -1.
    pre = np.abs(hd) > 1e-5
    assert np.max(np.abs(np.diff(phd[pre]))) < np.pi / 4, f"{tag}: reference grid too coarse"
    ph_ref = phd[np.searchsorted(dense, f)]
    u_ph = check("phase", tag, np.abs(ph[sig] - ph_ref[sig]), 4 * bnd[sig])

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

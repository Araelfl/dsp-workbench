#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reference test: compare the C engine (via ref_dump) with scipy.signal.

scipy is used only here, as an independent implementation. Exit 77 (CTest SKIP)
when numpy/scipy are not installed.
Usage: reference_scipy.py /path/to/ref_dump
"""
import subprocess
import sys

try:
    import numpy as np
    from scipy import signal
except ImportError as e:
    print(f"SKIP: {e}")
    sys.exit(77)

# (fs, fc, order): typical audio, odd/even, fc = fs/4 (w = 1), near Nyquist,
# very low cutoff, maximum order, non-audio scales.
CASES = [
    (48000.0, 1000.0, n) for n in range(1, 11)
] + [
    (44100.0, 11025.0, 5),
    (48000.0, 23900.0, 4),
    (48000.0, 23999.0, 8),
    (48000.0, 10.0, 2),
    (48000.0, 10.0, 6),
    (1000.0, 1.0, 4),
    (1.0, 0.2, 32),
    (2e9, 3.3e8, 9),
]
NF, NT = 2048, 4096
failures = 0


def check(ok, msg):
    global failures
    if not ok:
        failures += 1
        print("FAIL:", msg)


def match_roots(a, b):
    """Max distance after greedy nearest-neighbour matching (multiset compare)."""
    b = list(b)
    worst = 0.0
    for x in a:
        i = int(np.argmin([abs(x - y) for y in b]))
        worst = max(worst, abs(x - b.pop(i)))
    return worst


for fs, fc, n in CASES:
    out = subprocess.run([sys.argv[1], repr(fs), repr(fc), str(n), str(NF), str(NT)],
                         check=True, capture_output=True, text=True).stdout
    rows = {}
    for line in out.splitlines():
        key, *vals = line.split()
        rows.setdefault(key, []).append([float(v) for v in vals])
    tag = f"fs={fs:g} fc={fc:g} N={n}"
    check(rows["status"][0][0] == 0, f"{tag}: status {rows['status']}")
    if rows["status"][0][0] != 0:
        continue

    sos = np.array([[b0, b1, b2, 1.0, a1, a2] for b0, b1, b2, a1, a2 in rows["sos"]])
    z_ref, p_ref, k_ref = signal.butter(n, fc, fs=fs, output="zpk")
    sos_ref = signal.butter(n, fc, fs=fs, output="sos")

    # Poles: compared with scipy's directly computed (not coefficient-derived) poles.
    # Poles clustered near z = 1 are ill-conditioned functions of the coefficients
    # (docs/math.md, section 9): the tolerance scales with sqrt(eps)/distance to 1.
    p = np.array([complex(re, im) for re, im in rows["pole"]])
    zz = np.array([complex(re, im) for re, im in rows["zero"]])
    cond = 1.0 / max(np.min(np.abs(1.0 - p_ref)), 1e-300)
    p_tol = max(1e-12, 1e-14 * cond ** 2)
    err_p = match_roots(p, p_ref)
    check(err_p <= p_tol, f"{tag}: pole error {err_p:.3e} > {p_tol:.3e}")
    check(np.all(zz == -1.0), f"{tag}: zeros not exactly at -1")
    check(len(z_ref) == n and np.allclose(z_ref, -1.0), f"{tag}: scipy zeros")

    # Frequency response: compare complex H, so phase unwrapping cannot hide errors.
    f, db, ph = np.array(rows["freq"]).T
    _, h_ref = signal.sosfreqz(sos_ref, worN=f, fs=fs)
    h = 10.0 ** (db / 20.0) * np.exp(1j * ph)
    err_h = np.max(np.abs(h - h_ref))
    check(err_h < 1e-9, f"{tag}: |H - H_ref| max {err_h:.3e}")
    # dB agreement where the response is not negligible.
    sig = np.abs(h_ref) > 1e-5
    err_db = np.max(np.abs(db[sig] - 20 * np.log10(np.abs(h_ref[sig]))))
    check(err_db < 1e-6, f"{tag}: dB error {err_db:.3e}")
    # Unwrapped phase vs numpy unwrap of scipy (only where |H| is not tiny).
    ph_ref = np.unwrap(np.angle(h_ref))
    err_ph = np.max(np.abs(ph[sig] - ph_ref[sig]))
    check(err_ph < 1e-6, f"{tag}: phase error {err_ph:.3e} rad")
    # Our SOS evaluated by scipy equals scipy's own design (coefficient-level check).
    _, h_ours_by_scipy = signal.sosfreqz(sos, worN=f, fs=fs)
    check(np.max(np.abs(h_ours_by_scipy - h_ref)) < 1e-9, f"{tag}: SOS evaluated by scipy")

    # Time domain.
    imp, stp = np.array(rows["time"]).T
    x = np.zeros(NT)
    x[0] = 1.0
    imp_ref = signal.sosfilt(sos_ref, x)
    stp_ref = signal.sosfilt(sos_ref, np.ones(NT))
    err_i = np.max(np.abs(imp - imp_ref))
    err_s = np.max(np.abs(stp - stp_ref))
    check(err_i < 1e-10, f"{tag}: impulse error {err_i:.3e}")
    check(err_s < 1e-9, f"{tag}: step error {err_s:.3e}")
    print(f"{tag:32s} poles {err_p:.1e}  H {err_h:.1e}  dB {err_db:.1e}  "
          f"phase {err_ph:.1e}  h {err_i:.1e}  step {err_s:.1e}")

print(f"{failures} failure(s), scipy {__import__('scipy').__version__}")
sys.exit(1 if failures else 0)

# Validation record

Results actually observed on the development machine. Anything not run is
marked **not run**.

Environment: Linux Mint 27 (x86_64), GCC 15.2.0, Clang 21.1.8, CMake 4.2.3,
Ninja 1.13.2, Qt 6.10.2, Python 3.14.4, numpy 2.3.5. Date: 2026-12-30.

## Builds

| Configuration | Compiler | Warnings | Tests |
|---|---|---|---|
| Debug (`debug` preset) | GCC 15.2 | 0 | `dsp_unit` pass, `gui_smoke` pass |
| Release (`release` preset) | GCC 15.2 | 0 | `dsp_unit` pass, `gui_smoke` pass |
| ASan + UBSan (`asan` preset, `-fno-sanitize-recover=all`, LeakSanitizer on) | GCC 15.2 | 0 | `dsp_unit` pass, `gui_smoke` pass, no sanitizer reports |
| Release, engine only (`DSPW_BUILD_GUI=OFF`) | Clang 21.1 | 0 | `dsp_unit` pass |

The engine is compiled with `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wdouble-promotion`.
The full C++ build with Clang was not run: this machine's `clang++` cannot find a
matching `libstdc++` development package.

## Engine unit tests (`dsp_unit`)

* Invalid arguments: NULL, fs ∈ {0, −1, NaN, ±∞}, fc ∈ {0, −0, −1, fs/2, > fs/2, NaN, ∞},
  N ∈ {0, −1, 33, 1000} all return the documented status codes.
* For every N = 1…32 and fc/fs ∈ {10⁻⁴, 10⁻³, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999}
  (320 designs): status OK, stable, DC = 0 dB and |H(fc)| = −3.0103 dB within
  the conditioning tolerance of math.md §9, magnitude monotonically non-increasing on
  4096 points, N poles inside the unit circle, N zeros bit-exactly at −1.
* fs invariance: (fs = 1, fc = 0.1) and (fs = 10⁹, fc = 10⁸) give identical coefficients (to 10⁻¹⁴).
* Time domain (N = 6, fc/fs = 0.1, 8192 samples): Σh = 1 to 10⁻¹², step response equal to the
  cumulative impulse response to 10⁻¹², final step value 1 to 10⁻¹²; block-wise and in-place
  processing bit-identical to one-shot processing.
* Extremes (N = 1 and N = 32, fc one ulp below fs/2, at fs/2·(1 − 10⁻¹²/10⁻⁹/10⁻⁶), and at fc/fs =
  10⁻¹⁵/10⁻¹²/10⁻⁹/DBL_MIN): every case returns either OK with finite coefficients and
  max|p| < 1, or `DSPW_E_UNSTABLE`. No NaN appears. Observed:
  N = 1 is OK for all cases except fc = DBL_MIN; N = 32 is OK only at fs/2·(1 − 10⁻⁶).

## Near-Nyquist accuracy of the frequency response

The response of the stored coefficients was compared with an 80-bit `long double`
evaluation (scratch program, not part of the suite):

| fc/fs | N | long double | engine (before §5 rewrite) | engine (current) |
|---|---|---|---|---|
| 0.4999999792 | 8 | −3.014552 dB | −2.867504 dB | −3.014558 dB |
| 0.4999999792 | 2 | −3.010309 dB | −2.973097 dB | −3.010310 dB |
| 0.4999791667 | 8 | −3.010300 dB | −3.010300 dB | −3.010300 dB |

The remaining 0.004 dB gap to the ideal −3.0103 dB in the first row is coefficient
quantisation of the realised filter, not evaluation error.

## Stability thresholds

Measured by bisection (math.md §9). With N ≥ 2, designs closer than about 3·10⁻⁹·fs
to DC or to Nyquist are rejected as `DSPW_E_UNSTABLE`.

## Reference test against scipy (`dsp_reference_scipy`)

**Not run.** `python3-scipy` was not installed on the machine (installation needs
`sudo`). The test reports SKIPPED (exit code 77). After `sudo apt install python3-scipy`,
run `ctest --preset release -R scipy --output-on-failure`. It compares 18 designs
(N = 1…10 at 1 kHz/48 kHz, fc = fs/4, near Nyquist, 10 Hz at 48 kHz, N = 32, fs = 2 GHz)
on poles, complex frequency response, dB, unwrapped phase, impulse and step responses.

## GUI

* `gui_smoke` (offscreen) drives the real `MainWindow` through 7 designs, including
  near-Nyquist, N = 32, an unstable realisation and fc above Nyquist (clamped by the
  spin box). It checks the reported status and saves `gui_*.png` in `build/*/tests/`.
  The screenshots were inspected: axes, units, legends and stability status are correct,
  phase tends to −N·90° at Nyquist (−360° for N = 4, −2880° for N = 32).
* The whole 7-case smoke test, including 4 screenshots saved as PNG, runs in 0.2–0.3 s (Release).
* `dsp-workbench` was started on the X11 desktop (Release build), ran for 5 s without
  any warning or crash and was closed by `timeout`. **Not done:** interactive use with
  mouse and keyboard by a person.

## Issues found and fixed during validation

1. Frequency-response evaluation lost up to 0.15 dB near Nyquist (cancellation in
   `1 + a₁ cos ω + a₂ cos 2ω`). Replaced by the half-angle form (math.md §5).
2. The stability test `|a₁| < 1 + a₂` rounded at the boundary. It now uses `|a₁| − a₂ < 1`
   (exact subtraction).
3. The plot's tick labels for subnormal data asked for about 320 decimals and the plot
   disappeared. The format now switches to significant digits.
4. Dense, wide-pen polylines took seconds to render (8.5 s for the smoke test). The plots now use a 1 px cosmetic pen (0.2 s for the whole test).
5. The time-response length `int(ceil(…))` could overflow `int` (undefined behaviour) for
   poles extremely close to 1. It is now clamped in `double` before conversion.
6. A linear frequency grid could not resolve the transition band at small fc/fs, which also
   broke phase unwrapping. It is now merged with a log grid starting at fc/1000.

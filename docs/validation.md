# Validation record

Results actually observed on the development machine. Anything not run is
marked **not run**.

Environment: Linux Mint 27 (x86_64), GCC 15.2.0, Clang 21.1.8, CMake 4.2.3,
Ninja 1.13.2, Qt 6.10.2, Python 3.14.4, numpy 2.3.5, scipy 1.16.3. Date: 2026-12-30.

## Builds

| Configuration | Compiler | Warnings | Tests |
|---|---|---|---|
| Debug (`debug` preset) | GCC 15.2 | 0 | `dsp_unit`, `dsp_reference_scipy`, `gui_smoke` pass |
| Release (`release` preset) | GCC 15.2 | 0 | `dsp_unit`, `dsp_reference_scipy`, `gui_smoke` pass |
| ASan + UBSan + float-cast-overflow (`asan` preset, `-fno-sanitize-recover=all`, LeakSanitizer on) | GCC 15.2 | 0 | all three pass, no sanitizer reports |
| Release, engine only (`DSPW_BUILD_GUI=OFF`) | Clang 21.1 | 0 | `dsp_unit`, `dsp_reference_scipy` pass |

The engine is compiled with `-Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wdouble-promotion`.
The full C++ build with Clang was not run: this machine's `clang++` cannot find a
matching `libstdc++` development package.

## Engine unit tests (`dsp_unit`)

Tolerances are per-design, per-frequency first-order error bounds (math.md §9,
"Test tolerances"). The fraction of each bound actually used is printed at the end of the run.

* Invalid arguments: NULL, fs ∈ {0, −1, NaN, ±∞}, fc ∈ {0, −0, −1, fs/2, > fs/2, NaN, ∞},
  N ∈ {0, −1, 33, 1000} all return the documented status codes.
* 320 designs (N = 1…32 × fc/fs ∈ {10⁻⁴, 10⁻³, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999}):
  * the realised magnitude matches the ideal prewarped Butterworth at 4097 frequencies,
    including DC and fc, within B(f). Up to **62%** of B(f) is used;
  * the magnitude is monotonic within B(f);
  * N poles lie strictly inside the unit circle, each with polynomial residual ≤ 8ε·scale;
  * N zeros are bit-exactly at −1.
* Evaluator vs `long double` (9 cutoffs from 10⁻⁶ to ½ − 2·10⁻⁸, N ∈ {1, 2, 3, 8, 32}, 9 probe
  frequencies each, up to ½ − 5·10⁻¹⁰): dB and phase stay within the forward-error bound
  16ε·T/|P|. Up to **30%** of the bound is used.
* Phase: the unwrapped phase reaches −N·90° at fs/2·(1 − 10⁻⁹) within 10⁻⁶·N rad for
  N = 1…32 and fc/fs ∈ {10⁻³, 0.1, 0.4}. The phase at each point is the same whether
  evaluated alone or inside a 16-point grid. z⁻⁸ gives exactly −8ω on a 9-point grid.
* Stability boundary: a₁ = ∓1.75, a₂ = 0.75 + 2⁻⁵³ are stable; a₂ = 0.75 and a₂ = 1 are not.
* fs invariance: (fs = 1, fc = 0.1) and (fs = 10⁹, fc = 10⁸) give bit-identical coefficients.
* Time domain (N = 6, fc/fs = 0.1, 8192 samples): Σh = 1, s[n] = Σh[m] and s[∞] = 1, each
  to 10⁻¹² (observed 2·10⁻¹⁵). Block-wise and in-place processing are bit-identical.
* Extremes (N = 1 and N = 32, fc one ulp below fs/2, at fs/2·(1 − 10⁻¹²/10⁻⁹/10⁻⁶), and at
  fc/fs = 10⁻¹⁵/10⁻¹²/10⁻⁹/DBL_MIN): every case returns either OK with finite coefficients
  and max|p| < 1, or `DSPW_E_UNSTABLE`. No NaN appears.

## Reference test against scipy (`dsp_reference_scipy`)

21 designs: N = 1…10 at 1 kHz/48 kHz, fc = fs/4, fc = 23.9/23.999/23.999999 kHz at
48 kHz, 10 Hz and 0.1 Hz at 48 kHz, N = 32 at fc/fs = 0.2 and 10⁻³, fs = 2 GHz.
All pass. The table shows the largest fraction of each bound used:

| Check | What is compared | Max fraction used |
|---|---|---|
| poles | ours (from stored coefficients) vs `butter(output="zpk")`; bound = first-order pole sensitivity | 6.5·10⁻² |
| H design | our complex H vs `sosfreqz` of scipy's design | 1.6·10⁻¹ |
| H arith | our complex H vs `sosfreqz` of **our** coefficients | 3.1·10⁻¹ |
| dB | where \|H\| > 10⁻⁵ | 9.2·10⁻² |
| phase | vs `np.unwrap` on a dense grid (asserted steps < π/4), sampled at our frequencies | 4.5·10⁻² |
| h, step arith | ours vs `sosfilt` on our coefficients | 0 (bit-identical) |
| h design | ours vs `sosfilt` of scipy's design; bound = mean \|ΔH\| | 8.5·10⁻³ |

Before this revision the reference test used fixed tolerances (1e-9 on H, 1e-6 dB,
1e-6 rad, pole 1e-12 or 1e-14·cond²). The first run with scipy failed one case (poles at
fc = 23.999 kHz), because the pole tolerance only accounted for clustering near z = 1. The
dB and phase tolerances were about 10⁶ times larger than the error of well-conditioned
designs, so they could have hidden real defects.

## Mutation check of the tests

Each defect below was reintroduced into a copy of the sources, rebuilt and tested
(scratch harness, not part of the suite).

| Mutation | `dsp_unit` | `dsp_reference_scipy` | `gui_smoke` |
|---|---|---|---|
| old cos(ω)-based evaluator (issue 1) | 505 checks fail | 0 (scipy is naive too) | – |
| old stability test `\|a₁\| < 1 + a₂` (issue 2) | 2 | 0 | – |
| old phase unwrapping (issue 7) | 30 | 2 | – |
| no prewarping | 320 | 101 | – |
| a₁ × (1 + 10⁻¹³) | 281 | 53 | – |
| a₂ × (1 − 10⁻¹⁴) | 275 | 0 | – |
| g × (1 + 10⁻¹²) | 269 | 25 | – |
| pole angle + 10⁻⁹ | 191 | 55 | – |
| DF2T a₂ term × (1 + 10⁻¹²) | 2 | 33 | – |
| root formula Im × (1 + 10⁻¹²) | 1724 | 9 | – |
| wide pen 1.4 px (issue 4) | – | – | 2 fail (47.8 s render) |
| old tick-label format (issue 3) | – | – | 1 fail (0 pixels drawn) |
| `int` cast before clamp (issue 5) | – | – | 1 fail |
| linear frequency grid only (issue 6) | – | – | 1 fail (6 points in band) |

## Phase at Nyquist: −360° vs −2880°

Question raised in review: was −2880° attributed to an order-4 filter? Neither the
report nor the implementation had that error. This document stated −360° for N = 4
and −2880° for N = 32, which is the `gui_order32.png` case (fs = 1, fc = 0.001, N = 32).
Verified values:

| N | engine, f = fs/2·(1 − 10⁻⁹) | scipy (`np.unwrap` on a dense grid) | −N·90° |
|---|---|---|---|
| 4 | −360.000000° | −360.000° | −360° |
| 32 | −2880.000000° | −2880.000° | −2880° |

The limit is −N·90° for every N = 1…32 and is now a unit test (`test_phase_limit`).

## Near-Nyquist accuracy of the frequency response

| fc/fs | N | engine 0.1.0 before the §5 rewrite | engine (current) |
|---|---|---|---|
| 0.4999999792 | 8 | −2.867504 dB | −3.014558 dB |
| 0.4999999792 | 2 | −2.973097 dB | −3.010310 dB |

The difference from −3.0103 dB in the first row is coefficient quantisation of the
realised filter. The first comparison used a naive `long double` evaluation
(−3.014552 dB), which was itself off by about 5·10⁻⁶ dB there. The suite now uses
`long double` in the half-angle form.

## Stability thresholds

Measured by bisection (math.md §9). With N ≥ 2, designs closer than about 3·10⁻⁹·fs
to DC or to Nyquist are rejected as `DSPW_E_UNSTABLE`.

## GUI

* `gui_smoke` (offscreen) drives the real `MainWindow` through 8 designs (near Nyquist,
  N = 32, an unstable realisation, fc above Nyquist clamped by the spin box, and max|p| = 1 − 6·10⁻¹²).
  It checks the summary text, bounds the render time of each frame (< 1.5 s; the slowest
  observed is 0.42 s under ASan), checks that a plot of subnormal data draws, and checks
  the frequency-grid resolution. Screenshots `gui_*.png` are saved in `build/*/tests/`.
* `dsp-workbench` was started on the X11 desktop (0.1.0 Release build) and ran for 5 s
  without warnings. **Not done:** interactive use with mouse and keyboard by a person.

## Issues found and fixed

1. Frequency-response evaluation lost up to 0.15 dB near Nyquist (cancellation in
   `1 + a₁ cos ω + a₂ cos 2ω`). Replaced by the half-angle form (math.md §5).
2. The stability test `|a₁| < 1 + a₂` reported some stable sections at the boundary as
   unstable, because `1 + a₂` rounds. It now uses `|a₁| − a₂ < 1`. Neither form can call
   an unstable section stable.
3. The plot's tick labels for subnormal data asked for about 320 decimals and the plot
   disappeared. The format now switches to significant digits.
4. Dense, wide-pen polylines took seconds to render. The plots now use a 1 px cosmetic pen.
5. The time-response length `int(ceil(…))` could overflow `int` (undefined behaviour) for
   poles extremely close to 1. It is now clamped in `double` before conversion.
   `float-cast-overflow` was added to the sanitizer preset; it is not part of `-fsanitize=undefined`.
6. A linear frequency grid alone could not resolve the transition band at small fc/fs.
   It is now merged with a log grid starting at fc/1000.
7. *(this revision)* `dspw_freqz` unwrapped a phase that the half-angle form already
   delivers continuously. On coarse grids this inserted false 2π jumps (2π at fc = 10 Hz,
   fs = 48 kHz, N = 6 on a 2048-point grid; 10π for N = 32 at fc/fs = 10⁻³). The unwrapping
   was removed, and the phase no longer depends on the grid. The old reference test missed
   this because `np.unwrap` on the same coarse grid makes the same mistake.
8. *(this revision)* The test tolerances were replaced by conditioning-based bounds (see above).

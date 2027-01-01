# Validation record

Results actually observed on the development machine. Anything not run is
marked **not run**.

Environment: Linux Mint 27 (x86_64), GCC 15.2.0, Clang 21.1.8, CMake 4.2.3,
Ninja 1.13.2, Qt 6.10.2, Python 3.14.4, numpy 2.3.5, scipy 1.16.3. Date: 2026-12-30;
builds, tests and the 0.2.0 and 0.3.0 sections below run on 2027-01-01.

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

## Version 0.3.0: Chebyshev type I and II

Equations, gain normalisation and limits: math.md §13. Counts are from the release build.
Debug, asan and the Clang engine-only build give the same results (see Builds). The
Butterworth checks are unchanged and give the same fractions of their bounds as in 0.2.0.

**Unit tests (`dsp_unit`).**

* 1428 designs, all `DSPW_OK`:
  * LP and HP: N ∈ {1…8, 11, 16, 32} × f1/fs ∈ {10⁻³, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499};
  * BP and BS: N ∈ {1, 2, 3, 4, 5, 8, 16} × 6 bands (0.1–0.2, 1 % relative width
    0.01–0.0101, fs/4 ± 10⁻⁵, 10⁻³–0.4, 0.2–0.3, 0.45–0.499);
  * each with Rp ∈ {0.01, 0.5, 3} dB (type I) and Rs ∈ {20, 40, 80} dB (type II).

  For each design:
  * Magnitude vs the ideal `1/(1 + e² T_N(u)²)` or `1/(1 + e²/T_N(1/u)²)`, in long double,
    on 4096 + 4 frequencies (edges, f0, passband reference). The bound is math.md §13.
    Largest fraction used:

    | | LP | HP | BP | BS |
    |---|---|---|---|---|
    | Chebyshev I | 32% | 31% | 20% | 16% |
    | Chebyshev II | 30% | 28% | 22% | 10% |

  * The ideal is exactly −r dB at f1 and f2 (10⁻¹² relative).
  * Ripple and attenuation by region, within the bound:
    * type I: passband in [−Rp, 0] dB, beyond the edges ≤ −Rp;
    * type II: stopband ≤ −Rs, the rest in [−Rs, 0] dB.
  * Gain at the passband reference (DC, Nyquist or f0): type I 0 dB for odd N and −Rp for
    even N; type II 0 dB. The phase there is 0 mod 2π.
  * Stability (max|p| < 1) and pole residuals.
  * Zeros: the expected counts exactly at +1 and −1, bit for bit. The rest lie on the
    unit circle within 4ε, at the angles expected from the long-double design within
    ε(16/sin ω + 8). Up to **39%** used.
* Invalid arguments, both families: r ∈ {0, −0, −1, NaN, ±∞} → `DSPW_E_RIPPLE`; type −1
  and 4 → `DSPW_E_TYPE`; NULL, fs, fc = fs/2, f1 > f2, f2 = fs/2, N ∈ {0, 33}, band N = 17
  → the documented codes; LP ignores f2 = NaN.
* Time domain: Σh = s[∞] = the realised H(1) for both families × 4 types × N ∈ {3, 4}.
  This includes H(1) = 10^{−Rp/20} for type I LP and BS of even order.
* Evaluator vs long double: 32 Chebyshev designs (high-Q poles, zeros on the circle),
  65 probes each, within the 0.2.0 bound.
* Extremes: edges one ulp from fs/2, at 10⁻¹²·fs, band one ulp wide; r from 10⁻¹² to
  300 dB; N = 1 and 16. 224 designs: 94 OK with finite coefficients and max|p| < 1, and
  130 `DSPW_E_UNSTABLE`. No NaN.

**Issue found by the tests.** A type I band-pass with Rp = 10⁻¹² dB (f1 = 0.1,
f2 ≈ fs/2) returned `DSPW_OK`. The stored section passed the stability triangle, but its
real pole, 10⁻²² from −1, was computed as exactly −1. Both families now also require the
computed max|p| < 1 (math.md §13). No Butterworth result changed.

**Test changes diagnosed against the long-double ideal.**

1. The ideal's `T_N` was first evaluated as `cos(N acos x)`. For odd type II near Nyquist
   (x ≈ 10⁻⁶) it carried 10⁻¹³ relative error, and 15 LP/HP/BP cases exceeded the bound by
   1.01–1.19×. It is now evaluated in product form (math.md §13). The engine was correct.

**scipy (`dsp_reference_scipy`).** 152 designs: the 72 Butterworth ones of 0.2.0 plus 80
Chebyshev ones, all of which pass:
* LP/HP: N ∈ {1, 2, 3, 4, 7, 8} at 1 kHz/48 kHz, 23.9 and 23.999 kHz, 10 Hz, N = 32 at
  fc/fs = 0.2, N = 16 at 10⁻³;
* bands: 1–2 kHz for N ∈ {1, 2, 3, 6}, 10–12 Hz, 100 Hz–20 kHz, 23–23.999 kHz,
  0.01–0.0101 and 0.2–0.3 (N = 16);
* each with Rp ∈ {0.1, 1, 3} (cheby1) or Rs ∈ {20, 40, 80} (cheby2), rotated over the
  cases.

Largest fraction of each bound:

| Check | C1 LP | C1 HP | C1 BP | C1 BS | C2 LP | C2 HP | C2 BP | C2 BS |
|---|---|---|---|---|---|---|---|---|
| poles | 4.3·10⁻² | 4.6·10⁻² | 6.9·10⁻² | 4.7·10⁻² | 4.8·10⁻² | 5.3·10⁻² | 3.0·10⁻² | 2.9·10⁻¹ |
| zeros (unit circle) | exact | exact | exact | ≤ 4.0·10⁻² | ≤ 4.0·10⁻² | ≤ 4.0·10⁻² | ≤ 4.0·10⁻² | ≤ 4.0·10⁻² |
| H design | 1.7·10⁻¹ | 1.6·10⁻¹ | 8.6·10⁻² | 1.1·10⁻¹ | 1.3·10⁻¹ | 1.3·10⁻¹ | 2.0·10⁻¹ | 2.5·10⁻¹ |
| H arith | 3.5·10⁻¹ | 1.6·10⁻¹ | 3.3·10⁻¹ | 1.1·10⁻¹ | 1.7·10⁻¹ | 1.1·10⁻¹ | 2.9·10⁻¹ | 1.4·10⁻¹ |
| dB | 8.1·10⁻² | 4.8·10⁻² | 8.4·10⁻² | 1.1·10⁻¹ | 1.7·10⁻¹ | 1.3·10⁻¹ | 2.0·10⁻¹ | 2.5·10⁻¹ |
| phase | 3.5·10⁻² | 6.2·10⁻² | 2.5·10⁻² | 4.0·10⁻² | 3.1·10⁻² | 6.2·10⁻² | 2.5·10⁻² | 1.7·10⁻¹ |
| h roundoff | 2.4·10⁻² | 1.6·10⁻³ | 4.4·10⁻³ | 8.5·10⁻⁴ | 2.8·10⁻³ | 3.7·10⁻² | 1.1·10⁻³ | 2.6·10⁻⁴ |
| h design | 1.3·10⁻² | 1.2·10⁻² | 6.1·10⁻³ | 3.5·10⁻² | 1.8·10⁻² | 1.1·10⁻² | 9.0·10⁻³ | 1.4·10⁻¹ |

h and step arith (ours vs `sosfilt` on our coefficients) are bit-identical in every case.
The zeros row is the maximum over all cases with zeros off ±1; for the others the counts
at ±1 are compared exactly.

Four changes to the reference test. Each was diagnosed before it was accepted:

1. **Time domain.** C1 LP fs = 1, f = 0.2, N = 32 (Rp = 0.1) exceeded "h design" by 13×.
   Our coefficients filtered in long double differ from scipy's by 8·10⁻¹⁵. The engine's
   double-precision filtering differs from its own long-double result by 3.2·10⁻¹¹, and
   scipy's `sosfilt` is bit-identical to ours. So the excess was filtering roundoff in the
   high-Q sections, not design error. The old model `16ε K (Σ|h|)²` was 17× too small for it.
   Roundoff is now checked on its own ("h roundoff": ours vs our coefficients in long
   double, with a per-section injection bound). The design check compares both designs
   filtered in long double.
2. **Phase intervals.** Type II has zeros on the unit circle in the stopband, so
   |H| > 10⁻⁵ splits into one interval per stopband lobe. Each interval now gets its own
   2π offset, including those of LP after the first. The dense reference grid is refined
   next to scipy's zeros: without that, the unwrap assertion tripped at C2 LP
   f = 23.9 kHz.
3. **scipy's transform error per root.** The 0.2.0 term `2Nε max(1, (B/2w0)²)` assumed
   Butterworth poles (|s| = 1). It is now summed per prototype root as `2ε max(1, a²/w0²)`
   (math.md §13) and also enters the pole bound. Before the change C2 BS 23–23.999 kHz,
   N = 3, Rs = 40 failed poles (3.5×), H (2.1×) and dB (2.1×).
4. **Phase bound.** It is now the full design bound of H, because |ΔH/H| bounds the
   phase error too. The section-only bound left out scipy's cutoff and transform errors:
   the same case used 1.2× of it.

**Mutations (0.3.0).** Perturbations × (1 + 2·10⁻¹⁴) of the Chebyshev design quantities,
one at a time, each rebuilt and run through both suites:

| Mutation | `dsp_unit` | `dsp_reference_scipy` |
|---|---|---|
| zero-pair numerator b1 | 4392 | 131 |
| type I even-N factor 1/√(1+e²) | 54 | 2 |
| sinh μ | 135 | 20 |
| cosh μ | 565 | 30 |
| type II zero frequency Ωz = 1/cos θ | 1336 | 27 |
| BP section gain √share | 212 | 6 |
| HP section gain 1/d | 386 | 16 |
| band a2 | 202 | 0 |
| sign of Im of the band-root argument | 0 | 0 |
| e² | 0 | 0 |

The sign mutation is equivalent: it yields the conjugate roots, hence the same real
sections (ref_dump output bit-identical on 12 BP/BS designs). The e² mutation is inside the bounds by design: a relative change of 2·10⁻¹⁴ in
e² moves ln|H| by at most 10⁻¹⁴, below the rounding-level bound.

**GUI.** A family selector (Butterworth, Chebyshev I, Chebyshev II) sits next to the
unchanged type selector, with an Rp or Rs field shown by family. The edge labels name the
family's level: "Cutoff (−3.01 dB)", "Passband edge (−Rp)", "Stopband edge (−Rs)", and
"Lower/Upper edge (…)" for bands. So do the dashed reference line on the magnitude plot
and the summary (`family`, `Rp`/`Rs`, `edges |H| = …`). The step-response reference is
the realised H(1). `gui_smoke` drives 28 designs, adding 11:
* edge probes that must read exactly −1.000000000 dB (C1 LP N = 5) and −40 dB (C2 LP);
* DC at −Rp for even N;
* C1 BP and C2 BS at their edges, C2 HP Rs = 80;
* C1 HP near Nyquist, a 1 Hz C2 band-pass (N = 16);
* the return to Butterworth.

Screenshots `gui_cheby1.png`, `gui_cheby2.png`, `gui_cheby1_bandpass.png` and
`gui_cheby2_bandstop.png` were inspected. **Not done:** interactive use of the new
selectors by a person.

## Version 0.2.0: high-pass, band-pass, band-stop

Equations and limits: math.md §10 (HP), §11 (BP), §12 (BS). All counts below are from
the release build; debug, asan and the Clang engine-only build give the same results.

**Unit tests (`dsp_unit`).**

* Invalid arguments for BP and BS: f1 ∈ {0, −1, NaN}, f1 = f2, f1 > f2, f2 ∈ {fs/2, > fs/2,
  NaN, ∞}, N ∈ {0, −1, 17, 1000}, bad fs and NULL return the documented codes.
* Designs checked as in 0.1.0 (ideal response within B(f) on 4099 frequencies with both
  edges and f0, monotonicity, numerator structure, zeros, pole residuals):
  * HP: 320 designs (N = 1…32 × the 10 LP cutoffs), up to **56%** of B(f) used;
  * BP and BS: 160 each (N = 1…16 × 10 bands: ordinary, 1 % and 10⁻⁴ relative width,
    fs/4 ± 10⁻⁵, near DC, wide, touching Nyquist), up to **33%** (BP) and **12%** (BS).
* Zeros: HP N at exactly +1; BP N at exactly +1 and N at exactly −1; BS on the unit circle
  within 4ε at angle ±ω0 within ε(16/sin ω0 + 4ω0 + 4); each BS section has DC gain 1.
* Phase limits, N = 1…32 (HP) and 1…16 (band), f1/fs ∈ {10⁻³, 0.1, 0.4}: HP +N·90° → 0,
  BP +N·90° → −N·90°, BS 0 → 0 with a single jump of +N·180° at f0 (every other step
  < 90°); grid independence for HP, BP and BS.
* Evaluator vs `long double` now includes 4 bands × N ∈ {1, 6, 11, 16} × 9 probes, both
  types. The evaluator bound gained a term for the inexact first addition of the
  half-angle form (wide band-pass sections with a1 ≈ 0); up to **26%** used.
* Time domain: Σh = H(1) and s[∞] = H(1) for HP (0, N = 5 and 6), BP (0, N = 3 and 4)
  and BS (1, N = 3 and 4).
* 64 extreme band designs (N = 1 and 16): all return OK with finite coefficients and
  max|p| < 1, or `DSPW_E_UNSTABLE`.

**scipy (`dsp_reference_scipy`).** 72 designs: the 21 LP cases, the same 21 as HP, and
15 bands each for BP and BS (f1…f2 = 1–2 kHz for N = 1…8, 10–12 Hz, 100 Hz–20 kHz,
23–23.999 kHz and 11.9–12.1 kHz at 48 kHz, 0.01–0.0101 and 0.2–0.3 (N = 16) at fs = 1,
0.1–0.3 GHz at 2 GHz). All pass. Largest fraction of each bound:

| Check | LP | HP | BP | BS |
|---|---|---|---|---|
| poles | 6.5·10⁻² | 6.5·10⁻² | 7.8·10⁻² | 7.8·10⁻² |
| zeros | exact | exact | exact | 2.6·10⁻² |
| H design | 1.5·10⁻¹ | 1.6·10⁻¹ | 1.3·10⁻¹ | 1.5·10⁻¹ |
| H arith | 3.1·10⁻¹ | 2.0·10⁻¹ | 3.1·10⁻¹ | 1.2·10⁻¹ |
| dB | 8.7·10⁻² | 5.0·10⁻² | 1.1·10⁻¹ | 1.5·10⁻¹ |
| phase | 4.5·10⁻² | 6.2·10⁻² | 5.2·10⁻² | 4.1·10⁻² |
| h design | 8.5·10⁻³ | 4.1·10⁻³ | 7.9·10⁻³ | 4.4·10⁻² |

Three changes to the reference test were needed. Each was diagnosed against an 80-bit
evaluation of the ideal response before it was accepted:

1. scipy computes `tan(π fc/fs)` directly, which is off by ≈ ε·w near Nyquist. The HP
   case fc = 23.9 kHz at 48 kHz exceeded the design bound by 1.4×. The bound now adds
   that cutoff error times the ideal's sensitivity.
2. scipy pairs the band-pass zeros as (1, 2, 1)/(1, −2, 1), which cancel when evaluated
   near Nyquist. BP 1–2 kHz, N = 2 exceeded the bound by 5×: at 23988 Hz scipy is off
   from the ideal by 4.9·10⁻¹¹ relative and ours by 3·10⁻¹⁵. Each side's bound now uses
   its own sections.
3. For BS 23–23.999 kHz, N = 6, scipy's `lp2bs_zpk` loses ≈ ε(B/2w0)² ≈ 250ε in the smaller
   analog roots (ours: 2·10⁻¹⁶ from the ideal, scipy: 1.1·10⁻¹³). Its double-precision
   `sosfilt` also adds 3·10⁻¹¹ to the impulse response. The bound adds a term for the
   first, and scipy's design is filtered in long double for the time-domain comparison.

**Mutations (0.2.0).** 100-ulp perturbations (× (1 + 2·10⁻¹⁴)) of every band design
quantity are caught; 1–2 ulp perturbations are inside the rounding-level bounds by
design.

| Mutation | `dsp_unit` | `dsp_reference_scipy` |
|---|---|---|
| HP: plain `tan(π fc/fs)` instead of the complement form | 435 | 0 (scipy uses plain tan) |
| HP: g × (1 + 10⁻¹³) | 225 | 36 |
| BP: root of larger modulus chosen with a fixed sign | 32 | 2 |
| BP: g | 114 | 2 |
| BP: 1 − P of the odd section | 31 | 9 |
| BP: P0 = w1 w2 | 138 | 7 |
| BP: Re q2 | 8 | 0 |
| BS: c0 | 2968 | 37 |
| BS: g | 138 | 26 |
| BS: per-section gain P/P0 dropped (cascade unchanged) | 1280 (DC gain check) | 0 |

**GUI.** `gui_smoke` now drives 17 designs, adding HP (also near Nyquist), BP, BS, a
1 Hz band (N = 16), a 100 Hz–23 kHz band-stop, a band prototype order clamped from 32 to
16, and f1 > f2 (reported as an error). The grid excludes DC and Nyquist: it used to
start at f = 0, where the HP/BP phase is that of an exact zero and drew a spike. A 1 Hz
band gets ≥ 500 grid points. Screenshots `gui_highpass.png`, `gui_bandpass.png` and
`gui_bandstop.png` were inspected. **Not done:** interactive use of the type selector
by a person.

## Engine unit tests (`dsp_unit`)

Tolerances are per-design, per-frequency first-order error bounds (math.md §9,
"Test tolerances"). The fraction of each bound actually used is printed at the end of the run.

* Invalid arguments: NULL, fs ∈ {0, −1, NaN, ±∞}, fc ∈ {0, −0, −1, fs/2, > fs/2, NaN, ∞},
  N ∈ {0, −1, 33, 1000} all return the documented status codes.
* 320 designs (N = 1…32 × fc/fs ∈ {10⁻⁴, 10⁻³, 0.01, 0.1, 0.25, 0.4, 0.49, 0.499, 0.4999, 0.49999}):
  * the realised magnitude matches the ideal prewarped Butterworth at 4097 frequencies,
    including DC and fc, within B(f). Up to **62%** of B(f) was used in 0.1.0, **43%** since
    the complement-form tan of 0.2.0 (math.md §9);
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

* `gui_smoke` (offscreen) drives the real `MainWindow` through 8 low-pass designs (17 in
  total since 0.2.0, see above) (near Nyquist,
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

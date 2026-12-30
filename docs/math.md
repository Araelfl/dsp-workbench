# Mathematical reference

This document is the specification of the engine (`dsp/`). Every formula below is
the one implemented; section numbers are cited from the source comments.

Notation: `fs` sampling frequency [Hz], `fc` cutoff [Hz], `N` order,
`ω = 2π f / fs` digital angular frequency [rad/sample], `ε = 2⁻⁵² ≈ 2.2·10⁻¹⁶`
(IEEE-754 double machine epsilon).

## 1. Scope and assumptions

* Butterworth **low-pass** only, `1 ≤ N ≤ 32`, `0 < fc < fs/2` (open interval).
* All arithmetic is IEEE-754 binary64 (`double`), round-to-nearest.
* The realised filter is the cascade of second-order sections whose
  coefficients are stored in `dspw_filter`. Analysis functions (§5–§7) work
  on those stored coefficients, i.e. they describe the filter that will
  actually run, including coefficient rounding.

## 2. Analog prototype

The N-th order Butterworth low-pass has the maximally flat magnitude

    |Hₐ(jΩ)|² = 1 / (1 + (Ω/Ω_c)^{2N})

so `|Hₐ(jΩ_c)| = 1/√2` (−3.0103 dB) for every N. Its N poles lie on a circle
of radius Ω_c in the left half-plane:

    s_k = Ω_c · e^{jθ_k},   θ_k = π/2 + π(2k+1)/(2N),   k = 0 … N−1

and `Hₐ(s) = Ω_c^N / ∏ (s − s_k)` (unity DC gain, no finite zeros).
For odd N, `k = (N−1)/2` gives the real pole `s = −Ω_c`. Poles `k` and
`N−1−k` are complex conjugates; `k = 0` is the one closest to the jΩ axis
(highest Q).

## 3. Bilinear transform with prewarping

The bilinear transform

    s = 2 fs · (1 − z⁻¹) / (1 + z⁻¹)

maps the jΩ axis onto the unit circle with the frequency warping
`Ω = 2 fs · tan(ω/2)`. Choosing the analog cutoff

    Ω_c = 2 fs · tan(π fc / fs)                         (prewarping)

makes the digital −3.0103 dB point fall **exactly** at `fc`, because
`|H(e^{jω})|² = 1 / (1 + (tan(ω/2) / tan(π fc/fs))^{2N})` and that equals 1/2
at `ω = 2π fc/fs`. The unit test `test_dsp.c` checks this identity for every
order and a grid of cutoffs.

**Normalisation.** With `q = s / (2 fs)` and `w = Ω_c / (2 fs) = tan(π fc/fs)`
the map becomes `z = (1 + q) / (1 − q)`, independent of fs. Only the ratio
`fc/fs` enters the design; the test also checks that `fs = 1, fc = 0.1` and
`fs = 10⁹, fc = 10⁸` give identical coefficients.

The bilinear transform maps `s = ∞` to `z = −1`, so all N zeros of the
digital filter are at `z = −1`, and the phase tends to `−N·90°` at Nyquist.

## 4. Second-order sections

Each conjugate pole pair `q = q_r + j q_i` (`q_r < 0`, `q_i > 0`, `|q| = w`)
gives one section

    H_k(z) = g (1 + 2z⁻¹ + z⁻²) / (1 + a₁ z⁻¹ + a₂ z⁻²)

with the digital pole `p = (1+q)/(1−q)`, `a₁ = −2 Re p`, `a₂ = |p|²`.
The implementation uses the closed forms

    d  = |1 − q|² = (1 − q_r)² + q_i²
    a₁ = −2 (1 − w)(1 + w) / d
    a₂ = |1 + q|² / d = ((1 + q_r)² + q_i²) / d
    g  = w² / d

which follow from `Re p = (1 − |q|²)/d` and `|p|² = |1+q|²/|1−q|²`.
`(1 − w)(1 + w)` is used instead of `1 − w²`, and all sums of squares
are of non-negative terms, so no catastrophic cancellation occurs in the design.

**Gain distribution.** `1 + a₁ + a₂ = |1 − p|² = 4w²/d`, so `g = w²/d` gives
every section unity DC gain: `H_k(1) = 4g / (1 + a₁ + a₂) = 1`. (scipy puts
the whole gain into the first section; the overall transfer function is the
same, the coefficients are not.) Unity gain per section bounds the internal
signal levels and avoids extremely small leading coefficients at high order.

**Odd order** adds a first-order section from the real pole `q = −w`:

    H₀(z) = g (1 + z⁻¹) / (1 + a₁ z⁻¹),   a₁ = −(1 − w)/(1 + w),   g = w/(1 + w)

stored with `b₂ = a₂ = 0`.

**Ordering.** The first-order section (if any) comes first, then pairs in
ascending Q (`k = N/2 − 1` down to `0`), so the most resonant section is last.

## 5. Frequency response

With `s = sin(ω/2)`, `c = cos(ω/2)` the identity

    e^{jω} P(e^{jω}) = (c₀ + c₂) cos ω + c₁ + j (c₀ − c₂) sin ω

for `P(z) = c₀ + c₁z⁻¹ + c₂z⁻²` is evaluated in one of two algebraically equal forms:

    near ω = 0 (s² ≤ c²):   Re = (c₀ + c₁ + c₂) − 2(c₀ + c₂) s²
    near ω = π (s² > c²):   Re = (c₁ − c₀ − c₂) + 2(c₀ + c₂) c²
                            Im = 2(c₀ − c₂) s c

The common factor `e^{−jω}` cancels between numerator and denominator of every
section. For the denominators of narrow-band designs `a₁ ≈ ∓2`, `a₂ ≈ 1`, and
the sums `1 + a₁ + a₂` / `a₁ − 1 − a₂` are computed **exactly** (Sterbenz lemma).
The naive form `1 + a₁ cos ω + a₂ cos 2ω` instead loses `ε / |1 ± a₁ + a₂|` of
relative accuracy; near Nyquist this was measured at 0.15 dB for
`fc/fs = 0.49999998, N = 8`, compared with 5·10⁻⁶ dB for the present form
(reference: the same coefficients evaluated in 80-bit `long double`).

The half angle `π f/fs` is taken directly for `f/fs ≤ 1/4`. Above that it is formed
as the complement `π(1/2 − f/fs)` (exact subtraction), so `c` keeps full relative
precision as `f → fs/2`.

Outputs:

* `mag_db = 20 Σ_k (log₁₀|N_k| − log₁₀|D_k|)`, accumulated as a sum of logs
  (no under/overflow of the product). Exact zeros (`f = fs/2`) and values below
  −400 dB are reported as `DSPW_DB_FLOOR = −400`.
* `phase_rad = Σ_k (atan2(N_k) − atan2(D_k))`, then unwrapped along the array:
  `φ_i ← φ_i − 2π·round((φ_i − φ_{i−1})/2π)`. **Hypothesis:** the
  frequencies are monotonic and dense enough that the true phase changes by
  less than π between neighbours. The GUI merges a linear grid with a
  logarithmic one starting at `fc/1000`, which keeps this true down to the
  smallest cutoffs it allows.

## 6. Poles and zeros

Roots are computed **from the stored coefficients**, per section:
`z² + a₁z + a₂ = 0`. For a negative discriminant the conjugate pair is
`−a₁/2 ± j√(4a₂ − a₁²)/2`. Otherwise the cancellation-free form
`q = −(c₁ + sign(c₁)√Δ)/2`, `r₁ = q/c₀`, `r₂ = c₂/q` is used.
First-order sections (`c₂ = 0`) give one root, `−c₁/c₀`.

The numerator `g(1, 2, 1)` has discriminant exactly 0 in floating point
(`(2g)² = 4·g·g` exactly, scaling by 4 is exact), so the zeros are returned
as exactly `−1`. The tests assert bit equality.

Pole positions are ill-conditioned for clustered poles: an `ε` perturbation of
`a₁, a₂` moves a pole near `z = 1` by `O(√ε)` along the circle. The reference
test therefore scales its pole tolerance with the distance of the poles to `z = 1`.

## 7. Stability

A section `1 + a₁z⁻¹ + a₂z⁻²` has both roots strictly inside the unit circle
iff (Jury / Schur–Cohn stability triangle)

    |a₂| < 1   and   |a₁| < 1 + a₂.

The second condition is evaluated as `|a₁| − a₂ < 1`: near the boundary
(`a₂ → 1`, `|a₁| → 2`) the subtraction is exact, while `1 + a₂` would round.
NaN coefficients fail the test. `dspw_butter_lowpass` returns `DSPW_E_UNSTABLE`
if any stored section fails, and the coefficients are left in the struct for
inspection.

## 8. Time domain

Each section runs in transposed direct form II (two state variables):

    y[n]  = b₀ x[n] + z₁
    z₁   ← b₁ x[n] − a₁ y[n] + z₂
    z₂   ← b₂ x[n] − a₂ y[n]

Impulse response `h[n]`: input `δ[n]`, zero state. Step response `s[n]`:
input `u[n]`, zero state. Consequently `s[n] = Σ_{m≤n} h[m]` and
`Σ h = H(1) = 1`. Both identities are unit-tested to 10⁻¹².

## 9. Numerical limitations

| Condition | Effect | Engine behaviour |
|---|---|---|
| `fc/fs → 0` | `1 + a₁ + a₂ = 4w²/d ≈ 4w²` must be represented by coefficients of magnitude ≈ 2 with absolute error ≈ ε. Relative error of each section's DC gain ≈ ε/w². | Accuracy of the realised response degrades as `1/w²` (unit-test tolerance `8.69·n_sections·4ε/w²` dB). At about `fc/fs < 2.5·10⁻⁹` (N ≥ 2) the stored coefficients are no longer stable: `DSPW_E_UNSTABLE`. |
| `fc → fs/2` | Mirror image: `1 − a₁ + a₂ ≈ 4/w²`. | Same, with `w` replaced by `1/w`. About `1/2 − fc/fs < 3·10⁻⁹` (N ≥ 2) gives `DSPW_E_UNSTABLE`. |
| First order (N = 1) | `a₁ = −(1−w)/(1+w)` stays representable down to `w ≈ ε`. | Stable to `fc/fs ≈ 2·10⁻¹⁷`. |
| Clustered poles | Pole location error `O(√ε)` relative to coefficient error. | Poles are reported as realised. |
| Phase unwrapping | Requires a dense frequency grid (§5). | Caller's responsibility. |

Measured thresholds (bisection on `fc/fs`, `fs = 1`; the boundary is not
monotone at the rounding level):

| N | min `fc/fs` with `DSPW_OK` | min `1/2 − fc/fs` with `DSPW_OK` |
|---|---|---|
| 1 | 1.8·10⁻¹⁷ | 2.8·10⁻¹⁷ |
| 2 | 2.6·10⁻⁹ | 1.9·10⁻⁹ |
| 8 | 2.8·10⁻⁹ | 2.7·10⁻⁹ |
| 32 | 2.8·10⁻⁹ | 3.1·10⁻⁹ |

Not covered: single-precision or fixed-point realisations (coefficient
quantisation, section scaling and ordering for limited headroom, limit
cycles). These are on the roadmap and need their own analysis.

## References

* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed., §7.1–7.2 (bilinear transform, Butterworth design).
* E. I. Jury, *Theory and Application of the z-Transform Method*, 1964 (stability triangle).
* D. Goldberg, "What every computer scientist should know about floating-point arithmetic", *ACM Computing Surveys* 23(1), 1991 (Sterbenz lemma, cancellation).
* scipy.signal (`butter`, `sosfreqz`, `sosfilt`): independent reference used by `tests/reference_scipy.py`.

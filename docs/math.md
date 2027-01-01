# Mathematical reference

This document is the specification of the engine (`dsp/`). Every formula below is
the one implemented; section numbers are cited from the source comments.

Notation: `fs` sampling frequency [Hz], `fc` cutoff [Hz], `N` order,
`ω = 2π f / fs` digital angular frequency [rad/sample], `ε = 2⁻⁵² ≈ 2.2·10⁻¹⁶`
(IEEE-754 double machine epsilon).

## 1. Scope and assumptions

* Butterworth **low-pass** and **high-pass** (§10), `1 ≤ N ≤ 32`, `0 < fc < fs/2` (open interval).
* Butterworth **band-pass** (§11) and **band-stop** (§12) from a prototype of order
  `1 ≤ N ≤ 16`: final order `2N`, `0 < f1 < f2 < fs/2`.
* Chebyshev **type I** and **type II** (§13), all four types, same orders and edges, with
  passband ripple `Rp > 0` dB (type I) or stopband attenuation `Rs > 0` dB (type II).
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
* `phase_rad = Σ_k (atan2(Im N_k, Re N_k) − atan2(Im D_k, Re D_k))`, with no
  unwrapping. Each phasor above has `Im = 2(c₀ − c₂) s c = (c₀ − c₂) sin ω`, which
  keeps one sign for `0 < ω < π`. So no `atan2` crosses its branch cut inside the
  band, and the sum is the **continuous phase on `[0, fs/2]` for any frequency grid**,
  however coarse. Each point depends only on its own frequency (unit-tested).
  Outside `[0, fs/2]` the sign of `sin ω` changes, and each section contributes its
  principal value.

  Version 0.1.0 unwrapped the sum along the array (`φ_i ← φ_i − 2π·round(…)`).
  That rule assumes phase steps below π between neighbours. On coarse grids
  (for example the transition band of fc = 10 Hz, fs = 48 kHz, falling between two
  points of a 2048-point linear grid) it inserted false 2π jumps into a phase that
  was already continuous. It was removed.

## 6. Poles and zeros

Roots are computed **from the stored coefficients**, per section:
`z² + a₁z + a₂ = 0`. For a negative discriminant the conjugate pair is
`−a₁/2 ± j√(4a₂ − a₁²)/2`. Otherwise the cancellation-free form
`q = −(c₁ + sign(c₁)√Δ)/2`, `r₁ = q/c₀`, `r₂ = c₂/q` is used.
First-order sections (`c₂ = 0`) give one root, `−c₁/c₀`.

The numerator `g(1, 2, 1)` has discriminant exactly 0 in floating point
(`(2g)² = 4·g·g` exactly, scaling by 4 is exact), so the zeros are returned
as exactly `−1`. The tests assert bit equality.

Pole positions are ill-conditioned for clustered poles. To first order a
perturbation `(δa₁, δa₂)` moves a pole of a conjugate pair by
`|δa₁ p + δa₂| / |p − p̄|`, so poles close to the real axis (near `z = 1` for small
fc/fs, near `z = −1` near Nyquist) move by `ε/(2|Im p|)` and not by `ε`. The reference
test uses exactly this sensitivity as its pole tolerance. Every computed pole also
satisfies the backward-stability residual
`|p² + a₁p + a₂| ≤ 8ε(|p|² + |a₁||p| + |a₂|)` (unit-tested).

## 7. Stability

A section `1 + a₁z⁻¹ + a₂z⁻²` has both roots strictly inside the unit circle
iff (Jury / Schur–Cohn stability triangle)

    |a₂| < 1   and   |a₁| < 1 + a₂.

The second condition is evaluated as `|a₁| − a₂ < 1`. Near the boundary
(`a₂ → 1`, `|a₁| → 2`) the subtraction is exact, while `1 + a₂` rounds. Rounding is
monotone, so both forms are conservative: neither ever reports an unstable section as
stable. The rounded form can report a stable one as unstable, though: for
`a₁ = −1.75, a₂ = 0.75 + 2⁻⁵³`, `1 + a₂` rounds to `1.75 = |a₁|` (regression test).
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
`Σ h = H(1) = 1`. Both identities are unit-tested to 10⁻¹² (observed 2·10⁻¹⁵ over
8192 samples). On the same coefficients, the output is bit-identical to
`scipy.signal.sosfilt`.

## 9. Numerical limitations

| Condition | Effect | Engine behaviour |
|---|---|---|
| `fc/fs → 0` | `1 + a₁ + a₂ = 4w²/d ≈ 4w²` must be represented by coefficients of magnitude ≈ 2 with absolute error ≈ ε. Relative error of each section's DC gain ≈ ε/w². | Accuracy of the realised response degrades as `1/w²` (bound B(f) below). At about `fc/fs < 2.5·10⁻⁹` (N ≥ 2) the stored coefficients are no longer stable: `DSPW_E_UNSTABLE`. |
| `fc → fs/2` | Mirror image: `1 − a₁ + a₂ ≈ 4/w²`. Also, `a₁ ≈ 1 − 2/w` carries w only to a relative accuracy of ≈ ε·w/2, which moves the poles (covered by B(f)). `w` itself is computed as `1/tan(π(1/2 − fc/fs))` above `fs/4`: `tan(π fc/fs)` would be off by ≈ ε·w relative, because `π fc/fs` rounds near π/2. For the low-pass that error only affects the narrow stopband next to Nyquist. For the high-pass it scales the whole stopband (`|H| ∝ w^{−N}` there, §10): with the plain form the unit test measured up to 250× its bound (3.4·10⁻¹¹ dB at fc/fs = 0.49999, N = 1). | Same, with `w` replaced by `1/w`. About `1/2 − fc/fs < 3·10⁻⁹` (N ≥ 2) gives `DSPW_E_UNSTABLE`. |
| First order (N = 1) | `a₁ = −(1−w)/(1+w)` stays representable down to `w ≈ ε`. | Stable to `fc/fs ≈ 2·10⁻¹⁷`. |
| Clustered poles | Pole location error `ε/(2|Im p|)` (§6). | Poles are reported as realised. |

Measured thresholds (bisection on `fc/fs`, `fs = 1`; the boundary is not
monotone at the rounding level):

| N | min `fc/fs` with `DSPW_OK` | min `1/2 − fc/fs` with `DSPW_OK` |
|---|---|---|
| 1 | 1.8·10⁻¹⁷ | 2.8·10⁻¹⁷ |
| 2 | 2.6·10⁻⁹ | 1.9·10⁻⁹ |
| 8 | 2.8·10⁻⁹ | 2.7·10⁻⁹ |
| 32 | 2.8·10⁻⁹ | 3.1·10⁻⁹ |

### Test tolerances

Tolerances are first-order error bounds evaluated per design and per frequency, not
fixed constants. A well-conditioned design is therefore held near ε, and an
ill-conditioned one gets only the slack its conditioning implies.

* Realised vs ideal (`test_dsp.c`). Every stored coefficient is off by at most
  `γ = 8ε` relative. `g` only scales a section, and `a₁, a₂` move `|D_k|` by at most
  `γ(|a₁| + |a₂|)`:

      B(f) = 8.69 dB · [ 8Nε + Σ_k ( γ + γ (|a₁| + |a₂|) / |D_k(e^{jω})| ) ]

  The ideal reference `|H|² = 1/(1 + (tan(πf/fs)/tan(πfc/fs))^{2N})` uses the complement
  form of tan above `fs/4` and is independent of the engine.
* Evaluator vs `long double` (`test_dsp.c`): the same coefficients and the same
  `r = f/fs` (the frequency requested), evaluated in 80-bit precision. The bound is
  `16ε·T/|P|` per polynomial, where T is the magnitude of the terms actually summed.
* scipy (`reference_scipy.py`): the same structure, with the numerator term added,
  because scipy evaluates both polynomials naively. scipy computes `w = tan(π fc/fs)`
  directly (see the table above), so the design comparison adds that cutoff error:
  `2 ε (1 + x/(sin x cos x)) · |∂ ln|H| / ∂ ln w|` per edge, with `x = π fc/fs` and the
  sensitivity taken from the ideal formula.

The fraction of each bound actually used is printed by the tests and recorded in
validation.md. Each bound was also checked by mutation: deliberate errors of
10⁻¹²–10⁻¹⁴ relative in a coefficient, the gain, a pole angle or the filtering
recursion are all detected.

Not covered: single-precision or fixed-point realisations (coefficient
quantisation, section scaling and ordering for limited headroom, limit
cycles). These are on the roadmap and need their own analysis.

## 10. High-pass

The low-pass to high-pass transform `q → w²/q` is not needed explicitly. With the
normalised prototype poles `s_k = e^{jθ_k}` the high-pass poles are `w / s_k = w · conj(s_k)`, and the set `{s_k}` is closed under conjugation, so **the
high-pass has exactly the poles of the low-pass with the same w**. The N zeros move
from `q = ∞` (`z = −1`) to `q = 0` (`z = +1`):

    |H(e^{jω})|² = 1 / (1 + (w / tan(ω/2))^{2N})        (−3.0103 dB at fc exactly)

Sections use the denominators of §4 unchanged and

    H_k(z) = g (1 − 2z⁻¹ + z⁻²) / (1 + a₁ z⁻¹ + a₂ z⁻²),   g = 1/d
    H₀(z)  = g (1 − z⁻¹) / (1 + a₁ z⁻¹),                   g = 1/(1 + w)      (odd N)

because `1 − a₁ + a₂ = |1 + p|² = 4/d` (the same algebra as `1 + a₁ + a₂ = 4w²/d`) and
`1 − a₁ = 2/(1 + w)`. Each section has **unity gain at Nyquist**. The numerator
coefficients are exact multiples of `g`, so the zeros come out bit-exactly at `z = +1`.

Phase: each numerator phasor of a second-order section is `−4g s²` (real, negative),
so it contributes exactly π; the first-order section contributes `atan2(2gsc, −2gs²)`.
The phase tends to `+N·90°` as `f → 0⁺` and to `0` at Nyquist. At `f = 0` exactly H is 0,
the numerator phasor is `0 + 0j`, and the phase value returned there is not the limit.

Limitations are those of the low-pass (same denominators, same stability thresholds).
The stopband is now on the DC side, so the level there depends on w directly; see the
`fc → fs/2` row of §9.

## 11. Band-pass

Edges prewarped separately, `w1 = tan(π f1/fs)`, `w2 = tan(π f2/fs)`, and

    B = w2 − w1,   P0 = w1 w2,   w0 = √P0.

The analog transform `q → (q² + P0) / (B q)` applied to the normalised prototype gives

    |H(e^{jω})|² = 1 / (1 + x^{2N}),   x = (Ω² − P0) / (B Ω),   Ω = tan(ω/2).

So `|H| = −3.0103 dB` exactly at f1 and f2 (x = ∓1), and `|H| = 1` with phase 0 at the
digital centre `f0 = (fs/π) atan(w0)`. This is the geometric mean of the prewarped edges,
not of f1 and f2. The filter has `2N` poles, N zeros at `z = +1` (from `q = 0`) and N at
`z = −1` (from `q = ∞`).

**Poles.** Each prototype pole `s_k` gives the two roots of `q² − B s_k q + P0 = 0`. With
`a = B s_k` and `r = √(a² − 4 P0)` (complex square root, principal branch):

* the root of larger modulus is `q1 = (a ± r)/2`, with the sign of `Re(conj(a) r)`, so the
  two terms never cancel;
* the other root comes from the product, `q2 = P0 / q1`.

For `s_k` in the upper half-plane, q1 is in the upper half-plane and q2 in the lower. The
two sections are `{q1, conj q1}` and `{conj q2, q2}`. `conj q2 = (P0/|q1|²) q1` has the
angle of q1, so only one complex division is needed. For odd N the real pole `s = −1`
gives `q² + B q + P0`, i.e. `S = −B`, `P = P0` in the formulas below. Those two poles are
real when `B > 2 w0` and complex otherwise; the formulas hold in both cases.

**Sections.** The bilinear map of `(q − q1)(q − q2)`, with sum S and product P, is

    d = |1 − q|² = 1 − S + P,   a1 = −2 (1 − P)/d,   a2 = (1 + S + P)/d.

For a conjugate pair, `1 − P = (1 − |q|)(1 + |q|)`, and d and `d a2` are sums of squares.
For the odd section, `1 − P0 = (1 − w0)(1 + w0)`. None of these cancels.

**Numerators.** The analog band-pass is `B^N q^N / ∏(q − q_i)`. Under the bilinear map
`q = (1 − z⁻¹)/(1 + z⁻¹)`, each factor `B q / (q − q_i)(q − q_j)` of a section becomes

    H_k(z) = g_k (1 − z⁻²) / (1 + a1 z⁻¹ + a2 z⁻²),   g_k = B / d_k.

The gains come from the analog poles. They are not recomputed from the stored a1, a2 at
`ω0`: that normalisation was tried, and it turns the rounding of a1, a2 near `ω0`
(relative to `|D_k(ω0)|`, small for narrow bands) into a gain error at every frequency.
The unit test measured 1.4·10⁴ times the bound with it. Individual sections are not unity
gain at f0, only the cascade is. Numerators are exact multiples of g, so the zeros are
bit-exactly at ±1.

**Phase.** Near DC each `(1 − z⁻²)` contributes `+π/2`, so the phase runs from `+N·90°`
(f → 0⁺) through 0 at f0 to `−N·90°` (f → fs/2⁻). Every numerator phasor is
`2g sin ω · (sin ω + j cos ω)`, continuous on (0, fs/2), so the per-section sum stays
continuous as in §5. At exactly f = 0 or fs/2 the response is 0 and the phase value
returned there is not the limit.

**Limitations.**

| Condition | Effect |
|---|---|
| Narrow band, `B ≪ w0` | The poles lie at a distance ∝ B from the unit circle, and the stored a1, a2 carry them only to ≈ ε relative. Measured at `f1 = fs/4`: `f2 − f1` of 1 ulp works for N = 1 and gives `DSPW_E_UNSTABLE` for N = 16; `f2/f1 − 1 = 4·10⁻¹²` works for N = 16. |
| Edge rounding | w1 and w2 are each known to ≈ 4ε relative, and x moves by ≈ `4ε (2 P0/(B Ω) + |x| (w1 + w2)/B)`. For narrow bands the passband shape is ill-conditioned in the edges by a factor of about `w0/B`. This is a property of the specification, not of the algorithm, and the unit bound carries it explicitly. |
| Edges near DC or Nyquist | As for LP/HP, the poles near z = ±1 round onto the circle. Measured: `f1/fs = 10⁻¹²` works for N = 1 and is unstable for N = 16; `f1/fs = 10⁻¹⁵` is unstable even for N = 1; `f2 = fs/2 − 1 ulp` works for N = 1 and is unstable for N = 16. |
| Order | `2N ≤ 32`, so `N ≤ 16`. |

**Tests.** The unit bound is that of §9, plus the edge term above. The scipy comparison
evaluates each side's bound on its own sections. scipy pairs the zeros as `(1, 2, 1)` and
`(1, −2, 1)`, and evaluating those naively cancels near Nyquist and DC; our `(1, 0, −1)`
does not. With our sections in both terms, a correct scipy result exceeded the bound by 5×
near Nyquist.

## 12. Band-stop

The transform `q → B q / (q² + P0)` (same B, P0, w0 as §11) gives

    |H(e^{jω})|² = 1 / (1 + x^{−2N}) = x^{2N} / (1 + x^{2N}),   x as in §11.

So `|H| = −3.0103 dB` at f1 and f2, `|H| = 1` at DC and at Nyquist, and `H = 0` at f0.
**The poles are those of the band-pass** (the same quadratic `q² − B s_k q + P0` appears,
because `1/s_k = conj(s_k)` and the set of prototype poles is closed under conjugation).
The 2N zeros are the N-fold pair `q = ±j w0`, i.e. `z = e^{±jω0}` on the unit circle.

**Numerators.** The bilinear map of `q² + P0` is `(1 + P0)(1 − 2 c0 z⁻¹ + z⁻²)` with

    c0 = cos ω0 = (1 − P0)/(1 + P0) = (1 − w0)(1 + w0)/(1 + P0)      (no cancellation).

A section with analog poles of product `P` (`|q|²` for a pair, `P0` for the odd section)
has DC gain `P0/P`. The numerator is normalised to unity DC gain per section:

    H_k(z) = g_k (1 − 2 c0 z⁻¹ + z⁻²) / (1 + a1 z⁻¹ + a2 z⁻²),   g_k = P (1 + P0) / (d_k P0).

The cascade of the two sections from one prototype pole has `|q1|² |q2|² = P0²`. The
product of all sections is therefore the same as with `g_k = (1 + P0)/d_k` everywhere.
Per-section unity gain keeps each section's internal states at the signal's scale, and
`test_dsp.c` checks it.

`b0 = b2` exactly, so the zeros of each section have product exactly 1 and lie on the
unit circle to the root formula's rounding (≤ 4ε). Their angle carries the rounding of
c0, ≈ 16ε / sin ω0. At the computed f0 each `|N_k|` is of the order of ε times its
coefficients rather than 0. Measured: −283 dB for N = 1, and below the −400 dB reporting
floor for N ≥ 4, because the N sections multiply. Frequencies within ≈ ε/sin ω0 of f0
are not resolved.

**Phase.** The numerator phasor of each section is real (`Im = 2(b0 − b2) s c = 0` in the
evaluator of §5), positive below f0 and negative above. Each section therefore jumps by
`+π` at f0, and the cascade by `+Nπ`. This is the true phase of a filter with zeros on the
unit circle; the analog prototype has the same jump. Elsewhere the phase is continuous:
it runs from 0 at DC to `−N·90°` just below f0 and from `+N·90°` just above f0 to 0 at
Nyquist.

**Limitations.** Those of §11 for the poles. The numerator is not an exact multiple of
g, so the unit bound adds `2 GAMMA (|b0| + |b1| + |b2|) / |N_k|` per section. This covers
the rounding of b1 and the cancellation of the half-angle evaluation next to the notch.
The edge term becomes `N dx / (|x| (1 + x^{2N}))`, the sensitivity of `ln|H|` to x,
which grows without bound at f0, where the specification itself defines a zero.

**scipy.** `lp2bs_zpk` (and `lp2bp_zpk`) computes the smaller root of
`q² − a q + w0²` as `a − √(a² − w0²)`. This cancels when `B > 2 w0`, a band that is wide
in the prewarped domain, such as `f = 23000…23999 Hz` at 48 kHz, where `B/2w0 ≈ 16`.
Measured against the ideal in 80-bit arithmetic at that case (N = 6), our `|H|` is off by
`2·10⁻¹⁶` and scipy's by `1.1·10⁻¹³`. The comparison adds `2 N ε max(1, (B/2w0)²)` for
it. scipy's double-precision `sosfilt` on its own sections also adds up to `3·10⁻¹¹` to
the impulse response there, so the design comparison in the time domain filters scipy's
sections in long double.

## 13. Chebyshev type I and II

**Specification.** With `e² = 10^{r/10} − 1` (computed as `expm1(r ln10/10)`, exact for
small r), `T_N` the Chebyshev polynomial (`cos(N acos x)` for `|x| ≤ 1`, `cosh(N acosh x)`
beyond) and u the prototype frequency of the type (`Ω/w` LP, `w/Ω` HP, x BP (§11), `1/x`
BS (§12), `Ω = tan(π f/fs)`):

    type I  (r = Rp):  |H|² = 1 / (1 + e² T_N(u)²)
    type II (r = Rs):  |H|² = 1 / (1 + e² / T_N(1/u)²)

**Characteristic frequencies.** They are not −3 dB points. `|H(f1)| = |H(f2)| = −r dB`
exactly in both families:

* type I: f1, f2 are the **passband edges**. In the passband (`|u| ≤ 1`) `|H|` ripples
  between `−Rp` and 0 dB (N extrema of each). Beyond the edges it falls monotonically
  below `−Rp`.
* type II: f1, f2 are the **stopband edges**. In the stopband (`|u| ≥ 1`) `|H|` ripples
  between `−∞` (the zeros) and `−Rs`. On the passband side it rises monotonically from
  `−Rs` to 0 dB at the passband reference.

This is scipy's convention for `cheby1(N, rp, Wn)` and `cheby2(N, rs, Wn)`. The GUI labels
the edge fields and draws the reference line at −3.01 dB, −Rp or −Rs accordingly.

**Prototype** (edge at 1 rad/s), `θ_k = π(2k+1)/(2N)`, `k = 0…N−1`:

* type I: `μ = asinh(1/e)/N`, poles `−sinh μ sin θ_k + j cosh μ cos θ_k`; odd N has the
  real pole `−sinh μ`. No finite zeros.
* type II: `μ = asinh(e)/N`. The poles are the reciprocals of those of the type I form
  with this μ; odd N has the real pole `−1/sinh μ`. The zeros are `±j/cos θ_k` for the
  N − (N mod 2) indices with `cos θ_k ≠ 0`; odd N has one zero at infinity.

Each conjugate pair or real pole becomes one section (two for BP and BS, §11). The
sections are ordered from the real pole upward in Q.

**Frequency transforms and bilinear map.** The same as §10–§12 in `q = s/(2fs)`, with
prewarped `w_i = tan(π f_i/fs)` (the complement form above fs/4), `B = w2 − w1`,
`P0 = w1 w2`. Pole pairs go through the cancellation-free denominator of §3. Band roots
use the product of the roots, as in §11. A finite zero pair `q = ±j y` maps to

    (1 + y²)(1 − 2c z⁻¹ + z⁻²),   c = (1 − y)(1 + y)/(1 + y²),

so `b0 = b2` exactly and the zeros lie on the unit circle (§12). The transformed zeros are:

| | type I | type II (per prototype zero `±jΩz`) |
|---|---|---|
| LP | N at z = −1 | `y = w1 Ωz` |
| HP | N at z = +1 | `y = w1 / Ωz` |
| BP | N at +1, N at −1 | roots of `y² − B Ωz y − P0` (both signs) |
| BS | N at `e^{±jω0}` | roots of `y² − (B/Ωz) y − P0` |

For odd N the infinite zero of type II goes where type I sends its zeros: −1 (LP), +1
(HP), +1 and −1 (BP), `e^{±jω0}` (BS). The band roots are taken as
`Y = (b + √(b² + 4P0))/2` and `y = P0/Y`, with no cancellation.

**Gain normalisation.** Each section gets the gain that gives the analog section unit
gain at the family's reference. The gain comes from the analog factors (`share =
|p|²/Ωz²` with zeros, `|p|²` without, `σ` for a real pole), not from the rounded
coefficients:

| | section gain |
|---|---|
| LP | `share / d` times the numerator's own factor |
| HP | numerator monic in the transformed zeros, `1/d` |
| BP | `√share · B/d` for the `(1, 0, −1)` numerator, `√share/d` with a zero pair |
| BS | numerator monic, `1/d` |

Here d is the section's `|1 − q|²` (§3). The passband reference is DC (LP, BS), Nyquist
(HP) or f0 (BP). There the cascade has:

* type I, odd N: 0 dB. Type I, even N: `−Rp` (the ripple starts at a minimum). The first
  section is scaled by `1/√(1 + e²)`, so the **peak** passband gain is 0 dB, as in scipy.
* type II: 0 dB (the peak of the monotone passband).

The phase at the reference is 0 modulo 2π (the analog gain there is real and positive).

**Stability.** `dspw_cheby1`/`dspw_cheby2` return `DSPW_E_UNSTABLE` unless the stored
coefficients satisfy the triangle of §7 **and** the computed `max|p| < 1`. The second
condition was added for this family: a type I band-pass with `Rp = 10⁻¹² dB` passed the
triangle while `dspw_poles` returned a pole at exactly −1. Butterworth applies the same
rule; none of its tested designs changed.

**Validation of arguments.** The checks run in this order: NULL, type (`DSPW_E_TYPE`),
fs, edges, order, then r. `r` must be finite and > 0 (`DSPW_E_RIPPLE`). r is also rejected
when `e²`, `sinh μ` or `cosh μ` are not representable. In practice that never happens for
r ≤ 300 dB.

**Limitations.**

* Chebyshev poles sit closer to the unit circle than Butterworth ones of the same order
  and edges (high Q near the edge). The coefficient term of B(f) (§9) and the pole
  sensitivity `ε/(2|Im p|)` grow accordingly, and the stability limits near DC and
  Nyquist depend on N and r. Measured for LP (fs = 1, bisection; not monotone at the
  rounding level):

  | family | N | min `fc/fs` | min `1/2 − fc/fs` |
  |---|---|---|---|
  | I, Rp = 1 | 2 | 9.0·10⁻¹¹ | 2.1·10⁻¹⁰ |
  | I, Rp = 1 | 8 | 2.6·10⁻⁹ | 3.2·10⁻¹² |
  | I, Rp = 1 | 32 | 1.9·10⁻⁸ | 2.6·10⁻⁹ |
  | II, Rs = 40 | 2 | 2.6·10⁻¹³ | 1.8·10⁻¹⁰ |
  | II, Rs = 40 | 8 | 2.5·10⁻⁹ | 2.2·10⁻⁹ |
  | II, Rs = 40 | 32 | 2.4·10⁻⁹ | 1.2·10⁻⁸ |

* Very small Rp (≲ 10⁻⁹ dB) or very large r (≳ 150 dB) push the poles further toward
  the circle. Such designs return `DSPW_E_UNSTABLE` more often, never NaN or an
  unstable `DSPW_OK` (unit test "extremes").
* As for every family, the zeros on the unit circle are exact only to ≈ 16ε/sin ω in
  angle. The stopband nulls of type II are therefore deep, not exact (§12).

**Test tolerances.** The unit bound is that of §9 and §12: coefficient terms, plus
`2γ(|b0|+|b1|+|b2|)/|N_k|` for each zero-pair numerator. On top of them comes the rounding
of the design parameters times the ideal's sensitivity to them. The sensitivity is taken
by finite difference of the long-double ideal, then ×2:

* `w1`, `w2`: 4ε each;
* `e²`: `ε(8 + 2a eᵃ/expm1(a))`, `a = r ln10/10`. This covers the rounding of the argument
  of expm1, which is large relative to e² for large r, and of asinh, sinh and cosh.

The ideal's `T_N` is evaluated in the product form `2^{N−1} Π (x − x_k)` inside [−1, 1].
`cos(N acos x)` loses relative accuracy next to the roots: for odd type II near Nyquist
it gave 1.2× the bound at −121 dB.

scipy's `lp2bp_zpk`/`lp2bs_zpk` cancellation (§12) depends on each root separately. For a
prototype root s the loss is `ε max(1, a²/w0²)`, with `a = B|s|/2` (BP) or `B/(2|s|)` (BS).
The reference test adds this per root. For Chebyshev II band-stop near Nyquist
(23–23.999 kHz, N = 3, Rs = 40), the small |s| of the high-Q poles put scipy's poles
3.5× outside a bound that used the Butterworth estimate `(B/2w0)²`.

## References

* A. V. Oppenheim, R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed., §7.1–7.2 (bilinear transform, Butterworth design).
* E. I. Jury, *Theory and Application of the z-Transform Method*, 1964 (stability triangle).
* D. Goldberg, "What every computer scientist should know about floating-point arithmetic", *ACM Computing Surveys* 23(1), 1991 (Sterbenz lemma, cancellation).
* R. W. Daniels, *Approximation Methods for Electronic Filter Design*, 1974 (Chebyshev prototypes).
* scipy.signal (`butter`, `cheby1`, `cheby2`, `cheb1ap`, `cheb2ap`, `sosfreqz`, `sosfilt`): independent reference used by `tests/reference_scipy.py`.

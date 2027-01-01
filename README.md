# DSP Workbench

[![CI](https://github.com/Araelfl/dsp-workbench/actions/workflows/ci.yml/badge.svg)](https://github.com/Araelfl/dsp-workbench/actions/workflows/ci.yml)

An interactive bench for designing and analysing digital filters, aimed at
students and engineers working in digital signal processing.

Version 0.3.0 designs **Butterworth, Chebyshev type I and Chebyshev type II** filters,
each as **low-pass, high-pass, band-pass and band-stop**, by the bilinear transform with
prewarping (band filters: both edges). Chebyshev I takes a passband ripple Rp, Chebyshev II
a stopband attenuation Rs. The program realises the filters as second-order sections (SOS)
and shows:

* magnitude response (dB) and unwrapped phase response (degrees),
* pole-zero map in the z-plane with the unit circle,
* impulse and step responses,
* prototype order N and final order (2N for band filters),
* the edge frequencies at each family's own level: −3.01 dB (Butterworth), −Rp at the
  passband edges (Chebyshev I), −Rs at the stopband edges (Chebyshev II),
* stability status, max |p|, gain at the passband reference and at the edges,
* the SOS coefficients with 17 significant digits (exact double round-trip).

Plots update as soon as family, filter type, sampling frequency, edges, order, Rp or Rs
change.

The numerical core is a dependency-free **C17 library** (`dsp/`) that does no
dynamic allocation, so it can be reused in other programs and on embedded targets.
The desktop application uses **Qt 6 Widgets**.

## Building

Requirements: a C17/C++17 compiler (GCC or Clang), CMake ≥ 3.21, Ninja, Qt ≥ 6.2.
On Debian, Ubuntu or Linux Mint:

```bash
sudo apt install build-essential cmake ninja-build qt6-base-dev
git clone https://github.com/Araelfl/dsp-workbench.git && cd dsp-workbench
cmake --preset release && cmake --build --preset release
ctest --preset release
./build/release/app/dsp-workbench
```

* Presets: `debug`, `release`, `asan` (AddressSanitizer + UBSan).
* Engine only, without Qt: add `-DDSPW_BUILD_GUI=OFF` to the configure step.
* The reference test against `scipy.signal` needs `python3-numpy python3-scipy`
  (test time only). Without them it reports *skipped*.
* CI builds and tests every push on Ubuntu 24.04 (GCC: debug, release, asan; Clang: engine).

Details: [docs/building.md](docs/building.md).

## Using the engine from C

```c
#include "dspw/dspw.h"

dspw_filter f;
dspw_status s = dspw_butter_lowpass(&f, 48000.0, 1000.0, 4);
/* also: dspw_butter_highpass(&f, fs, fc, N),
 *       dspw_butter_bandpass(&f, fs, f1, f2, N), dspw_butter_bandstop(&f, fs, f1, f2, N),
 *       dspw_cheby1(&f, DSPW_BANDPASS, fs, f1, f2, N, rp_db),   passband edges at -Rp
 *       dspw_cheby2(&f, DSPW_LOWPASS, fs, fs_edge, 0, N, rs_db)  stopband edge at -Rs */
if (s != DSPW_OK)
    fprintf(stderr, "%s\n", dspw_status_string(s));

dspw_state st;
dspw_state_reset(&st);
dspw_process(&f, &st, in, out, n);   /* in-place allowed */
```

## Documentation

| Document | Content |
|---|---|
| [docs/math.md](docs/math.md) | Equations, assumptions and numerical limits of every engine function |
| [docs/architecture.md](docs/architecture.md) | Modules, dependencies, design rules, tests |
| [docs/building.md](docs/building.md) | Linux build, presets, options |
| [docs/validation.md](docs/validation.md) | What has actually been verified, and how |
| [docs/roadmap.md](docs/roadmap.md) | Planned features |

## Accuracy

The design is checked against the closed-form Butterworth and Chebyshev responses for
every order (1 to 32; band prototypes 1 to 16), family and filter type (`tests/test_dsp.c`).
It is also checked against `scipy.signal` (`butter`, `cheby1`, `cheby2`) as an independent
reference (`tests/reference_scipy.py`). Python and scipy are used only by the tests.
Designs whose coefficients cannot be represented stably in double precision
(for example a cutoff within about 3·10⁻⁹·fs of DC or Nyquist, or a band a few ulp
wide) are rejected with
`DSPW_E_UNSTABLE`, not silently returned. See [docs/math.md §9](docs/math.md#9-numerical-limitations).

## Contributing

Contributions are welcome. Please:

1. Keep `dsp/` free of Qt and of dynamic allocation. Plain C17 only.
2. Give every new engine function its equations in `docs/math.md` and a test in
   `tests/` (closed-form property, or comparison in `reference_scipy.py`).
3. Build with the `asan` preset and run `ctest` before sending a change.
4. Record anything you verified by hand in `docs/validation.md`.

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).

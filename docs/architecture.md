# Architecture

```
dsp/      C17 engine          libm only. No Qt, no allocation, no global state.
plot/     visualisation       Qt Widgets only. Knows nothing about DSP.
app/      GUI integration     The only code that sees both dspw and Qt.
tests/    unit, reference, GUI smoke
docs/     mathematics, architecture, build, validation, roadmap
```

Dependency graph (CMake targets):

```
dsp-workbench (exe) ──► dspw_ui ──► dspw       (C, libm)
                                └─► dspw_plot  (Qt6::Widgets)
test_dsp, ref_dump  ──► dspw
gui_smoke           ──► dspw_ui
```

## Engine (`dsp/`, target `dspw`)

* Public API: one header, `dsp/include/dspw/dspw.h`.
* `butterworth.c`: design of LP, HP, BP and BS (math.md §2–4, §10–12) and status strings.
* `chebyshev.c`: Chebyshev type I and II, all four types (math.md §13).
* `analysis.c`: frequency response, poles/zeros, stability (math.md §5–7).
* `internal.h`: helpers shared by the design and analysis files (half-angle section
  evaluator, complement-form tan, complex square root, design stability check; not public).
* `filter.c`: sample processing, impulse and step responses (math.md §8).

Design rules:

* **Fixed-size data.** `dspw_filter` and `dspw_state` hold at most
  `DSPW_MAX_SECTIONS` sections inline (about 0.7 KiB and 0.25 KiB). The caller
  owns all memory. The engine never calls `malloc`, which makes it usable on
  microcontrollers and in real-time threads.
* **Plain C17, no extensions.** Builds with `-std=c17 -Wpedantic -Wconversion`
  on GCC and Clang without warnings. `<complex.h>` is not used (it is optional
  in C11/C17 and missing on some toolchains).
* **Errors are values.** Design returns `dspw_status`; on argument errors the
  output is untouched. Analysis functions tolerate `NULL` and return nothing.
* **Analysis describes what runs.** Poles, zeros, stability and the frequency
  response come from the stored coefficients, not from the ideal design.

To reuse the engine elsewhere, copy `dsp/` (4 `.c` files, the public header and `internal.h`) or
`add_subdirectory(dsp)` and link `dspw`.

## Visualisation (`plot/`, target `dspw_plot`)

`PlotWidget` is a small QPainter plot (about 300 lines): linear axes, 1-2-5 ticks,
grid, axis labels with units, legend, equal-aspect mode, and line, stem and marker
series. It was written instead of adding Qt Charts or QCustomPlot, to keep the
dependency set at Qt Widgets only and to control rendering exactly (for example,
non-finite values break a line instead of being plotted).

Performance note: data lines use a 1 px cosmetic pen, Qt's fast stroker. Wider
pens on dense, self-overlapping traces (ringing at fs/2) took seconds to render.

## Application (`app/`, targets `dspw_ui`, `dsp-workbench`)

`MainWindow` owns the parameter widgets (filter family, filter type, fs, one or two edges,
prototype order, Rp or Rs; the f2 row is hidden for LP/HP, the Rp/Rs rows by family), calls the engine on every change
(`valueChanged`, with keyboard tracking off so partially typed numbers are not
applied), and fills the plots. The whole design and analysis takes well under 1 ms,
so there is no threading or caching. `dspw_ui` is a static library so that
`gui_smoke` can drive the real window.

## Tests (`tests/`)

| CTest name | What | Needs |
|---|---|---|
| `dsp_unit` | realised vs ideal response, evaluator vs `long double`, phase limit, stability boundary, invalid input, extremes, time-domain identities; tolerances are conditioning-based bounds (math.md §9) | – |
| `dsp_reference_scipy` | `ref_dump` output compared with `scipy.signal` for all four types, split into design and arithmetic differences | Python 3, numpy, scipy (skipped, exit 77, when missing) |
| `gui_smoke` | real `MainWindow` (offscreen) through normal and extreme designs; regression checks for render time, subnormal plots, time-response length, frequency grid; saves screenshots in the build tree | Qt |

Python is a test-time dependency only. The product never runs it.

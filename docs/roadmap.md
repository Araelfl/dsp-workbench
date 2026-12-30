# Roadmap

Ordered roughly by value. Nothing here is implemented in 0.1.0.

## Design
- High-pass, band-pass, band-stop (Butterworth): low-pass→X transforms in the s-domain before the bilinear map.
- Chebyshev I/II and elliptic families.
- Order estimation from a specification (passband ripple, stopband attenuation, edges).
- FIR design (windowed, Parks–McClellan).

## Analysis
- Group delay.
- Logarithmic frequency axis, and a normalised frequency (×π rad/sample) axis option.
- Cursor read-out and zoom on plots; pole-zero zoom for clustered poles.
- Sensitivity of pole positions to coefficient quantisation.

## Embedded export
- C code generation: coefficient arrays plus a DF2T/DF1 kernel, in `double`, `float` and Q15/Q31.
- Fixed-point analysis: section scaling (L∞/L2 norms), section ordering, overflow and limit-cycle checks, noise gain.
- CMSIS-DSP `arm_biquad_cascade_df2T` compatible coefficient layout.

## Signals
- Simulation of test signals (sines, chirps, noise, WAV input) through the filter, with spectrum view.

## Project
- CI (GitHub Actions or similar): Debug/Release/ASan on GCC and Clang, scipy reference.
- Packaging: AppImage / Flatpak, `.desktop` file.
- Windows and macOS builds (the engine is already portable C17).
- Saving and loading designs.

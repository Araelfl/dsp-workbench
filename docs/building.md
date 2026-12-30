# Building on Linux

Tested on Linux Mint 27 (Ubuntu 26.04 base) with GCC 15.2, CMake 4.2,
Ninja 1.13 and Qt 6.10. The requirements are CMake ≥ 3.21, a C17/C++17 compiler
and Qt ≥ 6.2.

## Dependencies (Debian / Ubuntu / Mint)

```bash
sudo apt install build-essential cmake ninja-build git qt6-base-dev
```

Optional, only for the reference test against scipy:

```bash
sudo apt install python3-numpy python3-scipy
```

## Build and test

Presets are defined in `CMakePresets.json`:

| Preset | Build type | Directory |
|---|---|---|
| `debug` | Debug | `build/debug` |
| `release` | Release | `build/release` |
| `asan` | Debug + AddressSanitizer + UndefinedBehaviorSanitizer | `build/asan` |

```bash
cmake --preset release
cmake --build --preset release
ctest --preset release
```

Run the application:

```bash
./build/release/app/dsp-workbench
```

## Options

| CMake option | Default | Effect |
|---|---|---|
| `DSPW_BUILD_GUI` | `ON` | `OFF` builds only the C engine and its tests (no Qt needed) |
| `DSPW_SANITIZE` | `OFF` | ASan + UBSan, any recoverable UB aborts |
| `BUILD_TESTING` | `ON` | CTest targets |

Engine only, with Clang:

```bash
CC=clang cmake -S . -B build/clang -G Ninja -DDSPW_BUILD_GUI=OFF
cmake --build build/clang && ctest --test-dir build/clang
```

## Install

```bash
cmake --install build/release --prefix ~/.local
```

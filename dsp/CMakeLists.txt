# SPDX-License-Identifier: GPL-3.0-or-later
# The engine: pure C17, depends only on libm. Never link Qt here.
add_library(dspw STATIC
  src/butterworth.c
  src/chebyshev.c
  src/analysis.c
  src/filter.c
)
target_include_directories(dspw PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(dspw PRIVATE -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wdouble-promotion)
endif()
if(UNIX)
  target_link_libraries(dspw PUBLIC m)
endif()

# SPDX-License-Identifier: GPL-3.0-or-later
# Scientific visualisation: Qt Widgets only, independent of the DSP engine.
add_library(dspw_plot STATIC PlotWidget.cpp PlotWidget.h)
target_include_directories(dspw_plot PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(dspw_plot PUBLIC Qt6::Widgets)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(dspw_plot PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
endif()

# SPDX-License-Identifier: GPL-3.0-or-later
# Integration layer: the only place where the engine (dspw) meets Qt.
add_library(dspw_ui STATIC MainWindow.cpp MainWindow.h)
target_include_directories(dspw_ui PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(dspw_ui PUBLIC dspw dspw_plot Qt6::Widgets)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(dspw_ui PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
endif()

add_executable(dsp-workbench main.cpp)
target_link_libraries(dsp-workbench PRIVATE dspw_ui)
install(TARGETS dsp-workbench RUNTIME DESTINATION bin)

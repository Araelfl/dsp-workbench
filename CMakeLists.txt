# SPDX-License-Identifier: GPL-3.0-or-later
cmake_minimum_required(VERSION 3.21)
project(DSPWorkbench VERSION 0.3.0 LANGUAGES C CXX)

set(CMAKE_C_STANDARD 17)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(DSPW_BUILD_GUI "Build the Qt 6 graphical application" ON)
option(DSPW_SANITIZE "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)

if(DSPW_SANITIZE)
  # float-cast-overflow is not part of "undefined" in GCC/Clang; it guards double -> int.
  add_compile_options(-fsanitize=address,undefined,float-cast-overflow -fno-omit-frame-pointer
                      -fno-sanitize-recover=all)
  add_link_options(-fsanitize=address,undefined,float-cast-overflow)
endif()

include(CTest)

add_subdirectory(dsp)

if(DSPW_BUILD_GUI)
  find_package(Qt6 6.2 REQUIRED COMPONENTS Widgets)
  add_subdirectory(plot)
  add_subdirectory(app)
endif()

if(BUILD_TESTING)
  add_subdirectory(tests)
endif()

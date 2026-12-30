# SPDX-License-Identifier: GPL-3.0-or-later
add_executable(test_dsp test_dsp.c)
target_link_libraries(test_dsp PRIVATE dspw)
add_test(NAME dsp_unit COMMAND test_dsp)

# Reference comparison with scipy.signal (test-time only; skipped when unavailable).
add_executable(ref_dump ref_dump.c)
target_link_libraries(ref_dump PRIVATE dspw)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME dsp_reference_scipy
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/reference_scipy.py $<TARGET_FILE:ref_dump>)
  set_tests_properties(dsp_reference_scipy PROPERTIES SKIP_RETURN_CODE 77)
endif()

if(TARGET dspw_ui)
  add_executable(gui_smoke gui_smoke.cpp)
  target_link_libraries(gui_smoke PRIVATE dspw_ui)
  add_test(NAME gui_smoke COMMAND gui_smoke ${CMAKE_CURRENT_BINARY_DIR})
  set_tests_properties(gui_smoke PROPERTIES ENVIRONMENT "QT_QPA_PLATFORM=offscreen")
endif()

set(Python3_FIND_VIRTUALENV ONLY)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
execute_process(
  COMMAND "${Python3_EXECUTABLE}" -c "import xsref.tables as t; print(t.get_tables_path())"
  OUTPUT_VARIABLE PY_OUT
  ERROR_VARIABLE PY_ERR
  RESULT_VARIABLE PY_RES
  OUTPUT_STRIP_TRAILING_WHITESPACE
)

if(NOT PY_RES EQUAL 0)
  message(FATAL_ERROR "Failed to get xsref tables path: ${PY_ERR}")
endif()

set(XSREF_TABLES_PATH "${PY_OUT}" CACHE PATH "Path to xsref tables" FORCE)

find_package(Catch2 3 REQUIRED)
find_package(Arrow REQUIRED)
find_package(Parquet REQUIRED)

# Select C++17 even when the compiler defaults to a newer standard.
set(CMAKE_CXX_STANDARD 17)

if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
  # Enable the conforming lambda processor, which is not the default in C++17.
  add_compile_options(/Zc:lambda)
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  add_compile_options(-Werror=aggressive-loop-optimizations)
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  # Enable debug assertions to make sure they won't get triggered in debug builds of
  # downstream code.
    if(MSVC OR (CMAKE_CXX_COMPILER_ID MATCHES "Clang" AND CMAKE_CXX_SIMULATE_ID MATCHES "MSVC"))
        add_compile_definitions(_ITERATOR_DEBUG_LEVEL=2)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
        add_compile_definitions(_GLIBCXX_ASSERTIONS)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        add_compile_definitions(_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_DEBUG)
    endif()
endif()

set(TEST_BASE_DIR "${CMAKE_SOURCE_DIR}/tests")
set(INSTALLED_CTEST_FILE "${CMAKE_CURRENT_BINARY_DIR}/xsf-installed-CTestTestfile.cmake")
file(WRITE "${INSTALLED_CTEST_FILE}" "")

set(TEST_INSTALL_DIR share/xsf/tests)

include(${CMAKE_SOURCE_DIR}/tests/Coverage.cmake)

file(GLOB_RECURSE TEST_SOURCES "${TEST_BASE_DIR}/*/test_*.cpp")
set(ALL_TEST_TARGETS "")
foreach(test_file ${TEST_SOURCES})
  # Families of tests go in subfolders of xsf/tests. Test files in different
  # folders can have the same name. Try to generate a unique target name based
  # on the test name and its parent folder(s).
  get_filename_component(test_name ${test_file} NAME_WE)
  get_filename_component(test_dir ${test_file} DIRECTORY)
  file(RELATIVE_PATH test_dir ${TEST_BASE_DIR} ${test_dir})
  string(REPLACE "/" "-" test_dir ${test_dir})
  set(target_name ${test_dir}_${test_name})
  list(APPEND ALL_TEST_TARGETS ${target_name})

  add_executable(${target_name} ${test_file})

  target_link_libraries(${target_name} PRIVATE Catch2::Catch2WithMain Arrow::arrow_shared Parquet::parquet_shared xsf)

  target_compile_definitions(${target_name} PRIVATE XSREF_TABLES_PATH="${XSREF_TABLES_PATH}")
  if(CMAKE_BUILD_TYPE STREQUAL "Coverage")
    # Test discovery runs the executable after linking, so remove its old .gcda files first.
    add_custom_command(TARGET ${target_name} PRE_LINK
      COMMAND find "CMakeFiles/${target_name}.dir" -name "*.gcda" -delete VERBATIM)
  endif()

  install(TARGETS ${target_name} RUNTIME DESTINATION ${TEST_INSTALL_DIR})
  file(APPEND "${INSTALLED_CTEST_FILE}"
       "add_test(${target_name} \"\${CMAKE_CURRENT_LIST_DIR}/${target_name}\")\n")
  include(CTest)
  include(Catch)
  catch_discover_tests(${target_name} ADD_TAGS_AS_LABELS)
endforeach()

# catch_discover_tests(... ADD_TAGS_AS_LABELS) discovers tests by running each
# just-built executable and writes per-target "<target>-<hash>_tests.cmake" files
# with the resulting set_tests_properties(... LABELS ...) calls, but only wires
# them into the build tree's CTestTestfile.cmake, not the installed one above.
# Once all targets are built, pull the LABELS back out of those generated files
# and attach them to the corresponding installed test.
install(CODE "
  set(BUILD_DIR \"${CMAKE_CURRENT_BINARY_DIR}\")
  set(INSTALLED_CTEST_FILE \"${INSTALLED_CTEST_FILE}\")
  set(ALL_TEST_TARGETS \"${ALL_TEST_TARGETS}\")
  include(\"${TEST_BASE_DIR}/InstallCatchLabels.cmake\")
")

install(FILES "${INSTALLED_CTEST_FILE}" DESTINATION ${TEST_INSTALL_DIR} RENAME CTestTestfile.cmake)

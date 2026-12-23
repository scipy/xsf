if(CMAKE_BUILD_TYPE STREQUAL "Coverage")
  set(COVERAGE_DIR share/xsf/cov)

  # Enable coverage compilation option
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --coverage")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} --coverage")
  endif()

  # A rebuilt executable can crash on the .gcda files of a previous build, so ctest removes
  # those older than the current install. Compare with the ctime, as the mtime is the build
  # time, which can be older when Pixi reuses a cached package. ctest reads this file from
  # within share/xsf/tests.
  file(APPEND "${INSTALLED_CTEST_FILE}"
       "execute_process(COMMAND find ../cov -name \"*.gcda\" ! -newermc CTestTestfile.cmake -delete)\n")

  # Number of path components in the build dir, needed for GCOV_PREFIX_STRIP
  # at test time so .gcda files land in share/xsf/cov/ mirroring the .gcno layout
  string(REGEX MATCHALL "/" _slashes "${CMAKE_BINARY_DIR}")
  list(LENGTH _slashes GCOV_PREFIX_STRIP_COUNT)

  # Install .gcno files (compile-time output) into the package, preserving
  # their relative layout so they line up with the .gcda files written later
  install(DIRECTORY ${CMAKE_BINARY_DIR}/
    DESTINATION ${COVERAGE_DIR}/
    FILES_MATCHING PATTERN "*.gcno"
  )

  # write the strip count to a file, which is converted into an environment variable
  # at activation time by `scripts/coverage_activation.sh`
  file(WRITE ${CMAKE_BINARY_DIR}/gcov_prefix_strip.txt "${GCOV_PREFIX_STRIP_COUNT}")
  install(FILES ${CMAKE_BINARY_DIR}/gcov_prefix_strip.txt DESTINATION ${COVERAGE_DIR}/)
endif() # CMAKE_BUILD_TYPE=Coverage

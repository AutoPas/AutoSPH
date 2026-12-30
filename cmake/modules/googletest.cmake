# Resolves GoogleTest by (in order of priority):
# 1. Existing GTest::gtest_main target
# 2. System-installed GTest via find_package
# 3. Bundled copy provided by AutoPas (${autopasfetch_SOURCE_DIR}/libs/googletest)
# 4. FetchContent download from GitHub

if (TARGET GTest::gtest_main)
  return()
endif ()

find_package(GTest QUIET)
if (GTest_FOUND AND TARGET GTest::gtest_main)
  message(STATUS "AutoSPH: Using installed GoogleTest.")
  return()
endif ()

set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)

if (DEFINED autopasfetch_SOURCE_DIR AND EXISTS "${autopasfetch_SOURCE_DIR}/libs/googletest/CMakeLists.txt")
  message(STATUS "AutoSPH: Using GoogleTest bundled with AutoPas.")
  add_subdirectory(
    "${autopasfetch_SOURCE_DIR}/libs/googletest"
    "${CMAKE_BINARY_DIR}/_deps/googletest-build"
    EXCLUDE_FROM_ALL
  )
else ()
  message(STATUS "AutoSPH: Fetching GoogleTest via FetchContent.")
  include(FetchContent)

  set(googletestRepoPath https://github.com/google/googletest.git)
  if (GIT_SUBMODULES_SSH)
    set(googletestRepoPath git@github.com:google/googletest.git)
  endif ()

  FetchContent_Declare(
    googletest
    GIT_REPOSITORY ${googletestRepoPath}
    GIT_TAG v1.17.0
  )
  FetchContent_GetProperties(googletest)
  if (NOT googletest_POPULATED)
    FetchContent_Populate(googletest)
    add_subdirectory(${googletest_SOURCE_DIR} ${googletest_BINARY_DIR} EXCLUDE_FROM_ALL)
  endif ()
endif ()

if (NOT TARGET GTest::gtest AND TARGET gtest)
  add_library(GTest::gtest ALIAS gtest)
endif ()
if (NOT TARGET GTest::gtest_main AND TARGET gtest_main)
  add_library(GTest::gtest_main ALIAS gtest_main)
endif ()

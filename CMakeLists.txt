cmake_minimum_required(VERSION 3.16)
project(AutoSPH)

set(CMAKE_CXX_STANDARD 17)

set(CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/modules)
option(GIT_SUBMODULES_SSH "Use SSH for git submodules instead of HTTPS" OFF)

include(autopas)      # loads cmake/modules/autopas.cmake

# Disable everything we don't need
set(YAML_CPP_BUILD_TESTS OFF CACHE BOOL "Disable yaml-cpp tests")
set(YAML_CPP_BUILD_CONTRIB OFF CACHE BOOL "Disable yaml-cpp contrib")
set(YAML_CPP_BUILD_TOOLS OFF CACHE BOOL "Disable yaml-cpp tools")
set(YAML_CPP_INSTALL OFF CACHE BOOL "Disable yaml-cpp install rules")

add_subdirectory(
  "${autopasfetch_SOURCE_DIR}/libs/yaml-cpp"
  "${CMAKE_BINARY_DIR}/_deps/yaml-cpp-build"
  EXCLUDE_FROM_ALL
)

find_package(MPI REQUIRED)

add_library(sph-core INTERFACE)
target_include_directories(sph-core INTERFACE ${PROJECT_SOURCE_DIR})
target_link_libraries(sph-core
  INTERFACE
    ${AUTOPAS_LIB}
    MPI::MPI_CXX
    yaml-cpp
)
target_compile_features(sph-core INTERFACE cxx_std_17)

add_executable(sph-exec main.cpp)
target_link_libraries(sph-exec PRIVATE sph-core)

include(CTest)
if (BUILD_TESTING)
  include(googletest)
  add_subdirectory(tests)
endif ()

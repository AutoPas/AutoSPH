include(GoogleTest)

add_executable(sph-tests
  SPHKernelsTest.cpp
  SPHParticleTest.cpp
  DensityForceFunctorTest.cpp
  SPHConfigTest.cpp
  SimulationHelpersTest.cpp
  SimpleVtkWriterTest.cpp
  TerminalOutputTest.cpp
)

target_link_libraries(sph-tests
  PRIVATE
    sph-core
    GTest::gtest_main
)

target_compile_definitions(sph-tests
  PRIVATE
    AUTOSPH_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
)

gtest_discover_tests(sph-tests
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)

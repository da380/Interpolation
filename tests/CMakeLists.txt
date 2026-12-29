include(FetchContent)

FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest.git
  GIT_TAG v1.17.0
  GIT_SHALLOW TRUE
  SYSTEM)

set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(interpolation_tests
               Tests.cpp
               TestAkima.cpp
               TestConcepts.cpp
               TestLagrange.cpp
               TestLinearDeterministic.cpp
               TestPolynomial.cpp
               TestRangeSemantics.cpp
               TestFunctionAlgebra.cpp
               TestGrid2D.cpp
               TestPiecewise.cpp
               TestSplineSystem.cpp
               TestAtNodes.cpp
               TestPeriodic.cpp
               TestBicubicConditions.cpp
               TestMonotoneCubic.cpp
               TestInverse.cpp
               TestPiecewiseIntegral.cpp
               TestLagrangeAll.cpp
               AllocationCounter.cpp)

target_link_libraries(interpolation_tests PRIVATE Interpolation::Interpolation gtest_main)
target_compile_options(interpolation_tests PRIVATE ${INTERPOLATION_WARNINGS})

include(GoogleTest)
gtest_discover_tests(interpolation_tests)

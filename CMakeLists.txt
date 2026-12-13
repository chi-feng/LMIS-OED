cmake_minimum_required(VERSION 3.13)
project(oed)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++2a")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -g")
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pedantic -Wall -Wextra -Wno-unused -Wno-unused-parameter -Wno-unknown-pragmas -Wno-ignored-attributes")
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pedantic -Wall -Wextra -Wcast-align -Wcast-qual -Wdisabled-optimization -Wformat=2 -Winit-self -Wmissing-declarations -Wmissing-include-dirs -Wnoexcept -Woverloaded-virtual -Wredundant-decls -Wsign-promo -Wstrict-null-sentinel -Wswitch-default -Wundef -Werror -Wno-unused -Wno-unused-parameter")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wfatal-errors")

INCLUDE_DIRECTORIES ( "src" "src/merr" "src/pce" "extern/eigen" "extern/tqdm" )

set(SHARED_SOURCES
    src/RandomGenerator.cpp
    src/MultivariateNormal.cpp
    src/MultivariateT.cpp
    src/Utilities.cpp)

set(EXPDESIGN_SOURCES
    src/ExpectedInformationEstimator.cpp
    src/LinearGaussianExperiment.cpp)

add_executable(Driver src/Driver.cpp ${SHARED_SOURCES} ${EXPDESIGN_SOURCES})
# NLOPT_ROOT is the install prefix of nlopt when it is not in a system location (build.sh sets it).
if(NLOPT_ROOT)
  target_include_directories(Driver PRIVATE "${NLOPT_ROOT}/include")
  target_link_directories(Driver PRIVATE "${NLOPT_ROOT}/lib")
endif()
# The pinned Eigen uses std::result_of, which libc++ provides in C++20 only with this macro.
target_compile_definitions(Driver PRIVATE _LIBCPP_ENABLE_CXX20_REMOVED_TYPE_TRAITS)
target_link_libraries(Driver nlopt)
# add_executable(TestHessian src/TestHessian.cpp ${SHARED_SOURCES})
# target_link_libraries(TestHessian nlopt)

# add_executable(DriverMC src/DriverMC.cpp ${SHARED_SOURCES} ${EXPDESIGN_SOURCES})

set(MERR_SOURCES
    src/merr/Model.cpp
    src/merr/ModelInference.cpp)

# add_executable(ModelInference ${MERR_SOURCES} ${SHARED_SOURCES})

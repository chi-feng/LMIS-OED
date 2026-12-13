cmake_minimum_required(VERSION 3.20)
project(lmis LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)  # -O3 -DNDEBUG
endif()

# Eigen is the only dependency (header-only). Homebrew: brew install eigen.
find_package(Eigen3 REQUIRED NO_MODULE)
find_package(Threads REQUIRED)

# -DLMIS_SANITIZE=ON builds everything with AddressSanitizer and UndefinedBehaviorSanitizer.
option(LMIS_SANITIZE "Build with -fsanitize=address,undefined" OFF)

add_library(lmis STATIC
  src/linalg.cpp src/random.cpp src/student_t.cpp src/models.cpp src/options.cpp src/estimators.cpp)
target_include_directories(lmis PUBLIC include)
target_link_libraries(lmis PUBLIC Eigen3::Eigen Threads::Threads)  # Eigen as a system include: no warnings from it
target_compile_features(lmis PUBLIC cxx_std_20)                    # the headers need C++20, in any project that links lmis
# Warnings are errors in the sources of this project only: a program that links lmis keeps its own flags.
set(LMIS_WARNINGS -Wall -Wextra -Wpedantic -Werror)
target_compile_options(lmis PRIVATE ${LMIS_WARNINGS})
if(LMIS_SANITIZE)
  target_compile_options(lmis PUBLIC -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(lmis PUBLIC -fsanitize=address,undefined)
endif()

add_executable(lmis-eig src/main.cpp)
target_link_libraries(lmis-eig PRIVATE lmis)
target_compile_options(lmis-eig PRIVATE ${LMIS_WARNINGS})

enable_testing()
add_executable(tests tests/tests.cpp)
target_link_libraries(tests PRIVATE lmis)
target_compile_options(tests PRIVATE ${LMIS_WARNINGS})
set(LMIS_TEST_DATA ${CMAKE_CURRENT_SOURCE_DIR}/tests/data)
add_test(NAME unit COMMAND tests ${LMIS_TEST_DATA} unit)                # deterministic pieces against Python/scipy
add_test(NAME exact COMMAND tests ${LMIS_TEST_DATA} exact)              # estimators replaying the Python random stream
add_test(NAME statistical COMMAND tests ${LMIS_TEST_DATA} statistical)  # against closed forms and the Mossbauer reference
add_test(NAME cli COMMAND ${CMAKE_COMMAND} -DLMIS_EIG=$<TARGET_FILE:lmis-eig>
         -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli.cmake)                # exit codes and output of lmis-eig
# A separate project that links the library, configured and built from scratch.
add_test(NAME consumer COMMAND ${CMAKE_CTEST_COMMAND} --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/tests/consumer
         ${CMAKE_CURRENT_BINARY_DIR}/consumer --build-generator ${CMAKE_GENERATOR} --build-target consumer
         --test-command consumer)

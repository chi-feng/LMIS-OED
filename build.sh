#!/bin/sh
# Builds the original C++ in src/ into build/Driver.
# Needs a C++20 compiler and CMake 3.13 or newer. Eigen and nlopt come from the git submodules;
# nlopt is built and installed inside build/, nothing is installed system-wide.
set -e
cd "$(dirname "$0")"
root=$PWD
git submodule sync --quiet
git submodule update --init

# CMake 4 rejects the minimum version that nlopt's CMakeLists.txt asks for unless this is set.
export CMAKE_POLICY_VERSION_MINIMUM=3.5
cmake -S extern/nlopt -B build/nlopt -DCMAKE_INSTALL_PREFIX="$root/build/nlopt-install" \
      -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=OFF -DNLOPT_PYTHON=OFF -DNLOPT_OCTAVE=OFF \
      -DNLOPT_MATLAB=OFF -DNLOPT_GUILE=OFF -DNLOPT_SWIG=OFF -DNLOPT_TESTS=OFF
cmake --build build/nlopt --target install -j 4

cmake -S . -B build -DNLOPT_ROOT="$root/build/nlopt-install"
cmake --build build -j 4
